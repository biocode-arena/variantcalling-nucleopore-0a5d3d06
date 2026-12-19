// NucleoPore - germline small-variant caller (development driver)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "aln.h"
#include "bam.h"
#include "pipeline.h"

using namespace nfl;
namespace nfl { void dump_reads(const std::string&, AlnStore&); }
namespace nfl { extern int64_t dbg_lo, dbg_hi; extern int dbg_level; }

struct LoadOpts {
    int threads = 4;
};

// ---- parse the BAM text header ----
static void parse_header_text(const std::string &txt, BamHeader &h) {
    size_t p = 0;
    while (p < txt.size()) {
        size_t e = txt.find('\n', p);
        if (e == std::string::npos) e = txt.size();
        std::string line = txt.substr(p, e - p);
        p = e + 1;
        if (line.rfind("@SQ", 0) == 0) {
            std::string nm, ln;
            size_t q = 0;
            while ((q = line.find("\t", q)) != std::string::npos) {
                q++;
                if (line.compare(q, 3, "SN:") == 0) {
                    size_t t = line.find('\t', q);
                    nm = line.substr(q + 3, t - q - 3);
                    q = t;
                } else if (line.compare(q, 3, "LN:") == 0) {
                    size_t t = line.find('\t', q);
                    ln = line.substr(q + 3, t - q - 3);
                    q = t;
                }
                if (q == std::string::npos) break;
            }
            h.ref_names.push_back(nm);
            h.ref_lens.push_back(atoll(ln.c_str()));
        } else if (line.rfind("@RG", 0) == 0) {
            size_t q = 0;
            std::string pl, sm;
            while ((q = line.find("\t", q)) != std::string::npos) {
                q++;
                if (line.compare(q, 3, "PL:") == 0) {
                    size_t t = line.find('\t', q);
                    if (t == std::string::npos) t = line.size();
                    pl = line.substr(q + 3, t - q - 3);
                    q = t;
                } else if (line.compare(q, 3, "SM:") == 0) {
                    size_t t = line.find('\t', q);
                    if (t == std::string::npos) t = line.size();
                    sm = line.substr(q + 3, t - q - 3);
                    q = t;
                }
                if (q == std::string::npos) break;
            }
            if (!pl.empty() && h.platform == "ILLUMINA") h.platform = pl;
            if (!sm.empty()) h.sample = sm;
        } else if (line.rfind("@HD", 0) == 0) {
            size_t q = line.find("SO:");
            if (q != std::string::npos) {
                size_t t = line.find('\t', q);
                if (t == std::string::npos) t = line.size();
                h.sort = line.substr(q + 3, t - q - 3);
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "usage: %s reads.bam ref.fa out.vcf threads [debug-args]\n", argv[0]);
        return 1;
    }
    std::string bam = argv[1], ref = argv[2], outvcf = argv[3];
    int threads = atoi(argv[4]);
    std::string stats_out;
    int dump_read = -1;
    int selfcheck_n = -1;
    int64_t region_lo = -1, region_hi = -1;
    for (int i = 5; i < argc; i++) {
        std::string a = argv[i];
        if (a == "--stats" && i + 1 < argc) stats_out = argv[++i];
        else if (a == "--dumpr" && i + 1 < argc) dump_read = atoi(argv[++i]);
        else if (a == "--selfcheck" && i + 1 < argc) selfcheck_n = atoi(argv[++i]);
        else if (a == "--dbg" && i + 1 < argc) {
            std::string r = argv[++i];
            dbg_level = atoi(argv[++i]);
            size_t c = r.find('-');
            dbg_lo = atoll(r.c_str());
            dbg_hi = atoll(r.c_str() + c + 1);
        }
        else if (a == "--region" && i + 1 < argc) {
            std::string r = argv[++i];
            size_t c = r.find('-');
            region_lo = atoll(r.c_str());
            region_hi = atoll(r.c_str() + c + 1);
        }
    }
    if (threads < 1) threads = 1;

    // --- BAM header (inside the first BGZF block) ---
    BamHeader hdr;
    uint64_t hdr_bytes = 0;
    {
        FILE *fp = fopen(bam.c_str(), "rb");
        if (!fp) fail("cannot open " + bam);
        char magic[4];
        BgzfStream bs(fp);
        if (!bs.read(magic, 4) || memcmp(magic, "BAM\1", 4) != 0) fail(bam + " is not a BAM file");
        int32_t l_text;
        bs.read(&l_text, 4);
        if (l_text < 0 || l_text > (1 << 26)) fail("bad BAM header size");
        std::vector<char> txt((size_t)(l_text > 0 ? l_text : 1), 0);
        if (l_text) bs.read(txt.data(), (size_t)l_text);
        int32_t n_ref;
        bs.read(&n_ref, 4);
        for (int32_t i = 0; i < n_ref; i++) {
            int32_t l;
            bs.read(&l, 4);
            if (l < 0 || l > 1 << 20) fail("bad reference name length");
            std::vector<char> nm((size_t)l, 0);
            if (l) bs.read(nm.data(), (size_t)l);
            int32_t ln32;
            bs.read(&ln32, 4);
            int64_t ln = ln32;
            (void)nm;
            (void)ln;
        }
        hdr_bytes = bs.uncompressed_tell();
        fclose(fp);
        hdr.text.assign(txt.data(), (size_t)l_text);
    }
    parse_header_text(hdr.text, hdr);
    // --- reference ---
    Fasta fa = load_fasta(ref, "chr20");
    fprintf(stderr, "[io] reference %s length %zu\n", fa.name.c_str(), fa.seq.size());
    int32_t keep = -1;
    for (size_t i = 0; i < hdr.ref_names.size(); i++)
        if (hdr.ref_names[i] == fa.name) keep = (int32_t)i;
    if (keep < 0) {
        // tolerate "20" vs "chr20" style differences
        std::string alt = fa.name;
        if (alt.rfind("chr", 0) == 0) alt = alt.substr(3);
        else alt = "chr" + alt;
        for (size_t i = 0; i < hdr.ref_names.size(); i++)
            if (hdr.ref_names[i] == alt) keep = (int32_t)i;
    }
    if (keep < 0) fail("reference contig " + fa.name + " not in BAM header");

    // --- load alignments ---
    AlnStore st;
    st.hdr = hdr;
    st.contig_id = keep;
    st.contig_len = (int64_t)fa.seq.size();
    load_alignments(bam, hdr_bytes, st, keep, threads);
    fprintf(stderr, "[io] %zu alignments\n", st.aln.size());
    fix_read_orientation(st, fa, threads);
    st.build_index();

    if (selfcheck_n >= 0) { selfcheck(selfcheck_n, st, fa); return 0; }
    if (dump_read >= 0) {
        for (size_t i = 0; i < st.aln.size(); i++) {
            const Aln &a = st.aln[i];
            fprintf(stderr, "rec %zu pos=%d end=%d len=%d mapq=%d flag=%d ncig=%u\n", i, a.pos,
                    a.end, (int)a.len, (int)a.mapq, (int)a.flag, a.ncig);
            fprintf(stderr, "  seq=%s\n", st.seqarena.substr(a.seq, a.len > 60 ? 60 : a.len).c_str());
            fprintf(stderr, "  qual=");
            for (int q = 0; q < 20 && q < a.len; q++) fprintf(stderr, "%d,", st.qualarena[a.qual + q]);
            fprintf(stderr, "\n  cig=");
            for (uint32_t k = 0; k < a.ncig && k < 12; k++)
                fprintf(stderr, "%d%c ", (int)(st.cigarena[a.cig + k] >> 4),
                        "MIDNSHP=X"[st.cigarena[a.cig + k] & 0xf]);
            fprintf(stderr, "\n");
            if ((int)i >= dump_read) break;
        }
        return 0;
    }
    if (!stats_out.empty()) {
        dump_stats(stats_out, st, fa, region_lo, region_hi, threads);
        return 0;
    }
    call_variants(outvcf, st, fa, threads);
    return 0;
}
