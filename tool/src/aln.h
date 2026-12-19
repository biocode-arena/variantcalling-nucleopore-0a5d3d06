// Alignment storage: header, records, bin index.
#pragma once
#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

#include "bam.h"

namespace nfl {

// CIGAR op codes (BAM numbering)
enum CigOp : uint8_t { C_MATCH = 0, C_INS = 1, C_DEL = 2, C_REFSKIP = 3, C_CLIP = 4,
                       C_UNM = 5, C_XEQ = 7, C_HARD = 6, C_PAD = 8 };

inline bool cig_ref_consumes(uint8_t op) { return op == 0 || op == 2 || op == 3 || op == 6 || op == 7 || op == 8; }
inline bool cig_query_consumes(uint8_t op) { return op == 0 || op == 1 || op == 4 || op == 7; }

struct Aln {
    int32_t pos = -1;      // 0-based leftmost reference base
    int32_t end = -1;      // 0-based exclusive reference end
    int64_t cig = -1;      // index into cigar arena (packed len<<4|op, uint32)
    int64_t seq = -1;      // index into seq arena (ASCII)
    int64_t qual = -1;     // index into qual arena
    int32_t mate = -1;     // index into aln arena of the mate, or -1
    int32_t mate_pos = -1; // 0-based leftmost of mate (for overlap checks)
    uint32_t ncig = 0;
    int32_t len = 0;       // query length
    uint8_t mapq = 0;
    uint8_t flag = 0;      // subset: reverse(16), secondary(256), supplementary(2048), duplicate(8)
    uint64_t name = 0;     // 64-bit hash of the read name
};

struct BamHeader {
    std::string text;
    std::vector<std::string> ref_names;
    std::vector<int64_t> ref_lens;
    std::string platform = "ILLUMINA";
    std::string sample = "SAMPLE";
    std::string sort = "coordinate";
};

struct AlnStore {
    std::vector<Aln> aln;
    std::vector<uint32_t> cigarena;
    std::string seqarena;
    std::vector<uint8_t> qualarena;
    BamHeader hdr;
    int32_t contig_id = -1;  // reference id we keep reads from
    int64_t contig_len = 0;

    // bin index
    int bin_shift = 14;      // 16 kb bins
    int64_t nbins() const { return (contig_len >> bin_shift) + 2; }
    std::vector<uint32_t> bin_start;  // size nbins+1 (prefix sums)
    std::vector<uint32_t> bin_order;

    void build_index() {
        int64_t nb = nbins();
        std::vector<uint32_t> counts(nb + 1, 0);
        std::vector<uint32_t> first(aln.size());
        for (size_t i = 0; i < aln.size(); i++) {
            const Aln &a = aln[i];
            if (a.pos < 0) { first[i] = 0; counts[1]++; continue; }
            int64_t b0 = ((int64_t)a.pos) >> bin_shift;
            int64_t b1 = ((int64_t)std::max(a.pos, a.end - 1)) >> bin_shift;
            if (b0 > nb - 1) b0 = nb - 1;
            if (b1 > nb - 1) b1 = nb - 1;
            if (b1 < b0) b1 = b0;
            first[i] = (uint32_t)b0;
            counts[b0 + 1]++;
            for (int64_t b = b0 + 1; b <= b1; b++) counts[b + 1]++;
        }
        bin_start.assign(nb + 1, 0);
        // counts[k] holds the number of entries in bin k-1
        std::vector<uint32_t> nb_per(nb, 0);
        for (int64_t b = 0; b < nb; b++) nb_per[b] = counts[b + 1];
        // need per-read span; recompute into a temporary list of (bin, idx)
        bin_start[0] = 0;
        for (int64_t b = 0; b < nb; b++) bin_start[b + 1] = bin_start[b] + nb_per[b];
        bin_order.assign(bin_start[nb], 0);
        std::vector<uint32_t> cur = bin_start;
        for (size_t i = 0; i < aln.size(); i++) {
            const Aln &a = aln[i];
            if (a.pos < 0) { bin_order[cur[0]++] = (uint32_t)i; continue; }
            int64_t b0 = first[i];
            int64_t b1 = ((int64_t)std::max(a.pos, a.end - 1)) >> bin_shift;
            if (b1 > nb - 1) b1 = nb - 1;
            if (b1 < b0) b1 = b0;
            for (int64_t b = b0; b <= b1; b++) bin_order[cur[b]++] = (uint32_t)i;
        }
    }

    // indices of alignments overlapping [s,e)
    template <class F>
    void query(int64_t s, int64_t e, F &&f) const {
        if (s < 0) s = 0;
        if (e > contig_len) e = contig_len;
        int64_t b0 = s >> bin_shift, b1 = (e - 1) >> bin_shift;
        int64_t nb = nbins();
        if (b0 < 0) b0 = 0;
        if (b1 > nb - 1) b1 = nb - 1;
        static thread_local std::vector<uint32_t> seen;
        static thread_local uint32_t stamp = 0;
        if (seen.size() < aln.size()) seen.resize(aln.size(), 0);
        stamp++;
        for (int64_t b = b0; b <= b1; b++) {
            for (uint32_t k = bin_start[b]; k < bin_start[b + 1]; k++) {
                uint32_t idx = bin_order[k];
                if (seen[idx] == stamp) continue;
                seen[idx] = stamp;
                const Aln &a = aln[idx];
                if (a.end <= s || (a.pos >= 0 ? a.pos : 0) >= e) continue;
                f(idx, a);
            }
        }
    }
};

inline uint64_t hash64(const char *s, int n) {
    uint64_t h = 1469598103934665603ULL;
    for (int i = 0; i < n; i++) {
        h ^= (uint8_t)s[i];
        h *= 1099511628211ULL;
    }
    return h;
}

// Parse one BAM record body (after the 4-byte block size).
inline bool parse_record(const uint8_t *b, uint32_t n, AlnStore &st, int32_t keep_ref) {
    if (n < 32) return false;
    int32_t refID, pos;
    memcpy(&refID, b, 4);
    memcpy(&pos, b + 4, 4);
    uint8_t l_rn = b[8], mapq = b[9];
    uint16_t n_cig, flag;
    uint32_t l_seq;
    int32_t next_ref, next_pos, tlen;
    memcpy(&n_cig, b + 12, 2);
    memcpy(&flag, b + 14, 2);
    memcpy(&l_seq, b + 16, 4);
    memcpy(&next_ref, b + 20, 4);
    memcpy(&next_pos, b + 24, 4);
    memcpy(&tlen, b + 28, 4);
    size_t off = 32;
    if (off + l_rn + 4 * (size_t)n_cig + (l_seq + 1) / 2 + l_seq > n) return false;
    if (flag & 0x400) { /* keep, marked in flags */ }
    if (refID != keep_ref) {
        // skip records not on our contig, but they still occupy the stream
        return false;
    }
    Aln a;
    a.pos = pos;
    a.mapq = mapq;
    a.flag = 0;
    if (flag & 16) a.flag |= 16;
    if (flag & 256) a.flag |= 32;   // secondary -> 32 marker
    if (flag & 2048) a.flag |= 64;  // supplementary
    if (flag & 1024) a.flag |= 8;   // duplicate
    if (flag & 1) a.flag |= 1;      // paired
    if (flag & 8) a.mate_pos = next_pos >= 0 ? next_pos : -1;
    a.name = hash64((const char *)(b + off), l_rn);
    off += l_rn;
    a.cig = (int64_t)st.cigarena.size();
    a.ncig = n_cig;
    const uint8_t *cp = b + off;
    int64_t p = pos, qend = 0;
    for (int i = 0; i < n_cig; i++) {
        uint32_t v;
        memcpy(&v, cp + 4 * i, 4);
        st.cigarena.push_back(v);
        uint8_t op = v & 0xf;
        uint32_t len = v >> 4;
        if (cig_ref_consumes(op)) p += len;
        qend += 0;
    }
    off += 4 * (size_t)n_cig;
    a.end = (int32_t)p;
    a.len = l_seq;
    // decode 4-bit sequence
    a.seq = (int64_t)st.seqarena.size();
    st.seqarena.resize(st.seqarena.size() + l_seq);
    static const char CODE[16] = {'N', 'A', 'C', 'M', 'G', 'R', 'S', 'V',
                                  'T', 'W', 'Y', 'H', 'K', 'D', 'B', 'N'};
    const uint8_t *sq = b + off;
    for (uint32_t i = 0; i < l_seq; i++) {
        uint8_t c = (i & 1) ? (sq[i >> 1] & 0xf) : (sq[i >> 1] >> 4);
        st.seqarena[a.seq + i] = CODE[c];
    }
    off += (l_seq + 1) / 2;
    a.qual = (int64_t)st.qualarena.size();
    st.qualarena.insert(st.qualarena.end(), b + off, b + off + l_seq);
    off += l_seq;
    st.aln.push_back(a);
    return true;
}

}  // namespace nfl
