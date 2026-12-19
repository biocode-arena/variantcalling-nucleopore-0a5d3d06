// BAM loading: block scan + parallel inflate + sequential record decode.
#include <cstdio>
#include <cstring>
#include <vector>

#include "aln.h"
#include "bam.h"
#include "pipeline.h"

namespace nfl {

void load_alignments(const std::string &path, uint64_t skip_unc, AlnStore &st, int32_t keep,
                     int threads) {
    uint32_t first_bs = 0;
    if (!Bgzf::is_bgzf(path, &first_bs)) fail(path + " is not BGZF-compressed BAM");
    FILE *fp = fopen(path.c_str(), "rb");
    if (!fp) fail("cannot open " + path);
    if (fseek(fp, 0, SEEK_SET) != 0) fail("seek failed");

    Pool pool(threads > 1 ? threads - 1 : 1);
    const int NB = 128;  // blocks per chunk
    std::vector<uint8_t> cbuf;
    std::vector<uint8_t> obuf((size_t)NB * 65536);
    std::vector<uint32_t> csoff(NB), csize(NB), osize(NB);
    std::vector<uint8_t> pending;
    size_t pend_base = 0;  // absolute record-stream offset of pending[0]

    st.cigarena.reserve(1 << 22);
    st.seqarena.reserve(1 << 27);
    st.qualarena.reserve(1 << 27);
    st.aln.reserve(1 << 21);

    // pending stream is kept contiguous: `base` = file-stream offset of pending[0]
    uint64_t base = 0;
    size_t total_records = 0;
    bool eof = false;
    while (!eof) {
        // ---- read a chunk of blocks ----
        cbuf.clear();
        int nb = 0;
        uint8_t hdrb[16];
        for (int i = 0; i < NB; i++) {
            if (fread(hdrb, 1, 12, fp) != 12) {
                eof = true;
                break;
            }
            if (hdrb[0] != 0x1f || hdrb[1] != 0x8b) {
                eof = true;
                break;
            }
            if (!(hdrb[3] & 4)) fail("BGZF block without extra field");
            int xlen = hdrb[10] | (hdrb[11] << 8);
            uint8_t xb[256];
            if (xlen > 250) fail("xlen too big");
            if (fread(xb, 1, xlen, fp) != (size_t)xlen) {
                eof = true;
                break;
            }
            uint32_t bsize = 0;
            int p = 0;
            while (p + 4 <= xlen) {
                int sl = xb[p + 2] | (xb[p + 3] << 8);
                if (xb[p] == 'B' && xb[p + 1] == 'C' && sl == 2) {
                    bsize = (uint32_t)(xb[p + 4] | (xb[p + 5] << 8)) + 1;
                    break;
                }
                p += 4 + sl;
            }
            if (!bsize) fail("BGZF block without BC subfield");
            size_t hdr_bytes = 12 + (size_t)xlen;
            size_t need = bsize - hdr_bytes;
            size_t bstart = cbuf.size();
            cbuf.insert(cbuf.end(), hdrb, hdrb + 12);
            cbuf.insert(cbuf.end(), xb, xb + xlen);
            size_t at = cbuf.size();
            cbuf.resize(at + need);
            if (fread(cbuf.data() + at, 1, need, fp) != need) {
                eof = true;
                cbuf.resize(bstart);
                break;
            }
            csoff[nb] = (uint32_t)bstart;
            csize[nb] = bsize;
            nb++;
        }
        if (nb == 0) break;
        // ---- inflate in parallel ----
        for (int i = 0; i < nb; i++) {
            pool.add([&cbuf, &obuf, &osize, i, &csoff, &csize] {
                osize[i] = Bgzf::inflate_block(cbuf.data() + csoff[i], csize[i],
                                               obuf.data() + (size_t)i * 65536, 65536);
            });
        }
        pool.wait_idle();
        // ---- compact into a contiguous stream appended to pending ----
        size_t cum = 0;
        for (int i = 0; i < nb; i++) {
            if (cum != (size_t)i * 65536)
                memmove(obuf.data() + cum, obuf.data() + (size_t)i * 65536, osize[i]);
            cum += osize[i];
        }
        if (skip_unc > 0) {
            size_t k = (size_t)std::min<uint64_t>(skip_unc, cum);
            memmove(obuf.data(), obuf.data() + k, cum - k);
            cum -= k;
            skip_unc -= k;
        }
        pending.insert(pending.end(), obuf.data(), obuf.data() + cum);
        // ---- decode records: parsing restarts at pending[0], which holds the
        //      leading bytes of a record that spilled over from the last chunk
        size_t off = 0;
        size_t limit = pending.size();
        while (off + 4 <= limit) {
            uint32_t bs;
            memcpy(&bs, pending.data() + off, 4);
            if (bs < 32 || bs > (1u << 27)) {
                fprintf(stderr, "corrupt record size at stream offset %zu (value %u)\n",
                        pend_base + off, bs);
                fail("corrupt record size");
            }
            if (off + 4 + (size_t)bs > limit) break;
            if (parse_record(pending.data() + off + 4, bs, st, keep)) total_records++;
            off += 4 + (size_t)bs;
            base += 4 + (size_t)bs;
        }
        if (off > 0) {
            if (off < limit) {
                std::vector<uint8_t> rest(pending.begin() + off, pending.end());
                pend_base += off;
                pending.swap(rest);
            } else {
                pend_base += off;
                pending.clear();
            }
        }
        if (eof && !pending.empty()) {
            fprintf(stderr, "[io] warning: %zu trailing bytes (partial record) ignored\n",
                    pending.size());
            break;
        }
    }
    fclose(fp);
    fprintf(stderr, "[io] decoded %zu records on contig %d\n", total_records, keep);
}

}  // namespace nfl
