// Pass-1 style pileup statistics dump (development/analysis helper).
#include <cstdio>
#include <fstream>
#include <algorithm>
#include <mutex>
#include <string>
#include <vector>

#include "aln.h"
#include "bam.h"
#include "pipeline.h"
#include "sequtil.h"

namespace nfl {

void dump_stats(const std::string &out, AlnStore &st, const Fasta &fa, int64_t lo, int64_t hi,
                int threads) {
    if (lo < 0) lo = 0;
    if (hi < 0 || hi > st.contig_len) hi = st.contig_len;
    const int64_t TILE = 200000;
    std::vector<int64_t> tiles;
    for (int64_t t = lo; t < hi; t += TILE) tiles.push_back(t);
    std::mutex mu;
    std::ofstream os(out);
    Pool pool(threads);
    std::vector<uint64_t> depth_hist(256, 0);
    for (size_t ti = 0; ti < tiles.size(); ti++) {
        int64_t ts = tiles[ti];
        int64_t te = std::min(ts + TILE, hi);
        pool.add([&] {
            int64_t W = te - ts;
            std::vector<uint16_t> dep(W, 0), rb(W * 4, 0), ins(W, 0), del(W, 0), clp(W, 0);
            std::vector<uint32_t> idxs;
            st.query(ts, te, [&](uint32_t i, const Aln &a) { idxs.push_back(i); });
            std::sort(idxs.begin(), idxs.end(), [&](uint32_t x, uint32_t y) {
                return st.aln[x].pos < st.aln[y].pos;
            });
            for (uint32_t ii : idxs) {
                const Aln &a = st.aln[ii];
                if (a.pos < 0) continue;
                if (a.flag & 8) continue;  // duplicate
                if (a.mapq < 20) continue;
                const uint32_t *cg = st.cigarena.data() + a.cig;
                const char *sq = st.seqarena.data() + a.seq;
                int32_t rp = a.pos, qp = 0;
                for (uint32_t k = 0; k < a.ncig; k++) {
                    uint8_t op = cg[k] & 0xf;
                    uint32_t l = cg[k] >> 4;
                    if (op == 0 || op == 7) {
                        for (uint32_t j = 0; j < l; j++) {
                            int64_t w = (int64_t)rp - ts;
                            if (w >= 0 && w < W) {
                                if (dep[w] < 60000) dep[w]++;
                                int b = base2int(sq[qp + j]);
                                if (b >= 0 && b < 4) {
                                    if (rb[w * 4 + b] < 60000) rb[w * 4 + b]++;
                                }
                            }
                            rp++;
                            qp++;
                        }
                    } else if (op == 8) {
                        rp += l;
                    } else if (op == 2 || op == 3) {
                        for (uint32_t j = 0; j < l; j++) {
                            int64_t w = (int64_t)(rp + (int32_t)j) - ts;
                            if (w >= 0 && w < W && del[w] < 60000) del[w]++;
                        }
                        rp += l;
                    } else if (op == 1) {
                        int64_t w = (int64_t)rp - 1 - ts;
                        if (w >= 0 && w < W && ins[w] < 60000) ins[w]++;
                        qp += l;
                    } else if (op == 4 || op == 5) {
                        if (qp == 0) {
                            int64_t w = rp - ts;
                            if (w >= 0 && w < W && clp[w] < 60000) clp[w]++;
                        } else if (qp == (int32_t)a.len) {
                            int64_t w = rp - ts;
                            if (w >= 0 && w < W && clp[w] < 60000) clp[w]++;
                        }
                        qp += l;
                    }
                }
            }
            std::lock_guard<std::mutex> lk(mu);
            for (int64_t w = 0; w < W; w++) {
                int64_t p = ts + w;
                depth_hist[std::min<int64_t>(dep[w], 255)]++;
                int rbmax = 0;
                for (int b = 0; b < 4; b++) rbmax = std::max(rbmax, (int)rb[w * 4 + b]);
                if (rbmax >= 2 || ins[w] >= 2 || del[w] >= 2 || clp[w] >= 3)
                    os << p << '\t' << dep[w] << '\t' << rb[w * 4] << '\t' << rb[w * 4 + 1] << '\t'
                       << rb[w * 4 + 2] << '\t' << rb[w * 4 + 3] << '\t' << ins[w] << '\t'
                       << del[w] << '\t' << clp[w] << '\n';
            }
        });
        if (pool.size() > 0 && (ti % 4 == 3)) pool.wait_idle();
    }
    pool.wait_idle();
    os.close();
    uint64_t tot = 0, sum = 0;
    for (size_t i = 0; i < depth_hist.size(); i++) {
        tot += depth_hist[i];
        sum += depth_hist[i] * i;
    }
    fprintf(stderr, "[stats] positions=%llu mean depth=%.2f\n", (unsigned long long)tot,
            tot ? (double)sum / (double)tot : 0.0);
    for (size_t i = 0; i < depth_hist.size(); i += 8)
        fprintf(stderr, "[stats]   depth %3zu: %llu\n", i, (unsigned long long)depth_hist[i]);
}

}  // namespace nfl
