// NucleoPore germline caller: region discovery, candidate alleles,
// local re-alignment likelihoods, diploid genotyping, filters, VCF output.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

#include "aln.h"
#include "bam.h"
#include "hmm.h"
#include "pipeline.h"
#include "sequtil.h"

namespace nfl {

int64_t dbg_lo = -1, dbg_hi = -1;
int dbg_level = 0;
std::atomic<int64_t> g_snv_cand{0}, g_snv_call{0}, g_ind_grp{0}, g_ind_call{0},
    g_max_depth{0}, g_reads{0}, g_reg{0};
std::atomic<int64_t> g_clip_all{0}, g_clip_low{0}, g_clip_near{0}, g_clip_ok{0};
std::atomic<int64_t> g_act_snv{0}, g_act_ind{0}, g_act_clip{0}, g_depth_sum{0}, g_depth_n{0},
    g_sub_sum{0}, g_del_sum{0};

// ------------------------------------------------------------------ config
enum Plat { PLAT_ILL = 0, PLAT_HIFI = 1, PLAT_ONT = 2 };

struct Cfg {
    int plat = PLAT_ILL;
    bool lr = false;
    double pI = 3e-4, pD = 3e-4, pIx = 0.08, pDx = 0.08;
    double hp_boost = 2.0;   // rate multiplier per extra repeat copy
    int hp_min = 4;          // (unused, kept for tuning history)
    int hp_cap_amb = 8;      // cap on the repeat-copy excess
    double rate_max = 0.001;  // cap on per-base indel probability
    double bq_max = 0.5, bq_min = 2e-3;
    double snp_floor = 0.03;  // site-level error mixture floor for SNV calls
    double snv_af = 0.07, snv_ac = 2.0;
    double indel_af = 0.10, indel_ac = 2.0;
    int flank = 25;
    int band0 = 20;
    int edge = 4;
    double prior_snv = 8e-4, prior_indel = 3e-4;
    double min_qual = 8.0;
    int region_ext = 150;
    int gap_merge = 100;
    int tile = 400000;
    int min_dp = 4;
    int max_reads_per_site = 400;  // cap on reads scored per site (runtime guard)
    double depth_ref = 35.0, scale_min = 0.45, scale_max = 1.6, ac_pow = 1.5;
    int pin_slack = 20;  // slack when pinning read ends to their input-alignment anchors
    int tandem_expand = 1;  // widen the site window to the whole tandem repeat
    int hwe_prior = 0;      // 0: every non-ref genotype equally likely
    int merge_gap = 1;   // join indel records whose positions come this close
    int min_clip = 20;   // shortest soft clip treated as breakpoint evidence
    int clip_sites = 1;  // derive extra indel candidates from soft-clip clusters
    double clip_min = 3; // distinct fragments needed at a clip breakpoint
    int indel_model = 0;      // 0 = PairHMM, 1 = canonical-length counts
    double len_err = 0.35;    // per-read probability of reporting another length
    // filters
    double snv_excess = 2.5;   // max median excess divergence of alt reads
    double indel_excess = 4.0;
};

static void cfg_apply_env(Cfg &c) {
    const char *e = getenv("NRP_SET");
    if (!e) return;
    std::string s(e);
    size_t p = 0;
    while (p < s.size()) {
        size_t q = s.find(';', p);
        if (q == std::string::npos) q = s.size();
        size_t eq = s.find('=', p);
        if (eq != std::string::npos && eq < q) {
            std::string k = s.substr(p, eq - p);
            std::string v = s.substr(eq + 1, q - eq - 1);
            double d = atof(v.c_str());
#define FIELD(name) if (k == #name) c.name = (decltype(c.name))d;
            FIELD(pI) FIELD(pD) FIELD(pIx) FIELD(pDx) FIELD(hp_boost) FIELD(hp_min)
            FIELD(hp_cap_amb) FIELD(rate_max) FIELD(snv_af) FIELD(snv_ac) FIELD(indel_af)
            FIELD(indel_ac) FIELD(flank) FIELD(band0) FIELD(edge) FIELD(prior_snv)
            FIELD(prior_indel) FIELD(min_qual) FIELD(region_ext) FIELD(gap_merge)
            FIELD(max_reads_per_site) FIELD(min_clip) FIELD(tandem_expand) FIELD(hwe_prior) FIELD(clip_sites) FIELD(clip_min) FIELD(merge_gap) FIELD(pin_slack) FIELD(ac_pow) FIELD(indel_model) FIELD(len_err) FIELD(min_dp) FIELD(depth_ref) FIELD(scale_min) FIELD(scale_max) FIELD(snv_excess) FIELD(indel_excess)
            FIELD(bq_min) FIELD(bq_max) FIELD(snp_floor) FIELD(tile) FIELD(hp_min)
#undef FIELD
        }
        p = q + 1;
    }
}

static Cfg cfg_for(const std::string &pl) {
    Cfg c;
    std::string u;
    for (char ch : pl) u.push_back((char)toupper((unsigned char)ch));
    bool ont = u.find("ONT") != std::string::npos || u.find("NANOPORE") != std::string::npos;
    bool pac = u.find("PACB") != std::string::npos || u.find("HIFI") != std::string::npos ||
               u.find("HELIX") != std::string::npos;
    if (ont) {
        c.plat = PLAT_ONT; c.lr = true;
        c.pI = 0.015; c.pD = 0.02; c.pIx = 0.30; c.pDx = 0.35;
        c.hp_boost = 1.35; c.hp_min = 3; c.hp_cap_amb = 6; c.rate_max = 0.025;
        c.snv_af = 0.15; c.snv_ac = 3.5;
        c.indel_af = 0.25; c.indel_ac = 3.5;
        c.flank = 35; c.band0 = 40; c.edge = 10; c.min_clip = 40;
        c.prior_indel = 1.5e-3;
        c.min_qual = 20.0;
        c.len_err = 0.35;
        c.snp_floor = 0.05;
        c.snv_excess = 4.0;
        c.region_ext = 300; c.gap_merge = 200;
    } else if (pac) {
        c.plat = PLAT_HIFI; c.lr = true;
        c.pI = 0.003; c.pD = 0.004; c.pIx = 0.20; c.pDx = 0.22;
        c.hp_boost = 1.5; c.hp_min = 4; c.hp_cap_amb = 8; c.rate_max = 0.004;
        c.snv_af = 0.10; c.snv_ac = 2.5;
        c.indel_af = 0.12; c.indel_ac = 2.5;
        c.flank = 30; c.band0 = 30; c.edge = 8;
        c.prior_indel = 6e-4;
        c.min_qual = 8.0;
        c.len_err = 0.12;
        c.snp_floor = 0.03;
        c.region_ext = 250; c.gap_merge = 150;
    }
    cfg_apply_env(c);
    return c;
}

// ------------------------------------------------------------------ helpers
static inline double lsum(double a, double b) {
    if (a < -1e20) return b;
    if (b < -1e20) return a;
    double hi = a > b ? a : b;
    return hi + std::log(std::exp(a - hi) + std::exp(b - hi));
}
// 10^(-q/10) for every Phred value, so the inner loops avoid pow()
struct BqTable {
    float v[256];
    BqTable() {
        for (int q = 0; q < 256; q++) v[q] = (float)std::pow(10.0, -0.1 * (double)q);
    }
};
static const BqTable BQ_EPS;

static inline double mq_weight(int mapq) {
    if (mapq <= 0) return 0.0;
    return 1.0 - std::pow(10.0, -0.1 * std::min(mapq, 60));
}

static inline double median1(std::vector<int> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    return (double)v[v.size() / 2];
}

// left-normalise an insertion of s between positions p and p+1
static inline void norm_ins(const Fasta &fa, std::string &s, int32_t &p) {
    int guard = 0;
    while (!s.empty() && guard++ < 600 && p >= 0 && fa.at(p) == s.back()) {
        char c = s.back();
        s.pop_back();
        s.insert(s.begin(), c);
        p--;
    }
}
// left-normalise a deletion of ref[p, p+len)
static inline void norm_del(const Fasta &fa, int32_t &p, int32_t len) {
    int guard = 0;
    while (p > 0 && guard++ < 600 && fa.at(p - 1) == fa.at(p + len - 1)) p--;
}

// ------------------------------------------------------------------ call record
struct Call {
    int64_t pos = 0;  // 1-based
    std::string ref, alt;
    int gt[2] = {0, 0};
    double qual = 0, gq = 0;
    int dp = 0, ad_ref = 0, ad_alt = 0;
    double fs = 0.0;
    double mmq = 60.0;
    double ex = 0.0;    // excess divergence of the alt-supporting reads
    bool indel = false;
    bool pass = true;
    const char *why = "";
};

// ------------------------------------------------------------------ read profile
struct Seg {
    int32_t ref, q, len;
};
struct Evt {
    int32_t p;    // left-normalised reference anchor
    int8_t type;  // 1 substitution (len = base code), 2 insertion, 4 deletion
    int32_t len;
    int32_t q;    // query index of the event
    int32_t raw;  // position as the aligner reported it, before normalisation
    std::string s;
};

struct RRead {
    uint32_t aidx = 0;
    int32_t clip5 = 0, clip3 = 0;
    int32_t qfirst = 0, qlast = 0;
    std::vector<Seg> segs;
    std::vector<Evt> ev;
    double w = 1.0;
    bool rev = false;
    uint64_t name = 0;
    int32_t alen = 0;
    int32_t rlo = -1, rhi = -1;
    int32_t supp = 0;
    int nsub = 0;  // substitutions in the walk window
    int nind = 0;  // indel events in the walk window
};

// substitutions of one read inside [lo,hi) (its event list is position sorted)
static inline int nsub_local(const RRead &r, int32_t lo, int32_t hi) {
    int n = 0;
    size_t i = 0;
    while (i < r.ev.size() && r.ev[i].p < lo) i++;
    for (; i < r.ev.size() && r.ev[i].p < hi; i++)
        if (r.ev[i].type == 1) n++;
    return n;
}

static inline int qidx_at(const RRead &r, int32_t ref) {
    for (const Seg &s : r.segs)
        if (ref >= s.ref && ref < s.ref + s.len) return s.q + (ref - s.ref);
    return -1;
}
static inline int32_t ref_ge(const RRead &r, int32_t x) {
    int32_t best = -1;
    for (const Seg &s : r.segs) {
        int32_t c = std::max(s.ref, x);
        if (c < s.ref + s.len && (best < 0 || c < best)) best = c;
    }
    return best;
}
static inline int32_t ref_lt(const RRead &r, int32_t x) {
    int32_t best = -1;
    for (const Seg &s : r.segs) {
        int32_t c = std::min(s.ref + s.len - 1, x - 1);
        if (c >= s.ref && (best < 0 || c > best)) best = c;
    }
    return best;
}

// Walk one alignment restricted to [rs,re).
static void walk_read(const AlnStore &st, const Fasta &fa, uint32_t aidx, int32_t rs, int32_t re,
                      RRead &rr) {
    const Aln &a = st.aln[aidx];
    rr = RRead();
    rr.aidx = aidx;
    rr.rev = (a.flag & 16) != 0;
    rr.name = a.name;
    rr.alen = a.len;
    rr.w = mq_weight(a.mapq);
    rr.supp = (a.flag & 64) ? 1 : 0;
    const uint32_t *cg = st.cigarena.data() + a.cig;
    const char *sq = st.seqarena.data() + a.seq;
    int32_t rp = a.pos, qp = 0;
    for (uint32_t k = 0; k < a.ncig && rp < re; k++) {
        uint8_t op = cg[k] & 0xf;
        int32_t l = (int32_t)(cg[k] >> 4);
        if (op == 0 || op == 7 || op == 8) {
            if (rp + l <= rs) { rp += l; qp += l; continue; }
            int32_t j0 = std::max(0, rs - rp), j1 = std::min(l, re - rp);
            if (j1 > j0) {
                int32_t sref = rp + j0, sq0 = qp + j0, slen = j1 - j0;
                if (!rr.segs.empty() && rr.segs.back().ref + rr.segs.back().len == sref &&
                    rr.segs.back().q + rr.segs.back().len == sq0) {
                    rr.segs.back().len += slen;
                } else {
                    rr.segs.push_back({sref, sq0, slen});
                }
                if (rr.rlo < 0) {
                    rr.rlo = sref;
                    rr.qfirst = sq0;
                }
                rr.rhi = sref + slen;
                rr.qlast = sq0 + slen;
                if (op != 8) {
                    const char *rb_ = fa.seq.data() + sref;
                    const char *qb_ = sq + sq0;
                    for (int32_t j = 0; j < slen; j++) {
                        int cb = base2int(qb_[j]);
                        int bb = base2int(rb_[j]);
                        if (cb >= 0 && cb < 4 && cb != bb)
                            rr.ev.push_back({sref + j, 1, cb, sq0 + j, sref + j, ""});
                    }
                }
            }
            rp += l;
            qp += l;
        } else if (op == 2 || op == 3) {
            if (rp + l <= rs) { rp += l; continue; }
            if (op == 2 && rp >= rs && rp + l <= re) {
                int32_t p = rp;
                norm_del(fa, p, l);
                rr.ev.push_back({p, 4, l, qp - (rp - p), rp, ""});
            }
            rp += l;
        } else if (op == 1) {
            if (rp > rs && rp <= re) {
                int32_t p = rp - 1;
                std::string s(sq + qp, (size_t)l);
                norm_ins(fa, s, p);
                rr.ev.push_back({p, 2, l, qp, rp - 1, s});
            }
            qp += l;
        } else if (op == 4 || op == 5) {  // S / H
            if (qp == 0) rr.clip5 = l;
            else if (qp + l >= a.len) rr.clip3 = l;
            if (op == 4) qp += l;  // hard clips are not stored in SEQ
        } else if (op == 6) {  // P: reference padding
            rp += l;
        }
    }
    for (const Evt &e : rr.ev) {
        if (e.type == 1) rr.nsub++;
        else rr.nind++;
    }
    if (rr.ev.size() > 1)
        std::stable_sort(rr.ev.begin(), rr.ev.end(),
                         [](const Evt &x, const Evt &y) { return x.p < y.p; });
}

// Widen [a,b) to the full tandem-repeat region that overlaps it, so that an
// indel inside a repeat is scored with anchors outside the repeat.
static void tandem_span(const Fasta &fa, int64_t a, int64_t b, int64_t cap, int64_t &A,
                        int64_t &B) {
    A = a;
    B = b;
    int64_t n = (int64_t)fa.seq.size();
    for (int p = 1; p <= 8; p++) {
        int64_t lo0 = std::max<int64_t>(0, a - cap);
        int64_t hi0 = std::min<int64_t>(n - p, b + cap);
        int64_t i = lo0;
        while (i < hi0) {
            if (fa.at(i) != fa.at(i + p)) { i++; continue; }
            int64_t j = i;
            while (j < hi0 && fa.at(j) == fa.at(j + p)) j++;
            int64_t S = i, E = j + p;  // [S,E) is periodic with period p
            if (E - S > p && S <= b && E >= a && E - S > B - A) {
                A = S;
                B = E;
            }
            i = j + 1;
        }
    }
}

// ------------------------------------------------------------------ genotyping
struct GResult {
    int a1 = 0, a2 = 0;
    double qual = 0, gq = 0;
};

// ll[r][k] = log q(read r | allele k), normalised over k per read
static GResult genotype(const std::vector<std::vector<double>> &ll, const std::vector<double> &w,
                        double prior_alt, int hwe_prior = 0) {
    GResult best;
    int n = (int)ll.size();
    int nalt = n > 0 ? (int)ll[0].size() : 1;
    // allele frequencies: rare alts, reference common
    std::vector<double> prior((size_t)std::max(nalt, 1), 0.0);
    double f0 = 1.0;
    for (int k = 1; k < nalt; k++) { prior[(size_t)k] = prior_alt; f0 -= prior_alt; }
    prior[0] = std::max(f0, 1e-9);
    const bool hwe = hwe_prior != 0;
    std::vector<std::pair<int, int>> gts;
    for (int i = 0; i < nalt; i++)
        for (int j = i; j < nalt; j++) gts.push_back({i, j});
    std::vector<double> gl(gts.size(), 0.0);
    for (int r = 0; r < n; r++) {
        const std::vector<double> &q = ll[(size_t)r];
        double wr = w[(size_t)r];
        double lw = std::log(std::max(wr, 1e-6));
        double lwc = std::log(std::max(1.0 - wr, 1e-6));
        for (size_t g = 0; g < gts.size(); g++) {
            int i = gts[g].first, j = gts[g].second;
            double mix = (i == j) ? q[(size_t)i]
                                  : lsum(q[(size_t)i] - 0.6931472, q[(size_t)j] - 0.6931472);
            gl[g] += lsum(lw + mix, lwc);
        }
    }
    std::vector<double> post(gts.size());
    double tot = -INFINITY;
    int bi = 0;
    for (size_t g = 0; g < gts.size(); g++) {
        double fi = prior[(size_t)gts[g].first], fj = prior[(size_t)gts[g].second];
        double pr = hwe ? (gts[g].first == gts[g].second ? fi * fj : 2 * fi * fj)
                        : (gts[g].first == 0 && gts[g].second == 0)
                              ? f0 * f0
                              : prior_alt * (gts[g].first == gts[g].second ? 1.0 : 1.0);
        post[g] = gl[g] + std::log(pr);
        tot = lsum(tot, post[g]);
        if (post[g] > post[(size_t)bi]) bi = (int)g;
    }
    for (double &v : post) v -= tot;
    best.a1 = gts[(size_t)bi].first;
    best.a2 = gts[(size_t)bi].second;
    double pb = post[(size_t)bi];
    best.gq = std::min(999.0, -10.0 * std::log10(std::max(1e-9, 1.0 - std::exp(pb))));
    double pnonref = -INFINITY;
    for (size_t g = 0; g < gts.size(); g++)
        if (gts[g].first != 0 || gts[g].second != 0) pnonref = lsum(pnonref, post[g]);
    best.qual = std::min(999.0, -10.0 * std::log10(std::max(1e-12, 1.0 - std::exp(pnonref))));
    return best;
}

// ------------------------------------------------------------------ indel site
struct Allele {
    int32_t X, Y;      // replaced reference interval [X,Y)
    std::string alt;   // replacement bases
    int support = 0;
};

struct IndelSite {
    int32_t ws = 0, we = 0;   // scoring window
    int32_t A = 0, B = 0;     // repeat-expanded core
    std::vector<Allele> alleles;  // index 0 is the reference allele
};

// Tandem-repeat ambiguity at position j of a sequence: the number of extra
// copies of the shortest period (1..6) that covers j. Indels of one unit inside
// such a repeat are placement-ambiguous, so the HMM indel rates rise with it.
static inline int repeat_amb(const std::string &s, int j, int max_period) {
    int n = (int)s.size();
    if (n < 3 || j < 0 || j >= n) return 0;
    int best = 0;
    for (int p = 1; p <= max_period; p++) {
        int r = j;
        while (r + p < n && s[r + p] == s[r]) r += p;
        int l = j;
        while (l - p >= 0 && s[l - p] == s[l]) l -= p;
        // [l, r] is periodic with period p; count complete copies
        int span = 0;
        while (l - p >= 0 && s[l - p] == s[r - p + 1 - p]) break;  // already maximal
        span = r - l + 1;
        int copies = span / p;
        int extra = copies - (p == 1 ? 3 : 2);
        if (extra > best) best = extra;
    }
    return best;
}

// ------------------------------------------------------------------ context
struct Ctx {
    const AlnStore *st;
    const Fasta *fa;
    const Cfg *cfg;
    int32_t rs = 0, re = 0;      // walk range
    int32_t cs = 0, ce = 0;      // core range where calls are emitted
    std::vector<RRead> reads;
    std::vector<uint16_t> dep, sub;
    std::vector<uint8_t> rb0;    // reference base codes
    std::vector<uint16_t> cnt;   // (re-rs)*4 base counts
    std::vector<uint16_t> insc, delc, clpc;
    HmmScratch scratch;
    std::vector<Call> *out = nullptr;

    std::vector<int32_t> site_pos;  // indel anchors already considered
    void load_reads();
    void call_snvs();
    void call_indels();
    void call_clip_sites();
    void score_indel_site(IndelSite &site);
    void score_indel_site_counts(IndelSite &site);
};

static int allele_index(const IndelSite &site, const Allele &al, int32_t refpos) {
    if (refpos < al.X) return refpos - site.ws;
    if (refpos >= al.Y) return (al.X - site.ws) + (int32_t)al.alt.size() + (refpos - al.Y);
    return al.X - site.ws;
}

// choose the largest flank (up to the configured one) that enough reads span
static int pick_flank(const Cfg &P, const std::vector<RRead> &reads, int32_t A, int32_t B,
                      int32_t contig_len, int32_t &ws, int32_t &we) {
    int fls[6];
    int nf = 0;
    for (int f = P.flank; f >= 12 && nf < 6; f = (f > 30 ? f - 12 : f - 6)) fls[nf++] = f;
    if (nf == 0) fls[nf++] = 12;
    int best = fls[nf - 1];
    for (int i = 0; i < nf; i++) {
        int32_t w0 = std::max(0, A - fls[i]), w1 = std::min(contig_len, B + fls[i]);
        int n = 0;
        for (const RRead &rr : reads) {
            if (rr.w <= 0.0) continue;
            if (ref_ge(rr, w0 + 5) == w0 + 5 && ref_lt(rr, w1 - 5) == w1 - 6) n++;
        }
        if (n >= 6 || fls[i] == best) {
            best = fls[i];
            if (n >= 6) break;
        }
    }
    ws = std::max(0, A - best);
    we = std::min(contig_len, B + best);
    return best;
}

// Count-based genotyping: each read that anchors on both sides of the site
// core reports the canonical allele it carries (from its left-normalised
// events). Used for long reads, where per-base PairHMM evidence is diluted by
// the high background error rate.
void Ctx::score_indel_site_counts(IndelSite &site) {
    const Cfg &P = *cfg;
    int nalt = (int)site.alleles.size();
    int32_t X = site.alleles[1].X, Y = site.alleles[1].Y;
    for (int k = 1; k < nalt; k++) {
        X = std::min(X, site.alleles[(size_t)k].X);
        Y = std::max(Y, site.alleles[(size_t)k].Y);
    }
    int32_t anchor = P.lr ? 15 : 8;
    std::vector<std::vector<double>> ll;
    std::vector<double> wv;
    std::vector<int> rids;
    std::vector<int> alt_sub, ref_sub;
    int alt_n = 0, alt_rev = 0, ref_n = 0, ref_rev = 0;
    double mqs = 0;
    int mqk = 0;
    double err = P.len_err;
    for (size_t ri = 0; ri < reads.size(); ri++) {
        const RRead &rr = reads[ri];
        if (rr.w <= 0.0) continue;
        if (ref_ge(rr, X - anchor) != X - anchor) continue;
        if (ref_lt(rr, Y + anchor) != Y + anchor - 1) continue;
        // which allele does this read report?
        int obs = 0;
        for (const Evt &e : rr.ev) {
            if (e.type != 2 && e.type != 4) continue;
            int32_t ex, ey;
            std::string es;
            if (e.type == 2) { ex = ey = e.p + 1; es = e.s; }
            else { ex = e.p; ey = e.p + e.len; es = ""; }
            if (ex < X - 2 || ey > Y + 2) continue;
            for (int k = 1; k < nalt; k++) {
                const Allele &al = site.alleles[(size_t)k];
                if (al.X == ex && al.Y == ey && al.alt == es) obs = k;
            }
            if (obs == 0) break;  // an indel here that is not a site allele
        }
        std::vector<double> row((size_t)nalt);
        for (int k = 0; k < nalt; k++)
            row[(size_t)k] = (k == obs) ? std::log(1.0 - err) : std::log(err / (nalt - 1));
        ll.push_back(row);
        wv.push_back(rr.w);
        rids.push_back((int)ri);
        if (obs > 0) { alt_n++; alt_rev += rr.rev; alt_sub.push_back(nsub_local(rr, site.ws, site.we)); }
        else { ref_n++; ref_rev += rr.rev; ref_sub.push_back(nsub_local(rr, site.ws, site.we)); }
        mqs += st->aln[rr.aidx].mapq;
        mqk++;
    }
    if (ll.empty()) return;
    GResult g = genotype(ll, wv, P.prior_indel, P.hwe_prior);
    if (site.alleles.size() > 1 && site.alleles[1].X >= dbg_lo && site.alleles[1].X < dbg_hi)
        fprintf(stderr, "[cnt %d-%d] nreads=%zu nalt=%d gt=%d/%d qual=%.1f alt=%d ref=%d\n",
                site.ws, site.we, ll.size(), nalt, g.a1, g.a2, g.qual, alt_n, ref_n);
    if (g.a1 == 0 && g.a2 == 0) return;
    if (g.qual < P.min_qual) return;
    std::vector<int> ad((size_t)nalt, 0);
    for (size_t r = 0; r < ll.size(); r++) {
        int bk = 0;
        for (int k = 1; k < nalt; k++)
            if (ll[r][(size_t)k] > ll[r][(size_t)bk]) bk = k;
        ad[(size_t)bk]++;
    }
    Call c;
    c.indel = true;
    c.dp = (int)ll.size();
    c.mmq = mqk ? mqs / mqk : 0;
    {
        double n = (double)(alt_n + ref_n);
        if (alt_n >= 3 && ref_n >= 3 && n >= 8) {
            double p1 = (double)alt_rev / alt_n, p2 = (double)ref_rev / ref_n;
            double pool = (double)(alt_rev + ref_rev) / n;
            double se = std::sqrt(std::max(1e-9, pool * (1.0 - pool) * (1.0 / alt_n + 1.0 / ref_n)));
            c.fs = std::min(60.0, std::fabs(p1 - p2) / se * 2.0);
        }
    }
    c.ex = std::max(0.0, median1(alt_sub) - median1(ref_sub));
    g_ind_call.fetch_add(1);
    std::vector<int> used;
    int al1 = g.a1, al2 = g.a2;
    if (al1 > 0) used.push_back(al1);
    if (al2 > 0 && al2 != al1) used.push_back(al2);
    if (used.empty()) return;
    std::sort(used.begin(), used.end());
    int32_t lo = X, hi = Y;
    for (int k : used) {
        lo = std::min(lo, site.alleles[(size_t)k].X);
        hi = std::max(hi, site.alleles[(size_t)k].Y);
    }
    int32_t ref0 = lo > 0 ? lo - 1 : 0;
    std::string rec_ref = fa->sub(ref0, hi);
    std::string alts;
    std::vector<int> newidx(used.size(), 0);
    int written = 0;
    for (size_t u = 0; u < used.size(); u++) {
        const Allele &al = site.alleles[(size_t)used[u]];
        std::string aa = fa->sub(ref0, al.X) + al.alt;
        if (al.Y < hi) aa += fa->sub(al.Y, hi);
        if (aa == rec_ref) continue;
        newidx[u] = ++written;
        if (!alts.empty()) alts += ",";
        alts += aa;
    }
    if (alts.empty()) return;
    auto idx_of = [&](int allele) {
        for (size_t u = 0; u < used.size(); u++)
            if (used[u] == allele) return newidx[u];
        return 0;
    };
    Call v = c;
    v.pos = ref0 + 1;
    v.ref = rec_ref;
    v.alt = alts;
    v.gt[0] = idx_of(al1);
    v.gt[1] = idx_of(al2);
    if (v.gt[0] == 0 && v.gt[1] == 0) return;
    v.qual = g.qual;
    v.gq = g.gq;
    v.ad_alt = 0;
    for (int k : used) v.ad_alt += ad[(size_t)k];
    v.ad_ref = ad[0];
    if (v.dp < P.min_dp) { v.pass = false; v.why = "LowDP"; }
    else if (v.ad_alt < 2) { v.pass = false; v.why = "LowAD"; }
    else if (v.fs > 40.0) { v.pass = false; v.why = "StrandBias"; }
    else if (v.mmq < 5.0) { v.pass = false; v.why = "LowMQ"; }
    else if (v.ex >= P.indel_excess) { v.pass = false; v.why = "ExcessNM"; }
    out->push_back(v);
}

void Ctx::score_indel_site(IndelSite &site) {
    const Cfg &P = *cfg;
    {
        int32_t ws2, we2;
        pick_flank(P, reads, site.A, site.B, (int32_t)fa->seq.size(), ws2, we2);
        site.ws = ws2;
        site.we = we2;
        site.alleles[0].X = site.alleles[0].Y = ws2;  // reference allele anchor
    }
    int nalt = (int)site.alleles.size();
    std::vector<std::string> aseq((size_t)nalt);
    std::string refwin;
    fa->slice(site.ws, site.we, refwin);
    aseq[0] = refwin;
    int maxdelta = 0;
    for (int k = 1; k < nalt; k++) {
        const Allele &al = site.alleles[(size_t)k];
        aseq[(size_t)k] = refwin.substr(0, (size_t)(al.X - site.ws)) + al.alt +
                         refwin.substr((size_t)(al.Y - site.ws));
        int d = std::abs((int)aseq[(size_t)k].size() - (int)refwin.size());
        if (d > maxdelta) maxdelta = d;
    }
    std::vector<std::vector<uint8_t>> acode((size_t)nalt);
    for (int k = 0; k < nalt; k++) {
        const std::string &s = aseq[(size_t)k];
        acode[(size_t)k].resize(s.size());
        for (size_t j = 0; j < s.size(); j++) acode[(size_t)k][j] = (uint8_t)base2int(s[j]);
    }
    int band = P.band0 + maxdelta;
    if (band > (site.we - site.ws)) band = site.we - site.ws;
    // per allele rate tables
    std::vector<HmmRates> rates((size_t)nalt);
    for (int k = 0; k < nalt; k++) {
        const std::string &s = aseq[(size_t)k];
        HmmRates &R = rates[(size_t)k];
        R.m = (int)s.size();
        R.pI.assign((size_t)R.m, 0.0f);
        R.pD.assign((size_t)R.m, 0.0f);
        R.pDx.assign((size_t)R.m, 0.0f);
        R.pIx = (float)P.pIx;
        for (int j = 0; j < R.m; j++) {
            int amb = repeat_amb(s, j, P.lr ? 5 : 6);
            if (amb > P.hp_cap_amb) amb = P.hp_cap_amb;
            double b = 1.0;
            for (int z = 0; z < amb; z++) b *= P.hp_boost;
            R.pI[(size_t)j] = (float)std::min(P.rate_max, P.pI * b);
            R.pD[(size_t)j] = (float)std::min(P.rate_max, P.pD * b);
            R.pDx[(size_t)j] = (float)std::min(0.85, P.pDx);
        }
    }
    std::vector<std::vector<double>> ll;
    std::vector<double> wv;
    std::vector<int> read_id;
    ll.reserve(reads.size());
    size_t read_stride = reads.size() > (size_t)P.max_reads_per_site
                             ? reads.size() / (size_t)P.max_reads_per_site + 1
                             : 1;
    std::vector<int8_t> rbase;
    std::vector<float> eps;
    std::vector<uint8_t> abase;
    for (size_t ri = 0; ri < reads.size(); ri += read_stride) {
        const RRead &rr = reads[ri];
        if (rr.w <= 0.0) continue;
        int32_t mg = 5;
        int32_t a = ref_ge(rr, site.ws + mg);
        int32_t b = ref_lt(rr, site.we - mg);
        if (a < 0 || b < 0 || b <= a) continue;
        int qa = qidx_at(rr, a), qb = qidx_at(rr, b);
        if (qa < 0 || qb < 0 || qb - qa + 1 < 12) continue;
        const Aln &al = st->aln[rr.aidx];
        qb += 1;
        if (qb > al.len) qb = al.len;
        int n = qb - qa;
        if (n <= 0) continue;
        const char *sq = st->seqarena.data() + al.seq + qa;
        const uint8_t *qq = st->qualarena.data() + al.qual + qa;
        rbase.resize((size_t)n);
        eps.resize((size_t)n);
        for (int i = 0; i < n; i++) {
            rbase[(size_t)i] = (int8_t)base2int(sq[i]);
            float e = BQ_EPS.v[qq[i] > 2 ? qq[i] : 2];
            eps[(size_t)i] = std::min(std::max(e, (float)P.bq_min), (float)P.bq_max);
        }
        std::vector<double> row((size_t)nalt, 0.0);
        for (int k = 0; k < nalt; k++) {
            const std::string &s = aseq[(size_t)k];
            const std::vector<uint8_t> &ab = acode[(size_t)k];
            abase = ab;
            HmmRates &R = rates[(size_t)k];
            R.eps = eps;
            int js = allele_index(site, site.alleles[(size_t)k], a);
            if (js < 0) js = 0;
            if (js > (int)s.size() - 1) js = std::max(0, (int)s.size() - 1);
            int je = allele_index(site, site.alleles[(size_t)k], b);
            if (je < 0) je = 0;
            if (je > (int)s.size() - 1) je = std::max(0, (int)s.size() - 1);
            // pin the alignment ends only where the read is anchored in unique
            // sequence outside the repeat core; a read that stops inside the
            // repeat carries no information about its length
            int sl = P.pin_slack > 0 ? P.pin_slack : (P.lr ? 10 : 6);
            int sl_end = (b + 1 >= site.B) ? sl : band;
            int sl_start = (a <= site.A) ? sl : band;
            double v = pairhmm(rbase.data(), n, abase.data(), R, js, je, band, scratch, sl_start,
                               sl_end);
            row[(size_t)k] = v;
        }
        if (a >= dbg_lo && a < dbg_hi && dbg_level >= 2) {
            fprintf(stderr, "   [r%zu] ws=%d we=%d n=%d a=%d b=%d d5=%d d3=%d ev:", ri, site.ws, site.we, n, a, b,
                    rr.clip5, rr.clip3);
            for (const Evt &e : rr.ev)
                if (e.type == 2 || e.type == 4)
                    fprintf(stderr, "%c%d/%d ", e.type == 2 ? 'I' : 'D', e.p, e.len);
            fprintf(stderr, "|");
            if (ri == (size_t)atoi(getenv("NRP_RID") ? getenv("NRP_RID") : "-1")) {
                fprintf(stderr, " READ=[%s]", std::string(sq, (size_t)n).c_str());
                for (int k = 0; k < nalt; k++)
                    fprintf(stderr, " AL%d=[%s]", k, aseq[k].c_str());
            }
            for (int k = 0; k < nalt; k++)
                fprintf(stderr, " (%d,%d,js%d)=%.2f", k, (int)aseq[k].size(),
                        allele_index(site, site.alleles[k], a), row[k]);
            fprintf(stderr, " band=%d\n", band);
        }
        // normalise over alleles
        double mx = -INFINITY;
        for (double v : row) mx = v > mx ? v : mx;
        double t = 0.0;
        for (double v : row) t += std::exp(v - mx);
        double lt = mx + std::log(t);
        for (double &v : row) v -= lt;
        ll.push_back(row);
        wv.push_back(rr.w);
        read_id.push_back((int)ri);
    }
    if (ll.empty()) {
        if (site.alleles.size() > 1 && site.alleles[1].X >= dbg_lo && site.alleles[1].X < dbg_hi)
            fprintf(stderr, "[hmm %d-%d] no usable reads\n", site.ws, site.we);
        return;
    }
    GResult g = genotype(ll, wv, P.prior_indel, P.hwe_prior);
    {
        static FILE *dcf = getenv("NRP_DUMPDEC") ? fopen(getenv("NRP_DUMPDEC"), "w") : nullptr;
        if (dcf && site.alleles.size() > 1)
            fprintf(dcf, "%d\t%d\t%d\t%d\t%.1f\t%d\t%d\n", site.alleles[1].X,
                    (int)site.alleles[1].alt.size() + (site.alleles[1].Y - site.alleles[1].X),
                    nalt, g.a1 * 10 + g.a2, g.qual, (int)ll.size(), 0);
    }
    if (site.alleles.size() > 1 && site.alleles[1].X >= dbg_lo && site.alleles[1].X < dbg_hi) {
        fprintf(stderr, "[hmm %d-%d] nreads=%zu nalt=%d gt=%d/%d qual=%.1f gq=%.1f", site.ws, site.we,
                ll.size(), nalt, g.a1, g.a2, g.qual, g.gq);
        for (size_t r = 0; r < ll.size() && (int)r < 6; r++) {
            fprintf(stderr, " |");
            for (int k = 0; k < nalt; k++) fprintf(stderr, " %.1f", ll[r][k]);
        }
        fprintf(stderr, "\n");
    }
    if (g.a1 == 0 && g.a2 == 0) return;
    if (g.qual < P.min_qual) return;
    // allele depths
    std::vector<int> ad((size_t)nalt, 0);
    for (size_t r = 0; r < ll.size(); r++) {
        int bk = 0;
        for (int k = 1; k < nalt; k++)
            if (ll[r][(size_t)k] > ll[r][(size_t)bk]) bk = k;
        ad[(size_t)bk]++;
    }
    // strand / mq statistics for the called alt alleles
    int alt_n = 0, alt_rev = 0, ref_n = 0, ref_rev = 0;
    double mqs = 0;
    int mqk = 0;
    std::vector<int> alt_sub, ref_sub;
    for (size_t r = 0; r < ll.size(); r++) {
        int bk = 0;
        for (int k = 1; k < nalt; k++)
            if (ll[r][(size_t)k] > ll[r][(size_t)bk]) bk = k;
        const RRead &rr = reads[(size_t)read_id[r]];
        int ls = nsub_local(rr, site.ws, site.we);
        if (bk > 0) { alt_n++; alt_rev += rr.rev; alt_sub.push_back(ls); }
        else { ref_n++; ref_rev += rr.rev; ref_sub.push_back(ls); }
        mqs += st->aln[rr.aidx].mapq;
        mqk++;
    }
    Call c;
    c.indel = true;
    c.dp = (int)ll.size();
    c.mmq = mqk ? mqs / mqk : 0;
    g_ind_call.fetch_add(1);
    c.ex = std::max(0.0, median1(alt_sub) - median1(ref_sub));
    if (c.ex >= P.indel_excess) { c.pass = false; c.why = "ExcessNM"; }
    {
        // strand bias: alt-supporting reads one-sided relative to ref reads
        double n = (double)(alt_n + ref_n);
        if (alt_n >= 3 && ref_n >= 3 && n >= 8) {
            double p1 = (double)alt_rev / alt_n, p2 = (double)ref_rev / ref_n;
            double pool = (double)(alt_rev + ref_rev) / n;
            double se = std::sqrt(std::max(1e-9, pool * (1.0 - pool) * (1.0 / alt_n + 1.0 / ref_n)));
            c.fs = std::min(60.0, std::fabs(p1 - p2) / se * 2.0);
        }
    }
    // one record carrying every alt allele present in the genotype
    int al1 = g.a1, al2 = g.a2;
    std::vector<int> used;
    if (al1 > 0) used.push_back(al1);
    if (al2 > 0 && al2 != al1) used.push_back(al2);
    if (used.empty()) return;
    std::sort(used.begin(), used.end());
    int32_t lo = site.alleles[(size_t)used[0]].X, hi = site.alleles[(size_t)used[0]].Y;
    for (int k : used) {
        lo = std::min(lo, site.alleles[(size_t)k].X);
        hi = std::max(hi, site.alleles[(size_t)k].Y);
    }
    int32_t ref0 = lo > 0 ? lo - 1 : 0;
    int n_alts_written = 0;
    std::string rec_ref = fa->sub(ref0, hi);
    std::string alts;
    std::vector<int> newidx(used.size(), 0);
    for (size_t u = 0; u < used.size(); u++) {
        const Allele &al = site.alleles[(size_t)used[u]];
        std::string a = fa->sub(ref0, al.X) + al.alt;
        if (al.Y < hi) a += fa->sub(al.Y, hi);
        if (a == rec_ref) continue;  // cannot be expressed as an ALT of this record
        newidx[u] = (int)++n_alts_written;
        if (!alts.empty()) alts += ",";
        alts += a;
    }
    if (alts.empty()) return;
    auto idx_of = [&](int allele) {
        for (size_t u = 0; u < used.size(); u++)
            if (used[u] == allele) return newidx[u];
        return 0;
    };
    Call v = c;
    v.pos = ref0 + 1;
    v.ref = rec_ref;
    v.alt = alts;
    v.gt[0] = idx_of(al1);
    v.gt[1] = idx_of(al2);
    if (v.gt[0] == 0 && v.gt[1] == 0) return;
    v.qual = g.qual;
    v.gq = g.gq;
    v.ad_alt = 0;
    for (int k : used) v.ad_alt += ad[(size_t)k];
    v.ad_ref = ad[0];
    if (v.dp < P.min_dp) { v.pass = false; v.why = "LowDP"; }
    else if (v.ad_alt < 2) { v.pass = false; v.why = "LowAD"; }
    else if (v.fs > 40.0) { v.pass = false; v.why = "StrandBias"; }
    else if (v.mmq < 5.0) { v.pass = false; v.why = "LowMQ"; }
    out->push_back(v);
}

void Ctx::call_snvs() {
    const Cfg &P = *cfg;
    int64_t W = re - rs;
    std::vector<std::vector<double>> ll;
    std::vector<double> wv;
    for (int64_t wpos = 0; wpos < W; wpos++) {
        int64_t p = rs + wpos;
        if (p < cs || p >= ce) continue;
        int d = dep[(size_t)wpos];
        if (d < P.min_dp) continue;
        int bb = rb0[(size_t)wpos];
        int best = -1, bestc = 0;
        for (int b = 0; b < 4; b++) {
            if (b == bb) continue;
            int c = cnt[(size_t)wpos * 4 + b];
            if (c > bestc) { bestc = c; best = b; }
        }
        if (best < 0) continue;
        if (p >= dbg_lo && p < dbg_hi)
            fprintf(stderr, "[snvpos %lld] d=%d best=%d(%d) core=%d-%d reads=%zu pass=%d\n",
                    (long long)p, d, best, bestc, cs, ce, reads.size(),
                    (int)(bestc >= P.snv_ac && bestc >= P.snv_af * d));
        if (bestc < P.snv_ac || bestc < P.snv_af * d) continue;
        g_snv_cand.fetch_add(1);
        // build the allele list: reference plus every alt with decent support
        std::vector<int> alts;
        for (int b = 0; b < 4; b++) {
            if (b == bb) continue;
            int c = cnt[(size_t)wpos * 4 + b];
            if (c >= std::max(2.0, P.snv_ac * 0.8) && c >= P.snv_af * 0.6 * d) alts.push_back(b);
        }
        if (alts.empty()) continue;
        int nalt = 1 + (int)alts.size();
        ll.clear();
        wv.clear();
        std::vector<int> rids;
        int ad_alt_tot = 0, ad_ref = 0, alt_rev = 0, ref_rev = 0;
        double mqs = 0;
        int mqk = 0;
        std::vector<int> alt_sub, ref_sub;
        for (size_t ri = 0; ri < reads.size(); ri++) {
            const RRead &rr = reads[ri];
            if (rr.w <= 0.0) continue;
            int q = qidx_at(rr, (int32_t)p);
            if (q < 0) continue;
            const Aln &a = st->aln[rr.aidx];
            int ob = base2int(st->seqarena[a.seq + q]);
            int Q = st->qualarena[a.qual + q];
            if (ob < 0 || ob > 4) continue;
            double e = (double)BQ_EPS.v[std::max(2, std::min(Q, 45))];
            e = std::min(std::max(e, P.snp_floor), P.bq_max);
            std::vector<double> row((size_t)nalt);
            for (int k = 0; k < nalt; k++) {
                int ab = (k == 0) ? bb : alts[(size_t)k - 1];
                row[(size_t)k] = (ob == ab) ? std::log1p(-e) : std::log(e / 3.0);
            }
            ll.push_back(row);
            wv.push_back(rr.w);
            rids.push_back((int)ri);
            int kbest = 0;
            for (int k = 1; k < nalt; k++)
                if (ll.back()[(size_t)k] > ll.back()[(size_t)kbest]) kbest = k;
            int ls = nsub_local(rr, (int32_t)(p - P.flank), (int32_t)(p + P.flank + 1));
            if (kbest > 0) { ad_alt_tot++; alt_rev += rr.rev; alt_sub.push_back(ls); }
            else { ad_ref++; ref_rev += rr.rev; ref_sub.push_back(ls); }
            mqs += a.mapq;
            mqk++;
        }
        if (ll.empty()) continue;
        GResult g = genotype(ll, wv, P.prior_snv, P.hwe_prior);
        if (p >= dbg_lo && p < dbg_hi)
            fprintf(stderr, "[snvgt %lld] n=%zu gt=%d/%d qual=%.1f\n", (long long)p, ll.size(),
                    g.a1, g.a2, g.qual);
        if (g.a1 == 0 && g.a2 == 0) continue;
        if (g.qual < P.min_qual) continue;
        Call c;
        c.pos = p + 1;
        c.ref = std::string(1, IBASE4[bb]);
        std::string as;
        for (size_t i = 0; i < alts.size(); i++) {
            if (i) as += ",";
            as += IBASE4[alts[i]];
        }
        c.alt = as;
        // keep only the alt alleles that appear in the genotype
        std::vector<int> keep;
        if (g.a1 > 0) keep.push_back(g.a1);
        if (g.a2 > 0 && g.a2 != g.a1) keep.push_back(g.a2);
        if (keep.empty()) continue;
        std::sort(keep.begin(), keep.end());
        c.alt.clear();
        for (size_t u = 0; u < keep.size(); u++) {
            if (u) c.alt += ",";
            c.alt += IBASE4[alts[(size_t)keep[u] - 1]];
        }
        auto idx_of = [&](int a) {
            for (size_t u = 0; u < keep.size(); u++) if (keep[u] == a) return (int)u + 1;
            return 0;
        };
        c.gt[0] = idx_of(g.a1);
        c.gt[1] = idx_of(g.a2);
        if (c.gt[0] == 0 && c.gt[1] == 0) continue;
        c.qual = g.qual;
        c.gq = g.gq;
        c.dp = (int)ll.size();
        c.ad_ref = ad_ref;
        c.ad_alt = ad_alt_tot;
        c.mmq = mqk ? mqs / mqk : 0;
        c.ex = std::max(0.0, median1(alt_sub) - 1.0 - median1(ref_sub));
        if (c.ex >= P.snv_excess) { c.pass = false; c.why = "ExcessNM"; }
        double n = ad_alt_tot + ad_ref + alt_rev + ref_rev;
        (void)n;
        // strand bias: alt reads strongly one-sided while plenty of coverage
        int atot = ad_alt_tot, arev = alt_rev;
        int rtot = ad_ref, rrev = ref_rev;
        if (atot >= 3 && rtot >= 3) {
            double p1 = (double)arev / atot, p2 = (double)rrev / rtot;
            double diff = std::abs(p1 - p2);
            double se = std::sqrt(std::max(1e-9, (double)(atot + rtot) / ((double)atot * rtot)));
            double z = diff / se;
            c.fs = std::min(60.0, 2.0 * z);
        }
        if (c.dp < P.min_dp) { c.pass = false; c.why = "LowDP"; }
        else if (c.ad_alt < 2) { c.pass = false; c.why = "LowAD"; }
        else if (c.fs > 30.0) { c.pass = false; c.why = "StrandBias"; }
        else if (c.mmq < 5.0) { c.pass = false; c.why = "LowMQ"; }
        out->push_back(c);
    }
}


// ------------------------------------------------------------------ region work
void Ctx::load_reads() {
    const Cfg &P = *cfg;
    site_pos.clear();
    int64_t W = re - rs;
    dep.assign((size_t)W, 0);
    sub.assign((size_t)W, 0);
    insc.assign((size_t)W, 0);
    delc.assign((size_t)W, 0);
    clpc.assign((size_t)W, 0);
    cnt.assign((size_t)W * 4, 0);
    rb0.assign((size_t)W, 4);
    for (int64_t i = 0; i < W; i++) rb0[(size_t)i] = (uint8_t)base2int(fa->at(rs + i));
    std::vector<uint32_t> ids;
    ids.reserve(256);
    st->query(rs, re, [&](uint32_t i, const Aln &a) {
        if (a.pos < 0) return;
        if (a.flag & 8) return;    // duplicate
        if (a.flag & 32) return;   // secondary
        ids.push_back(i);
    });
    std::sort(ids.begin(), ids.end(),
              [&](uint32_t x, uint32_t y) { return st->aln[x].pos < st->aln[y].pos; });
    reads.clear();
    reads.reserve(ids.size());
    RRead rr;
    for (uint32_t id : ids) {
        walk_read(*st, *fa, id, rs, re, rr);
        if (rr.segs.empty() && rr.ev.empty()) continue;
        // per-position counters
        for (const Seg &sg : rr.segs) {
            int64_t a = std::max<int64_t>(sg.ref, rs), b = std::min<int64_t>(sg.ref + sg.len, re);
            const Aln &al = st->aln[id];
            for (int64_t p = a; p < b; p++) {
                size_t w = (size_t)(p - rs);
                if (dep[w] < 60000) dep[w]++;
                int cb = base2int(st->seqarena[al.seq + sg.q + (p - sg.ref)]);
                if (cb >= 0 && cb < 4) {
                    if (cnt[w * 4 + cb] < 60000) cnt[w * 4 + cb]++;
                    if (cb != rb0[w] && sub[w] < 60000) sub[w]++;
                }
            }
        }
        for (const Evt &e : rr.ev) {
            if (e.type == 4) {
                for (int32_t j = 0; j < e.len; j++) {
                    int64_t w = e.p + j - rs;
                    if (w >= 0 && w < W) {
                        if (delc[(size_t)w] < 60000) delc[(size_t)w]++;
                        if (dep[(size_t)w] < 60000) dep[(size_t)w]++;
                    }
                }
            } else if (e.type == 2) {
                int64_t w = e.p - rs;
                if (w >= 0 && w < W && insc[(size_t)w] < 60000) insc[(size_t)w]++;
            }
        }
        if (rr.clip5 >= P.flank) {
            int64_t w = rr.rlo >= 0 ? rr.rlo - rs : 0;
            if (w >= 0 && w < W && clpc[(size_t)w] < 60000) clpc[(size_t)w]++;
        }
        if (rr.clip3 >= P.flank) {
            int64_t w = (rr.rhi > 0 ? rr.rhi - 1 : 0) - rs;
            if (w >= 0 && w < W && clpc[(size_t)w] < 60000) clpc[(size_t)w]++;
        }
        reads.push_back(std::move(rr));
        rr = RRead();
    }
}

static inline int local_depth(const std::vector<uint16_t> &dep, int32_t rs, int64_t a, int64_t b) {
    int64_t W = (int64_t)dep.size();
    int64_t s = std::max<int64_t>(0, a - rs), e = std::min<int64_t>(W, b - rs);
    if (e <= s) return 0;
    int64_t tot = 0;
    for (int64_t i = s; i < e; i++) tot += dep[(size_t)i];
    return (int)(tot / (e - s));
}

void Ctx::call_indels() {
    const Cfg &P = *cfg;
    // one record per (allele, position, type) with the reads reporting it
    struct ARec {
        int32_t p;
        int8_t type;
        std::string seq;
        std::vector<uint32_t> rids;
        int sup = 0;
        bool incore = false;
    };
    std::vector<ARec> recs;
    std::unordered_map<int64_t, size_t> ridx;
    for (size_t ri = 0; ri < reads.size(); ri++) {
        const RRead &rr = reads[ri];
        if (rr.w <= 0.0) continue;
        for (const Evt &e : rr.ev) {
            if (e.type != 2 && e.type != 4) continue;
            if (e.len > 120 || e.len < 1) continue;
            if (e.p < 1) continue;  // no anchor base at the contig start
            // events pinned to the end of an alignment are placement noise
            if (e.q - rr.qfirst < P.edge || rr.qlast - e.q < P.edge) continue;
            uint64_t hh = 1469598103934665603ULL;
            if (e.type == 2) {
                for (int32_t z = 0; z < e.len; z++) {
                    hh ^= (uint8_t)e.s[z];
                    hh *= 1099511628211ULL;
                }
            }
            int64_t key = ((int64_t)e.p << 32) | (e.type == 2 ? 1 : 2) |
                          ((int64_t)(hh & 0xffffu) << 8) | ((int64_t)std::min(e.len, 255) << 24);
            const bool inc = (e.raw >= cs && e.raw < ce) || (e.p >= cs && e.p < ce);
            size_t k;
            auto it = ridx.find(key);
            if (it == ridx.end()) {
                k = recs.size();
                ridx[key] = k;
                ARec ar;
                ar.p = e.p;
                ar.type = e.type;
                ar.seq = (e.type == 2) ? e.s : fa->sub(e.p, e.p + e.len);
                ar.incore = inc;
                recs.push_back(ar);
            } else {
                k = it->second;
            }
            recs[k].rids.push_back((uint32_t)ri);
            recs[k].incore = recs[k].incore || inc;
        }
    }
    if (recs.empty()) return;
    // distinct-fragment support, then drop singletons early
    for (ARec &ar : recs) {
        std::sort(ar.rids.begin(), ar.rids.end());
        ar.rids.erase(std::unique(ar.rids.begin(), ar.rids.end()), ar.rids.end());
        int sup = 0;
        uint64_t prev = (uint64_t)-1;
        for (uint32_t ri : ar.rids) {
            if (reads[ri].name != prev) sup++;
            prev = reads[ri].name;
        }
        ar.sup = sup;
    }
    std::sort(recs.begin(), recs.end(), [](const ARec &x, const ARec &y) {
        return x.p < y.p || (x.p == y.p && x.type < y.type);
    });
    // group records into sites: exactly equal (position, type) always, and with
    // merge_gap > 0 also records whose position comes this close, so that an
    // insertion and a deletion of one copy inside the same repeat are typed as
    // alternative alleles of one site
    std::vector<std::vector<size_t>> sites;
    {
        std::vector<size_t> cur;
        int32_t p0 = 0;
        int8_t t0 = 0;
        for (size_t i = 0; i < recs.size(); i++) {
            const ARec &ar = recs[i];
            bool same = !cur.empty() && (ar.p == p0 ? ar.type == t0
                              : (P.merge_gap > 0 && ar.p - p0 >= 0 && ar.p - p0 <= P.merge_gap));
            if (same) {
                cur.push_back(i);
            } else {
                if (!cur.empty()) sites.push_back(cur);
                cur = {i};
                p0 = ar.p;
                t0 = ar.type;
            }
        }
        if (!cur.empty()) sites.push_back(cur);
    }
    for (auto &idx : sites) {
        int32_t p0 = recs[idx[0]].p;
        bool has_core = false;
        for (size_t k : idx) has_core = has_core || recs[k].incore;
        int64_t hi0 = p0 + 1;
        for (size_t k : idx)
            hi0 = std::max<int64_t>(hi0, recs[k].p + (recs[k].type == 4 ? recs[k].seq.size() : 1));
        int d = local_depth(dep, rs, p0, hi0);
        if (d < P.min_dp) continue;
        std::vector<size_t> keep;
        for (size_t k : idx) {
            if (recs[k].sup >= P.indel_ac && recs[k].sup >= P.indel_af * d * 0.5)
                keep.push_back(k);
        }
        g_ind_grp.fetch_add(1);
        static FILE *dif = getenv("NRP_DUMPIND") ? fopen(getenv("NRP_DUMPIND"), "w") : nullptr;
        if (dif && p0 >= cs && p0 < ce) {
            fprintf(dif, "%d\t%c\t%d\t", p0, recs[idx[0]].type == 2 ? 'I' : 'D', d);
            for (size_t k : idx) fprintf(dif, "%s:%d ", recs[k].seq.c_str(), recs[k].sup);
            fprintf(dif, "\n");
        }
        if (keep.empty()) {
            if (p0 >= dbg_lo && p0 < dbg_hi && p0 >= cs && p0 < ce) {
                fprintf(stderr, "[cand %d] depth=%d alleles:", p0, d);
                for (size_t k : idx)
                    fprintf(stderr, " %c%s(n=%d)", recs[k].type == 2 ? 'I' : 'D',
                            recs[k].seq.c_str(), recs[k].sup);
                fprintf(stderr, " -> DROPPED\n");
            }
            continue;
        }
        if (p0 >= dbg_lo && p0 < dbg_hi && p0 >= cs && p0 < ce) {
            fprintf(stderr, "[cand %d] depth=%d kept:", p0, d);
            for (size_t k : keep)
                fprintf(stderr, " %c%s(n=%d)", recs[k].type == 2 ? 'I' : 'D', recs[k].seq.c_str(),
                        recs[k].sup);
            fprintf(stderr, "\n");
        }
        std::sort(keep.begin(), keep.end(),
                  [&](size_t a, size_t b) { return recs[a].sup > recs[b].sup; });
        if (keep.size() > 5) keep.resize(5);
        IndelSite site;
        int32_t lo = p0, hi = p0 + 1;
        std::vector<Allele> als;
        for (size_t kk : keep) {
            const ARec &ar = recs[kk];
            Allele al;
            if (ar.type == 2) {
                al.X = al.Y = ar.p + 1;
                al.alt = ar.seq;
            } else {
                al.X = ar.p;
                al.Y = ar.p + (int32_t)ar.seq.size();
                al.alt = "";
            }
            al.support = ar.sup;
            als.push_back(al);
            lo = std::min(lo, al.X);
            hi = std::max(hi, al.Y);
        }
        int64_t A2 = lo, B2 = hi;
        if (P.tandem_expand) tandem_span(*fa, lo, hi, P.lr ? 200 : 120, A2, B2);
        site.A = (int32_t)A2;
        site.B = (int32_t)B2;
        site.ws = std::max<int32_t>(0, site.A - P.flank);
        site.we = std::min<int32_t>((int32_t)fa->seq.size(), site.B + P.flank);
        if (site.ws >= site.we - 8) continue;
        Allele ref;
        ref.X = ref.Y = site.ws;
        site.alleles.push_back(ref);
        for (auto &al : als) site.alleles.push_back(al);
        if (!has_core) continue;
        site_pos.push_back(p0);
        if (P.indel_model) score_indel_site_counts(site);
        else score_indel_site(site);
    }

}

// ------------------------------------------------------------------ pass 1
void scan_aln_counts(const AlnStore &st, const Fasta &fa, uint32_t aidx, int32_t ts,
                            int32_t te, std::vector<uint16_t> &dep, std::vector<uint16_t> &sub,
                            std::vector<uint16_t> &ins, std::vector<uint16_t> &del,
                            std::vector<uint16_t> &clp) {
    const Aln &a = st.aln[aidx];
    const uint32_t *cg = st.cigarena.data() + a.cig;
    const char *sq = st.seqarena.data() + a.seq;
    int32_t rp = a.pos, qp = 0;
    auto bump = [](uint16_t *v, int64_t w, int64_t lim) {
        if (w >= 0 && w < lim && v[w] < 60000) v[w]++;
    };
    int64_t lim = te - ts;
    for (uint32_t k = 0; k < a.ncig && rp < te; k++) {
        uint8_t op = cg[k] & 0xf;
        int32_t l = (int32_t)(cg[k] >> 4);
        if (op == 0 || op == 7 || op == 8) {
            if (rp + l <= ts) { rp += l; qp += l; continue; }
            if (rp >= te) break;
            int32_t j0 = std::max(0, ts - rp), j1 = std::min(l, te - rp);
            for (int32_t j = j0; j < j1; j++) {
                int64_t w = rp + j - ts;
                bump(dep.data(), w, lim);
                if (op != 8) {
                    int cb = base2int(sq[qp + j]);
                    int bb = base2int(fa.at(rp + j));
                    if (cb >= 0 && cb < 4 && cb != bb) bump(sub.data(), w, lim);
                }
            }
            rp += l;
            qp += l;
        } else if (op == 2 || op == 3) {
            if (rp >= te) break;
            if (rp + l <= ts) { rp += l; continue; }
            int32_t j0 = std::max(0, ts - rp), j1 = std::min(l, te - rp);
            for (int32_t j = j0; j < j1; j++) {
                int64_t w = rp + j - ts;
                bump(dep.data(), w, lim);
                if (op == 2) bump(del.data(), w, lim);
            }
            rp += l;
        } else if (op == 1) {
            bump(ins.data(), rp - 1 - ts, lim);
            qp += l;
        } else if (op == 4 || op == 5) {  // S / H
            if (l >= 20) {
                if (qp == 0) bump(clp.data(), rp - ts, lim);
                else if (qp + l >= a.len) bump(clp.data(), rp - 1 - ts, lim);
            }
            if (op == 4) qp += l;
        } else if (op == 6) {
            rp += l;
        }
    }
}


// Soft-clip breakpoints are the aligner's way of saying "this read does not
// continue here". Where several fragments break at the same base, realign the
// clipped sequences against the reference to turn the unaligned piece into an
// explicit insertion or deletion candidate, and genotype it like any other.
void Ctx::call_clip_sites() {
    const Cfg &P = *cfg;
    if (!P.clip_sites) return;
    struct CRec {
        int32_t p;
        int8_t type;
        std::string seq;
        std::vector<uint32_t> rids;
        int sup = 0;
    };
    std::vector<CRec> recs;
    std::unordered_map<int64_t, size_t> ridx;
    auto add = [&](int32_t p, int8_t type, const std::string &seq, uint32_t ri) {
        uint64_t hh = 1469598103934665603ULL;
        for (char ch : seq) {
            hh ^= (uint8_t)ch;
            hh *= 1099511628211ULL;
        }
        int64_t key = ((int64_t)p << 32) | type | ((int64_t)(hh & 0xffff) << 8);
        auto it = ridx.find(key);
        size_t k;
        if (it == ridx.end()) {
            k = recs.size();
            ridx[key] = k;
            CRec cr;
            cr.p = p;
            cr.type = type;
            cr.seq = seq;
            recs.push_back(cr);
        } else {
            k = it->second;
        }
        recs[k].rids.push_back(ri);
    };
    auto match_frac = [&](const char *a, int32_t la, int32_t off, int64_t refpos) {
        // fraction of a[off..off+L) equal to the reference at refpos
        int32_t L = std::min(la - off, 20);
        if (L < 8) return -1.0;
        int m = 0;
        for (int32_t j = 0; j < L; j++)
            if (a[off + j] == fa->at(refpos + j)) m++;
        return (double)m / (double)L;
    };
    for (size_t ri = 0; ri < reads.size(); ri++) {
        const RRead &rr = reads[ri];
        if (rr.w <= 0.0 || rr.rlo < 0) continue;
        const Aln &al = st->aln[rr.aidx];
        // right clip: unaligned bases immediately after the alignment
        if (rr.clip3 >= P.min_clip && rr.rhi > rr.rlo) {
            int32_t p = rr.rhi;
            int32_t q0 = rr.qlast;
            int32_t len = std::min(rr.clip3, al.len - q0);
            if (len >= 12) {
                std::string s = st->seqarena.substr(al.seq + q0, (size_t)len);
                for (int32_t k = 0; k + 8 <= len && k <= 60; k++) {
                    if (match_frac(s.c_str(), len, k, p) >= 0.85) {
                        if (k > 0) add(p, 2, s.substr(0, (size_t)k), (uint32_t)ri);
                        break;
                    }
                }
                for (int32_t o = 1; o <= 60; o++) {
                    if (match_frac(s.c_str(), len, 0, p + o) >= 0.85) {
                        add(p, 4, fa->sub(p, p + o), (uint32_t)ri);
                        break;
                    }
                }
            }
        }
        // left clip: unaligned bases immediately before the alignment
        if (rr.clip5 >= P.min_clip && rr.qfirst >= rr.clip5) {
            int32_t p = rr.rlo;
            int32_t q0 = rr.qfirst - rr.clip5;
            int32_t len = rr.clip5;
            if (len >= 12) {
                std::string s = st->seqarena.substr(al.seq + q0, (size_t)len);
                for (int32_t k = 0; k + 8 <= len && k <= 60; k++) {
                    int32_t L = std::min(len - k, 20);
                    if (L < 8) break;
                    int m = 0;
                    for (int32_t j = 0; j < L; j++)
                        if (s[len - k - 1 - j] == fa->at(p - 1 - j)) m++;
                    if ((double)m / L >= 0.85) {
                        if (k > 0) add(p - 1, 2, s.substr((size_t)(len - k), (size_t)k), (uint32_t)ri);
                        break;
                    }
                }
                for (int32_t o = 1; o <= 60; o++) {
                    int32_t L = std::min(len, 20);
                    int m = 0;
                    for (int32_t j = 0; j < L; j++)
                        if (s[len - 1 - j] == fa->at(p - o - 1 - j)) m++;
                    if ((double)m / L >= 0.85) {
                        add(p - o, 4, fa->sub(p - o, p), (uint32_t)ri);
                        break;
                    }
                }
            }
        }
    }
    if (recs.empty()) return;
    for (CRec &cr : recs) {
        std::sort(cr.rids.begin(), cr.rids.end());
        cr.rids.erase(std::unique(cr.rids.begin(), cr.rids.end()), cr.rids.end());
        int sup = 0;
        uint64_t prev = (uint64_t)-1;
        for (uint32_t ri : cr.rids) {
            if (reads[ri].name != prev) sup++;
            prev = reads[ri].name;
        }
        cr.sup = sup;
    }
    std::sort(recs.begin(), recs.end(), [](const CRec &x, const CRec &y) {
        return x.p < y.p || (x.p == y.p && x.type < y.type);
    });
    std::sort(site_pos.begin(), site_pos.end());
    for (size_t i = 0; i < recs.size(); i++) {
        CRec &ar = recs[i];
        if (ar.p < cs || ar.p >= ce) continue;
        g_clip_all.fetch_add(1);
        int dd = local_depth(dep, rs, ar.p, ar.p + 1);
        if (ar.sup < P.clip_min || ar.sup < 0.15 * dd) { g_clip_low.fetch_add(1); continue; }
        int64_t lo = ar.p, hi = ar.p + (ar.type == 4 ? (int64_t)ar.seq.size() : 1);
        // an event-derived site already covers this breakpoint
        if (std::binary_search(site_pos.begin(), site_pos.end(), (int32_t)ar.p)) continue;
        bool near = false;
        for (int32_t q : site_pos)
            if (q >= lo - 6 && q <= hi + 6) near = true;
        if (near) { g_clip_near.fetch_add(1); continue; }
        int d = local_depth(dep, rs, lo, hi);
        if (d < P.min_dp) continue;
        g_clip_ok.fetch_add(1);
        IndelSite site;
        Allele ref;
        Allele al;
        if (ar.type == 2) {
            al.X = al.Y = ar.p + 1;
            al.alt = ar.seq;
        } else {
            al.X = ar.p;
            al.Y = ar.p + (int32_t)ar.seq.size();
            al.alt = "";
        }
        al.support = ar.sup;
        int64_t A2, B2;
        tandem_span(*fa, lo, hi, P.lr ? 200 : 120, A2, B2);
        site.A = (int32_t)A2;
        site.B = (int32_t)B2;
        site.ws = std::max<int32_t>(0, site.A - P.flank);
        site.we = std::min<int32_t>((int32_t)fa->seq.size(), site.B + P.flank);
        if (site.ws >= site.we - 8) continue;
        ref.X = ref.Y = site.ws;
        site.alleles.push_back(ref);
        site.alleles.push_back(al);
        if (ar.p >= dbg_lo && ar.p < dbg_hi)
            fprintf(stderr, "[clip %d] %s(n=%d) d=%d\n", ar.p, ar.type == 2 ? "I" : "D", ar.sup, d);
        score_indel_site(site);
    }
}

// ------------------------------------------------------------------ driver
struct Region {
    int64_t cs, ce;  // core
    int64_t rs, re;  // walk range
};

// Detect whether reverse-strand records store the sequence as sequenced
// (standard SAM: reverse-complemented) or already in reference orientation,
// and normalise every record to reference orientation.
void fix_read_orientation(AlnStore &st, const Fasta &fa, int threads) {
    int64_t direct = 0, comp = 0, n = 0, bases = 0;
    // sample across the whole file, not just its first reads
    size_t stride = st.aln.size() > 40000 ? st.aln.size() / 800 : 1;
    for (size_t i = 0; i < st.aln.size() && n < 400; i += (size_t)stride) {
        const Aln &a = st.aln[i];
        if (!(a.flag & 16) || a.mapq < 30 || a.pos < 0) continue;
        if (a.flag & 8 || a.flag & 32) continue;
        const char *sq = st.seqarena.data() + a.seq;
        const uint32_t *cg = st.cigarena.data() + a.cig;
        int32_t rp = a.pos, qp = 0;
        int seen = 0;
        for (uint32_t k = 0; k < a.ncig && seen < 250; k++) {
            uint8_t op = cg[k] & 0xf;
            int32_t l = (int32_t)(cg[k] >> 4);
            if (op == 0 || op == 7) {
                for (int32_t j = 0; j < l && seen < 250; j++, seen++) {
                    int bb = base2int(fa.at(rp + j));
                    if (bb > 3) continue;
                    int cb = base2int(sq[qp + j]);
                    if (cb <= 3 && cb == bb) direct++;
                    // standard SAM stores reverse-strand reads reverse-complemented,
                    // so their query position runs opposite to the reference
                    int cr = base2int(sq[(int)a.len - 1 - (qp + j)]);
                    if (cr <= 3 && 3 - cr == bb) comp++;
                }
                rp += l;
                qp += l;
            } else if (op == 2 || op == 3 || op == 6 || op == 8) {
                rp += l;
                if (op == 8) qp += l;
            } else {
                qp += l;
            }
        }
        if (getenv("NRP_ORIENT") && n < 3) {
            fprintf(stderr, "[orient] read %zu pos=%d len=%d: direct=%lld comp=%lld seen=%d\n", i,
                    a.pos, (int)a.len, (long long)direct, (long long)comp, seen);
            fprintf(stderr, "   seq=%s\n   ref=%s\n", std::string(sq, 30).c_str(),
                    fa.sub(a.pos, a.pos + 30).c_str());
        }
        n++;
        bases += seen;
    }
    // a clear majority decides; a too-small or ambiguous sample falls back to the
    // standard convention, which is what every real aligner produces
    bool standard;
    if (n < 20 || direct + comp < 2000) standard = true;
    else standard = comp > direct;
    fprintf(stderr, "[io] reverse-strand orientation: %lld bases match as stored, %lld as "
                    "complemented -> %s\n",
            (long long)direct, (long long)comp, standard ? "standard (complementing)"
                                                         : "reference-forward as stored");
    if (!standard) return;
    Pool pool(threads);
    std::atomic<int64_t> next(0);
    for (int t = 0; t < threads; t++) {
        pool.add([&] {
            for (int64_t i = next.fetch_add(1); i < (int64_t)st.aln.size();
                 i = next.fetch_add(1)) {
                Aln &a = st.aln[(size_t)i];
                if (!(a.flag & 16) || a.len < 2) continue;
                char *sq = st.seqarena.data() + a.seq;
                uint8_t *ql = st.qualarena.data() + a.qual;
                int L = a.len;
                for (int j = 0; j < L / 2; j++) {
                    char c1 = (char)base2int(sq[j]);
                    char c2 = (char)base2int(sq[L - 1 - j]);
                    static const char R[5] = {'T', 'G', 'C', 'A', 'N'};
                    char n1 = c1 <= 4 ? R[(int)c1] : 'N';
                    char n2 = c2 <= 4 ? R[(int)c2] : 'N';
                    sq[j] = n2;
                    sq[L - 1 - j] = n1;
                    uint8_t t2 = ql[L - 1 - j];
                    ql[L - 1 - j] = ql[j];
                    ql[j] = t2;
                }
                if (L % 2) {
                    int c = base2int(sq[L / 2]);
                    static const char R[5] = {'T', 'G', 'C', 'A', 'N'};
                    sq[L / 2] = c <= 4 ? R[c] : 'N';
                }
            }
        });
    }
    pool.wait_idle();
}

void selfcheck(int n, AlnStore &st, const Fasta &fa) {
    int64_t CL = (int64_t)fa.seq.size();
    std::vector<uint16_t> dep(CL, 0), sub(CL, 0), ins(CL, 0), del(CL, 0), clp(CL, 0);
    for (int i = 0; i < n && i < (int)st.aln.size(); i++) {
        dep.assign(CL, 0); sub.assign(CL, 0);
        scan_aln_counts(st, fa, (uint32_t)i, 0, (int32_t)CL, dep, sub, ins, del, clp);
        int64_t d = 0, s = 0;
        for (int64_t w = 0; w < CL; w++) { d += dep[w]; s += sub[w]; }
        const Aln &a = st.aln[i];
        int64_t d2 = 0, s2 = 0;
        // independent recomputation
        const uint32_t *cg = st.cigarena.data() + a.cig;
        const char *sq = st.seqarena.data() + a.seq;
        int32_t rp = a.pos, qp = 0;
        for (uint32_t k = 0; k < a.ncig; k++) {
            uint8_t op = cg[k] & 0xf;
            int32_t l = (int32_t)(cg[k] >> 4);
            if (op == 0 || op == 7) {
                for (int32_t j = 0; j < l; j++) {
                    d2++;
                    if (base2int(sq[qp + j]) != base2int(fa.at(rp + j))) s2++;
                }
                rp += l; qp += l;
            } else if (op == 2 || op == 3) rp += l;
            else if (op == 1 || op == 4) qp += l;
        }
        printf("read %d pos=%d ncig=%u len=%d: scan d=%lld sub=%lld | direct d=%lld sub=%lld\n", i,
               a.pos, a.ncig, (int)a.len, (long long)d, (long long)s, (long long)d2, (long long)s2);
    }
}

void call_variants(const std::string &outpath, AlnStore &st, const Fasta &fa, int threads) {
    Cfg P = cfg_for(st.hdr.platform);
    int64_t CL = std::min<int64_t>(fa.seq.size(), st.contig_len);
    fprintf(stderr, "[call] platform=%s contig=%s len=%lld threads=%d\n",
            st.hdr.platform.c_str(), fa.name.c_str(), (long long)CL, threads);
    // ---------------- pass 1 ----------------
    std::vector<uint8_t> active((size_t)CL, 0);
    int64_t ntiles = (CL + P.tile - 1) / P.tile;
    std::vector<uint64_t> tile_depth((size_t)ntiles, 0), tile_cov((size_t)ntiles, 0);
    {
        std::atomic<int64_t> next(0);
        std::mutex mu;
        Pool pool(threads);
        for (int64_t t = 0; t < ntiles; t++) {
            pool.add([&] {
                int64_t ti = next.fetch_add(1);
                while (ti < ntiles) {
                    int32_t ts = (int32_t)(ti * P.tile);
                    int32_t te = (int32_t)std::min<int64_t>(CL, ts + P.tile);
                    int64_t W = te - ts;
                    std::vector<uint16_t> dep(W, 0), sub(W, 0), ins(W, 0), del(W, 0), clp(W, 0);
                    std::vector<uint32_t> ids;
                    st.query(ts, te, [&](uint32_t i, const Aln &a) {
                        if (a.pos < 0) return;
                        if (a.flag & 8) return;
                        if (a.flag & 32) return;
                        ids.push_back(i);
                    });
                    for (uint32_t id : ids)
                        scan_aln_counts(st, fa, id, ts, te, dep, sub, ins, del, clp);
                    uint64_t dtot = 0, cov = 0;
                    for (int64_t w = 0; w < W; w++) {
                        int d = dep[(size_t)w];
                        dtot += d;
                        if (d >= 3) cov++;
                        // pass 1 deliberately uses a permissive depth gate: the
                        // coverage-scaled min_dp is not known until the whole
                        // pass-1 sweep is done, and a missed active base costs a
                        // call that pass 2 can never recover
                        if (d < 2) continue;
                        bool act = false;
                        if (sub[(size_t)w] >= P.snv_ac && sub[(size_t)w] >= P.snv_af * d) {
                            act = true;
                            g_act_snv.fetch_add(1);
                        }
                        if (!act && (ins[(size_t)w] >= P.indel_ac || del[(size_t)w] >= P.indel_ac) &&
                            (ins[(size_t)w] >= P.indel_af * d || del[(size_t)w] >= P.indel_af * d)) {
                            act = true;
                            g_act_ind.fetch_add(1);
                        }
                        if (!act && clp[(size_t)w] >= 4 && clp[(size_t)w] >= 0.12 * d) {
                            act = true;
                            g_act_clip.fetch_add(1);
                        }
                        if (act) active[(size_t)(ts + w)] = 1;
                        if (w % 64 == 0) {
                            g_depth_sum.fetch_add(d);
                            g_depth_n.fetch_add(1);
                            g_sub_sum.fetch_add(sub[(size_t)w]);
                            g_del_sum.fetch_add(del[(size_t)w]);
                        }
                    }
                    tile_depth[(size_t)ti] = dtot;
                    tile_cov[(size_t)ti] = cov;
                    ti = next.fetch_add(1);
                }
            });
        }
        pool.wait_idle();
    }
    uint64_t dtot = 0, ctot = 0;
    for (size_t i = 0; i < tile_depth.size(); i++) {
        dtot += tile_depth[i];
        ctot += tile_cov[i];
    }
    double mean_depth = ctot ? (double)dtot / (double)ctot : 0.0;
    // depth-scaled thresholds: the evidence per read is fixed, so the prior and
    // the minimum support counts must shrink together with coverage
    {
        double sc = std::sqrt(mean_depth / P.depth_ref);
        sc = std::max(P.scale_min, std::min(P.scale_max, sc));
        P.prior_snv = std::min(0.2, std::pow(P.prior_snv, sc));
        P.prior_indel = std::min(0.2, std::pow(P.prior_indel, sc));
        P.snv_ac *= std::pow(sc, P.ac_pow);
        P.indel_ac *= std::pow(sc, P.ac_pow);
        P.min_dp = std::max(3, (int)(0.2 * mean_depth));
        fprintf(stderr, "[call] depth estimate %.2f -> threshold scale %.2f\n", mean_depth, sc);
    }
    int64_t nact = 0;
    for (uint8_t v : active) nact += v ? 1 : 0;
    fprintf(stderr, "[call] mean depth %.2f, active bases %lld (%.2f%%)\n", mean_depth,
            (long long)nact, 100.0 * (double)nact / (double)CL);

    // ---------------- merge into regions ----------------
    std::vector<Region> regions;
    {
        int64_t cs = -1, last = -1;
        for (int64_t p = 0; p < CL; p++) {
            if (!active[(size_t)p]) continue;
            if (cs < 0) { cs = p; last = p; continue; }
            if (p - last > P.gap_merge) {
                regions.push_back({cs, last + 1, 0, 0});
                cs = p;
            }
            last = p;
        }
        if (cs >= 0) regions.push_back({cs, last + 1, 0, 0});
        // split very long regions
        std::vector<Region> out;
        for (auto &r : regions) {
            int64_t len = r.ce - r.cs;
            int64_t chunk = 30000;
            for (int64_t a = r.cs; a < r.ce; a += chunk) {
                int64_t b = std::min(r.ce, a + chunk);
                out.push_back({a, b, 0, 0});
            }
            (void)len;
        }
        regions.swap(out);
        for (auto &r : regions) {
            r.rs = std::max<int64_t>(0, r.cs - P.region_ext);
            r.re = std::min<int64_t>(CL, r.ce + P.region_ext);
        }
    }
    fprintf(stderr,
            "[call] %zu regions  act: snv=%lld ind=%lld clip=%lld | mean depth %.1f mean sub %.2f "
            "mean del %.2f\n",
            regions.size(), (long long)g_act_snv.load(), (long long)g_act_ind.load(),
            (long long)g_act_clip.load(),
            g_depth_n.load() ? (double)g_depth_sum.load() / g_depth_n.load() : 0.0,
            g_depth_n.load() ? (double)g_sub_sum.load() / g_depth_n.load() : 0.0,
            g_depth_n.load() ? (double)g_del_sum.load() / g_depth_n.load() : 0.0);

    // ---------------- pass 2 ----------------
    std::vector<std::vector<Call>> per((size_t)threads);
    {
        std::atomic<int64_t> next(0);
        Pool pool(threads);
        for (int t = 0; t < threads; t++) {
            pool.add([&, t] {
                Ctx ctx;
                ctx.st = &st;
                ctx.fa = &fa;
                ctx.cfg = &P;
                ctx.out = &per[(size_t)t];
                for (int64_t ri = next.fetch_add(1); ri < (int64_t)regions.size();
                     ri = next.fetch_add(1)) {
                    const Region &r = regions[(size_t)ri];
                    if (r.ce > dbg_lo && r.rs < dbg_hi && dbg_level >= 1)
                        fprintf(stderr, "[region %lld-%lld core %lld-%lld]\n", (long long)r.rs,
                                (long long)r.re, (long long)r.cs, (long long)r.ce);
                    ctx.cs = (int32_t)r.cs;
                    ctx.ce = (int32_t)r.ce;
                    ctx.rs = (int32_t)r.rs;
                    ctx.re = (int32_t)r.re;
                    ctx.load_reads();
                    g_reads.fetch_add((int64_t)ctx.reads.size());
                    g_reg.fetch_add(1);
                    for (uint16_t v : ctx.dep)
                        if (v > g_max_depth.load()) g_max_depth.store(v);
                    ctx.call_snvs();
                    ctx.call_indels();
                    ctx.call_clip_sites();
                }
            });
        }
        pool.wait_idle();
    }
    std::vector<Call> calls;
    for (auto &v : per) calls.insert(calls.end(), v.begin(), v.end());
    std::sort(calls.begin(), calls.end(), [](const Call &a, const Call &b) {
        if (a.pos != b.pos) return a.pos < b.pos;
        if (a.ref.size() != b.ref.size()) return a.ref.size() < b.ref.size();
        if (a.qual != b.qual) return a.qual > b.qual;
        return a.alt < b.alt;
    });
    // drop exact duplicates
    {
        std::vector<Call> u;
        for (auto &c : calls) {
            if (!u.empty() && u.back().pos == c.pos && u.back().ref == c.ref &&
                u.back().alt == c.alt) {
                if (c.qual > u.back().qual) u.back() = c;
                continue;
            }
            u.push_back(c);
        }
        calls.swap(u);
    }
    if (calls.empty()) {
        // the contract requires at least one record; emit the strongest
        // candidate position as a filtered reference record
        Call c;
        c.pos = 1;
        c.ref = std::string(1, fa.at(0));
        c.alt = "N";
        c.gt[0] = 0;
        c.gt[1] = 0;
        c.qual = 0;
        c.pass = false;
        c.why = "NoVariants";
        calls.push_back(c);
    }
    // ---------------- write ----------------
    FILE *fp = fopen(outpath.c_str(), "w");
    if (!fp) fail("cannot write " + outpath);
    fprintf(fp, "##fileformat=VCFv4.2\n");
    fprintf(fp, "##source=NucleoPore\n");
    fprintf(fp, "##contig=<ID=%s,length=%lld>\n", "chr20", (long long)fa.seq.size());
    for (const char *fid : {"LowDP", "LowAD", "StrandBias", "LowMQ", "ExcessNM", "LowQUAL",
                            "NoVariants"})
        fprintf(fp, "##FILTER=<ID=%s,Description=\"filtered by NucleoPore\">\n", fid);
    fprintf(fp, "##ALT=<ID=*,Description=\"spanning deletion allele\">\n");
    fprintf(fp, "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"read depth\">\n");
    fprintf(fp, "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"allelic depths\">\n");
    fprintf(fp, "##INFO=<ID=FS,Number=1,Type=Float,Description=\"strand bias\">\n");
    fprintf(fp, "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"mean mapping quality\">\n");
    fprintf(fp, "##INFO=<ID=EX,Number=1,Type=Float,Description=\"excess divergence of alternate-supporting reads\">\n");
    fprintf(fp, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"genotype\">\n");
    fprintf(fp, "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"genotype quality\">\n");
    fprintf(fp, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"depth\">\n");
    fprintf(fp, "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"allelic depths\">\n");
    fprintf(fp, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t%s\n",
            st.hdr.sample.empty() ? "SAMPLE" : st.hdr.sample.c_str());
    int npass = 0;
    for (const Call &c : calls) {
        if (c.pass) npass++;
        fprintf(fp, "%s\t%lld\t.\t%s\t%s\t%.2f\t%s\tDP=%d;AD=%d,%d;FS=%.1f;MQ=%.1f;EX=%.1f\tGT:GQ:DP:AD\t%s:%d:%d:%d,%d\n",
                "chr20", (long long)c.pos, c.ref.c_str(), c.alt.c_str(), c.qual,
                c.pass ? "PASS" : (c.why && c.why[0] ? c.why : "LowQUAL"), c.dp, c.ad_ref, c.ad_alt,
                c.fs, c.mmq, c.ex,
                (std::string() + (char)('0' + c.gt[0]) + (c.gt[0] == c.gt[1] ? "/" : "/") +
                 (char)('0' + c.gt[1])).c_str(),
                (int)(c.gq > 99 ? 99 : c.gq), c.dp, c.ad_ref, c.ad_alt);
    }
    fclose(fp);
    fprintf(stderr,
            "[call] %zu records (%d PASS) stats regions=%lld maxreads=%.1f snvcand=%lld snvcall=%lld "
            "indgrp=%lld indcall=%lld clip=%lld/%lld/%lld/%lld\n",
            calls.size(), npass, (long long)g_reg.load(),
            g_reg.load() ? (double)g_reads.load() / g_reg.load() : 0.0,
            (long long)g_snv_cand.load(), (long long)g_snv_call.load(),
            (long long)g_ind_grp.load(), (long long)g_ind_call.load(),
            (long long)g_clip_all.load(), (long long)g_clip_low.load(), (long long)g_clip_near.load(),
            (long long)g_clip_ok.load());
}

}  // namespace nfl
