// Banded forward PairHMM (3 states: M, I, D) with context-dependent indel rates.
//
// States (allele index j, read index i):
//   M[i][j] read base i aligned to allele base j
//   I[i][j] read base i inserted after allele base j
//   D[i][j] allele base j deleted (not present in the read)
// Recurrences:
//   M[i][j] = eM(i,j) * (M[i-1][j-1]*(1-pI[j]-pD[j]) + I[i-1][j-1]*(1-pIx)
//                        + D[i-1][j-1]*(1-pDx[j-1]))
//   I[i][j] = 0.25    * (M[i-1][j]*pI[j] + I[i-1][j]*pIx)
//   D[i][j] =          M[i][j-1]*pD[j]   + D[i][j-1]*pDx[j-1]
// Semi-global: uniform start prior inside the band, free end gaps on the allele.
#pragma once
#include <cmath>
#include <cstdint>
#include <vector>

namespace nfl {

struct HmmRates {
    std::vector<float> pI, pD, pDx;  // per allele position
    float pIx = 0.10f;               // insertion extension
    std::vector<float> eps;          // per read base error probability
    int m = 0;
};

struct HmmScratch {
    std::vector<float> buf;  // 6 rows of m+4
    void reserve(int m) {
        if ((int)buf.size() < 6 * (m + 4)) buf.assign(6 * (m + 4), 0.0f);
    }
};

// js / je: allele index of the first and last read base implied by the input
// alignment. Both ends are pinned to within `slack`: with free end gaps a read
// that is one repeat unit shorter still fits the reference allele exactly, so
// the copy-number difference would be invisible.
inline double pairhmm(const int8_t *ra, int n, const uint8_t *aa, const HmmRates &R, int js, int je,
                      int band, HmmScratch &S, int slack = 8, int slack_end = -1) {
    if (slack_end < 0) slack_end = slack;
    const int m = R.m;
    if (n <= 0) return 0.0;
    if (m <= 0) return -INFINITY;
    if (js < 0) js = 0;
    if (js > m - 1) js = std::max(0, m - 1);
    if (je < 0) je = 0;
    if (je > m - 1) je = m - 1;
    if (je < js) je = js;
    if (band > m - 1) band = m - 1;
    if (band < 2) band = 2;
    if (slack < 1) slack = 1;
    S.reserve(m);
    int row = m + 4;
    float *M = S.buf.data(), *I = M + row, *D = I + row;
    float *Mp = D + row, *Ip = Mp + row, *Dp = Ip + row;
    for (int k = 0; k < 6 * row; k++) S.buf[k] = 0.0f;

    double logscale = 0.0;
    int slo = js - slack, shi = js + slack;
    if (slo < 0) slo = 0;
    if (shi > m - 1) shi = m - 1;
    if (shi < slo) return -INFINITY;
    const float st = 1.0f / (float)(shi - slo + 1);
    int lo = 0, hi = -1;

    for (int i = 0; i < n; i++) {
        int center = n > 1 ? js + (int)std::lround((double)(je - js) * (double)i / (double)(n - 1))
                           : js;
        lo = center - band;
        hi = center + band;
        if (lo < 0) lo = 0;
        if (hi > m - 1) hi = m - 1;
        int c0 = lo - 2 < 0 ? 0 : lo - 2, c1 = hi + 2 < m ? hi + 2 : m - 1;
        for (int j = c0; j <= c1; j++) { M[j] = 0.0f; I[j] = 0.0f; D[j] = 0.0f; }
        float eps = R.eps[i];
        int rb = ra[i];
        float rowmax = 0.0f;
        for (int j = lo; j <= hi; j++) {
            float pIj = R.pI[j], pDj = R.pD[j];
            float em = (rb == (int)aa[j]) ? (1.0f - eps) : (eps * 0.3333333f);
            float mv, iv;
            if (i == 0) {
                mv = (j >= slo && j <= shi) ? st * em : 0.0f;
                iv = 0.0f;
            } else {
                if (j > 0) {
                    mv = (Mp[j - 1] * (1.0f - pIj - pDj) + Ip[j - 1] * (1.0f - R.pIx) +
                          Dp[j - 1] * (1.0f - R.pDx[j - 1])) * em;
                } else {
                    mv = 0.0f;
                }
                iv = (Mp[j] * pIj + Ip[j] * R.pIx) * 0.25f;
            }
            float pm = (j > 0) ? M[j - 1] : 0.0f;
            float pdv = (j > 0) ? D[j - 1] : 0.0f;
            float dv = pm * pDj + pdv * (j > 0 ? R.pDx[j - 1] : 0.0f);
            M[j] = mv;
            I[j] = iv;
            D[j] = dv;
            float t = mv > iv ? (mv > dv ? mv : dv) : (iv > dv ? iv : dv);
            if (t > rowmax) rowmax = t;
        }
        if (!(rowmax > 0.0f)) return -INFINITY;
        float inv = 1.0f / rowmax;
        for (int j = lo; j <= hi; j++) { M[j] *= inv; I[j] *= inv; D[j] *= inv; }
        logscale += std::log((double)rowmax);
        float *t1 = M, *t2 = I, *t3 = D;
        M = Mp; I = Ip; D = Dp;
        Mp = t1; Ip = t2; Dp = t3;
    }
    float tot = 0.0f;
    int elo = je - slack_end, ehi = je + slack_end;
    if (elo < lo) elo = lo;
    if (ehi > hi) ehi = hi;
    if (elo > ehi) { elo = lo; ehi = hi; }
    for (int j = elo; j <= ehi; j++) tot += Mp[j] + Ip[j] + Dp[j];
    if (!(tot > 0.0f)) return -INFINITY;
    return logscale + std::log((double)tot);
}

}  // namespace nfl
