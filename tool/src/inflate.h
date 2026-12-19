// Minimal DEFLATE (RFC1951) raw-stream decompressor.
// Written from the specification; no external zlib dependency.
#pragma once
#include <cstdint>
#include <cstddef>
#include <cstring>
#include <vector>
#include <stdexcept>

namespace nfl {

struct InflateError : std::runtime_error {
    explicit InflateError(const std::string &m) : std::runtime_error(m) {}
};

class Inflator {
public:
    Inflator() { build_fixed(); }

    // Inflate src into dst, which must already be resized to the expected
    // output length. Returns number of bytes written.
    size_t run(const uint8_t *src, size_t srclen, uint8_t *dst, size_t dstcap) {
        sp_ = src;
        send_ = src + srclen;
        out_ = dst;
        oend_ = dst + dstcap;
        obase_ = dst;
        hold_ = 0;
        nbit_ = 0;
        size_t total = 0;
        for (;;) {
            int last = bits(1);
            int type = bits(2);
            uint8_t *bstart = out_;
            if (type == 0) {
                stored();
            } else if (type == 1) {
                decode_block(&fix_len_, &fix_dist_, 288, 32);
            } else if (type == 2) {
                HLen dyn_l, dyn_d;
                dynamic_tables(dyn_l, dyn_d);
                decode_block(&dyn_l, &dyn_d, dyn_l.nsym, dyn_d.nsym);
            } else {
                throw InflateError("bad block type");
            }
            total += (size_t)(out_ - bstart);
            if (last) break;
        }
        return total;
    }

private:
    struct HLen {
        // canonical code: counts[len] + sorted symbol order
        uint16_t counts[16] = {0};
        std::vector<uint16_t> sym;
        int nsym = 0;
        // fast lookup table over prefixes of width W
        static const int W = 9;
        std::vector<uint16_t> fast_sym;
        std::vector<uint16_t> fast_len;
        bool use_fast = true;
    };

    const uint8_t *sp_ = nullptr;
    const uint8_t *send_ = nullptr;
    uint8_t *out_ = nullptr;
    uint8_t *oend_ = nullptr;
    uint8_t *obase_ = nullptr;
    uint32_t hold_ = 0;
    int nbit_ = 0;

    HLen fix_len_, fix_dist_;

    inline uint32_t bits(int n) {
        while (nbit_ < n) {
            if (sp_ >= send_) throw InflateError("unexpected end of input");
            hold_ |= (uint32_t)(*sp_++) << nbit_;
            nbit_ += 8;
        }
        uint32_t v = hold_ & ((1u << n) - 1);
        hold_ >>= n;
        nbit_ -= n;
        return v;
    }

    void build_fixed() {
        uint8_t len[288];
        for (int i = 0; i < 144; i++) len[i] = 8;
        for (int i = 144; i < 256; i++) len[i] = 9;
        for (int i = 256; i < 280; i++) len[i] = 7;
        for (int i = 280; i < 288; i++) len[i] = 8;
        make(fix_len_, len, 288);
        uint8_t dlen[32];
        for (int i = 0; i < 32; i++) dlen[i] = 5;
        make(fix_dist_, dlen, 32);
    }

    static void make(HLen &h, const uint8_t *lengths, int nsym) {
        h.nsym = nsym;
        memset(h.counts, 0, sizeof(h.counts));
        for (int i = 0; i < nsym; i++) h.counts[lengths[i]]++;
        h.counts[0] = 0;
        int left = 1;
        for (int l = 1; l <= 15; l++) {
            left <<= 1;
            left -= h.counts[l];
            if (left < 0) throw InflateError("over-subscribed dynamic code");
        }
        int offs[17];
        offs[1] = 0;
        for (int l = 1; l < 15; l++) offs[l + 1] = offs[l] + h.counts[l];
        h.sym.assign(nsym, 0);
        for (int s = 0; s < nsym; s++)
            if (lengths[s]) h.sym[offs[lengths[s]]++] = s;
        // build fast table
        int worst = 0;
        for (int l = 1; l <= 15; l++) if (h.counts[l]) worst = l;
        if (worst > HLen::W) { h.use_fast = false; h.fast_sym.clear(); h.fast_len.clear(); return; }
        h.use_fast = true;
        size_t tbl = 1u << HLen::W;
        h.fast_sym.assign(tbl, 0);
        h.fast_len.assign(tbl, 0);
        // symbol lengths from the sorted symbol list
        int idx = 0;
        std::vector<uint8_t> len_of(nsym, 0);
        for (int l = 1; l <= 15; l++) {
            for (int k = 0; k < h.counts[l]; k++) {
                int s = h.sym[idx++];
                len_of[s] = (uint8_t)l;
            }
        }
        // canonical codes
        std::vector<uint16_t> code(nsym, 0);
        int nextcode[16];
        nextcode[1] = 0;
        for (int l = 2; l <= 15; l++) nextcode[l] = (nextcode[l - 1] + h.counts[l - 1]) << 1;
        for (int s = 0; s < nsym; s++) {
            int l = len_of[s];
            if (l) code[s] = (uint16_t)nextcode[l]++;
        }
        for (int s = 0; s < nsym; s++) {
            int l = len_of[s];
            if (!l) continue;
            uint32_t rc = reverse(code[s], l);
            int nfill = 1 << (HLen::W - l);
            for (int sfx = 0; sfx < nfill; sfx++) {
                uint32_t key = rc | ((uint32_t)sfx << l);
                h.fast_sym[key] = (uint16_t)s;
                h.fast_len[key] = (uint8_t)l;
            }
        }
    }

    static inline uint32_t reverse(uint32_t v, int n) {
        uint32_t r = 0;
        for (int i = 0; i < n; i++) { r = (r << 1) | (v & 1); v >>= 1; }
        return r;
    }

    inline int decode_sym(HLen &h) {
        if (h.use_fast) {
            while (nbit_ < HLen::W) {
                if (sp_ >= send_) throw InflateError("unexpected end of input");
                hold_ |= (uint32_t)(*sp_++) << nbit_;
                nbit_ += 8;
            }
            uint32_t key = hold_ & ((1u << HLen::W) - 1);
            int l = h.fast_len[key];
            if (l) { hold_ >>= l; nbit_ -= l; return h.fast_sym[key]; }
        }
        // slow canonical walk
        int code = 0, first = 0, index = 0;
        for (int len = 1; len <= 15; len++) {
            code |= (int)bits(1);
            int count = h.counts[len];
            if (code - first < count) return h.sym[index + (code - first)];
            index += count;
            first += count;
            first <<= 1;
            code <<= 1;
        }
        throw InflateError("invalid symbol");
    }

    inline void dynamic_tables(HLen &dl, HLen &dd) {
        static const uint8_t order[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4,
                                          12, 3, 13, 2, 14, 1, 15};
        int hlit = (int)bits(5) + 257;
        int hdist = (int)bits(5) + 1;
        int hclen = (int)bits(4) + 4;
        uint8_t clen[19];
        memset(clen, 0, sizeof(clen));
        for (int i = 0; i < hclen; i++) clen[order[i]] = (uint8_t)bits(3);
        HLen cl;
        make(cl, clen, 19);
        std::vector<uint8_t> lengths(hlit + hdist, 0);
        int i = 0;
        while (i < hlit + hdist) {
            int s = decode_sym(cl);
            if (s < 16) {
                lengths[i++] = (uint8_t)s;
            } else if (s == 16) {
                if (i == 0) throw InflateError("bad repeat");
                int prev = lengths[i - 1];
                int rep = 3 + (int)bits(2);
                while (rep-- && i < hlit + hdist) lengths[i++] = (uint8_t)prev;
            } else if (s == 17) {
                int rep = 3 + (int)bits(3);
                while (rep--) { if (i < hlit + hdist) lengths[i++] = 0; }
            } else {
                int rep = 11 + (int)bits(7);
                while (rep--) { if (i < hlit + hdist) lengths[i++] = 0; }
            }
        }
        make(dl, lengths.data(), hlit);
        make(dd, lengths.data() + hlit, hdist);
    }

    inline int next_byte() {
        if (nbit_ >= 8) {
            int v = (int)(hold_ & 0xff);
            hold_ >>= 8;
            nbit_ -= 8;
            return v;
        }
        if (sp_ >= send_) throw InflateError("unexpected end of input");
        return *sp_++;
    }

    void stored() {
        int drop = nbit_ & 7;
        nbit_ -= drop;
        hold_ >>= drop;
        if (nbit_ == 0 && send_ - sp_ >= 4) {
            uint32_t len = (uint32_t)(sp_[0] | (sp_[1] << 8));
            uint32_t nlen = (uint32_t)(sp_[2] | (sp_[3] << 8));
            if ((len ^ nlen) != 0xffffu) throw InflateError("bad stored block length");
            sp_ += 4;
            if (send_ - sp_ < (long)len) throw InflateError("truncated stored data");
            if (out_ + len > oend_) throw InflateError("output overflow");
            memcpy(out_, sp_, len);
            out_ += len;
            sp_ += len;
            return;
        }
        uint32_t len = (uint32_t)(next_byte() | (next_byte() << 8));
        uint32_t nlen = (uint32_t)(next_byte() | (next_byte() << 8));
        if ((len ^ nlen) != 0xffffu) throw InflateError("bad stored block length");
        if (out_ + len > oend_) throw InflateError("output overflow");
        for (uint32_t i = 0; i < len; i++) *out_++ = (uint8_t)next_byte();
    }

    static const uint16_t LBASE[29], LBITS[29], DBASE[30], DBITS[30];

    size_t decode_block(const HLen *dl, const HLen *dd, int /*nl*/, int /*nd*/) {
        uint8_t *ostart = obase_;
        HLen &l = const_cast<HLen &>(*dl);
        HLen &d = const_cast<HLen &>(*dd);
        for (;;) {
            int sym = decode_sym(l);
            if (sym < 256) {
                if (out_ >= oend_) throw InflateError("output overflow");
                *out_++ = (uint8_t)sym;
            } else if (sym == 256) {
                break;
            } else {
                sym -= 257;
                if (sym >= 29) throw InflateError("bad length symbol");
                int len = LBASE[sym] + (LBITS[sym] ? (int)bits(LBITS[sym]) : 0);
                int dsym = decode_sym(d);
                int dist = DBASE[dsym] + (DBITS[dsym] ? (int)bits(DBITS[dsym]) : 0);
                if (out_ - obase_ < dist) {
                    // distance into previous blocks is not supported (BGZF blocks
                    // are independent deflate streams)
                    throw InflateError("distance before block start");
                }
                if (out_ + len > oend_) throw InflateError("output overflow");
                const uint8_t *from = out_ - dist;
                if (dist >= 16) {
                    while (len > 0 && (size_t)len >= (size_t)dist) {
                        memcpy(out_, from, dist);
                        out_ += dist;
                        from += dist;
                        len -= (int)dist;
                    }
                }
                for (size_t i = 0; i < (size_t)len; i++) out_[i] = from[i];
                out_ += len;
            }
        }
        return (size_t)(out_ - (ostart == obase_ ? ostart : ostart));
    }
};

inline const uint16_t Inflator::LBASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27,
                                             31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
inline const uint16_t Inflator::LBITS[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3,
                                             3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
inline const uint16_t Inflator::DBASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129,
                                             193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097,
                                             6145, 8193, 12289, 16385, 24577};
inline const uint16_t Inflator::DBITS[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7,
                                             8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};

}  // namespace nfl
