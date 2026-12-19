// BAM / BGZF reading helpers and reference FASTA loading.
#pragma once
#include <atomic>
#include <condition_variable>
#include <cstdio>
#include <cstring>
#include <functional>
#include <mutex>
#include <queue>
#include <string>
#include <thread>
#include <vector>

#include "inflate.h"

namespace nfl {

inline void fail(const std::string &msg) {
    fprintf(stderr, "nrp: %s\n", msg.c_str());
    exit(2);
}

// ---------------- thread pool ----------------
class Pool {
public:
    Pool() = default;
    explicit Pool(int n) {
        for (int i = 0; i < n; i++) workers_.emplace_back([this] { loop(); });
    }
    ~Pool() {
        {
            std::unique_lock<std::mutex> lk(mu_);
            stop_ = true;
            cv_.notify_all();
        }
        for (auto &t : workers_) t.join();
    }
    void add(std::function<void()> f) {
        {
            std::unique_lock<std::mutex> lk(mu_);
            q_.push(std::move(f));
            pending_++;
        }
        cv_.notify_one();
    }
    void wait_idle() {
        std::unique_lock<std::mutex> lk(mu_);
        done_cv_.wait(lk, [this] { return pending_ == 0; });
    }
    int size() const { return (int)workers_.size(); }

private:
    void loop() {
        for (;;) {
            std::function<void()> job;
            {
                std::unique_lock<std::mutex> lk(mu_);
                cv_.wait(lk, [this] { return stop_ || !q_.empty(); });
                if (stop_ && q_.empty()) return;
                job = std::move(q_.front());
                q_.pop();
            }
            job();
            {
                std::unique_lock<std::mutex> lk(mu_);
                pending_--;
                if (pending_ == 0) done_cv_.notify_all();
            }
        }
    }
    std::vector<std::thread> workers_;
    std::queue<std::function<void()>> q_;
    std::mutex mu_;
    std::condition_variable cv_, done_cv_;
    bool stop_ = false;
    int pending_ = 0;
};

// ---------------- BGZF ----------------
class Bgzf {
public:
    // Verifies the first block carries a BC extra field; returns its total size.
    static bool is_bgzf(const std::string &path, uint32_t *first_bsize) {
        FILE *fp = fopen(path.c_str(), "rb");
        if (!fp) fail("cannot open " + path);
        uint8_t hdr[64];
        if (fread(hdr, 1, 12, fp) != 12 || hdr[0] != 0x1f || hdr[1] != 0x8b || hdr[2] != 8 ||
            !(hdr[3] & 4)) {
            fclose(fp);
            return false;
        }
        int xlen = hdr[10] | (hdr[11] << 8);
        if (xlen < 4 || xlen > 48) {
            fclose(fp);
            return false;
        }
        if (fread(hdr + 12, 1, xlen, fp) != (size_t)xlen) {
            fclose(fp);
            return false;
        }
        int p = 0;
        bool ok = false;
        uint32_t bs = 0;
        while (p + 4 <= xlen) {
            int sl = hdr[12 + p + 2] | (hdr[12 + p + 3] << 8);
            if (hdr[12 + p] == 'B' && hdr[12 + p + 1] == 'C' && sl == 2) {
                bs = (uint32_t)(hdr[12 + p + 4] | (hdr[12 + p + 5] << 8)) + 1;
                ok = true;
                break;
            }
            p += 4 + sl;
        }
        fclose(fp);
        if (ok && first_bsize) *first_bsize = bs;
        return ok;
    }

    // Size of the gzip header (fixed + extra + name/comment/crc) of one block.
    static size_t gzheader_size(const uint8_t *src) {
        int flg = src[3];
        size_t p = 10;
        if (flg & 4) {
            int xlen = src[p] | (src[p + 1] << 8);
            p += 2 + (size_t)xlen;
        }
        if (flg & 8) {
            while (src[p]) p++;
            p++;
        }
        if (flg & 16) {
            while (src[p]) p++;
            p++;
        }
        if (flg & 2) p += 2;
        return p;
    }

    // Inflate one block (gzip header skipped, 8-byte trailer ignored).
    static uint32_t inflate_block(const uint8_t *src, uint32_t csize, uint8_t *dst,
                                  size_t dstcap) {
        size_t p = gzheader_size(src);
        if (p + 1 >= csize) return 0;
        static thread_local Inflator inf;
        return (uint32_t)inf.run(src + p, csize - p - 8, dst, dstcap);
    }
};

// Sequential uncompressed reader, used for the BAM header only.
class BgzfStream {
public:
    explicit BgzfStream(FILE *fp_) : fp(fp_) {}
    // returns false at end of data
    bool read(void *dst, size_t n) {
        uint8_t *d = (uint8_t *)dst;
        size_t got = 0;
        while (got < n) {
            if (pos >= len) {
                if (!next_block()) return false;
            }
            size_t k = std::min(n - got, len - pos);
            memcpy(d + got, buf.data() + pos, k);
            pos += k;
            got += k;
            unc_ += k;
        }
        return true;
    }
    uint64_t uncompressed_tell() const { return unc_; }

private:
    bool next_block() {
        uint8_t hdr[16];
        long at = ftell(fp);
        if (fread(hdr, 1, 12, fp) != 12) return false;
        if (hdr[0] != 0x1f || hdr[1] != 0x8b) { fseek(fp, at, SEEK_SET); return false; }
        if (!(hdr[3] & 4)) fail("BGZF block without extra field");
        int xlen = hdr[10] | (hdr[11] << 8);
        std::vector<uint8_t> full(hdr, hdr + 12);
        full.resize(12 + (size_t)xlen);
        if (fread(full.data() + 12, 1, xlen, fp) != (size_t)xlen) return false;
        uint32_t bsize = 0;
        int p = 0;
        while (p + 4 <= xlen) {
            int sl = full[12 + p + 2] | (full[12 + p + 3] << 8);
            if (full[12 + p] == 'B' && full[12 + p + 1] == 'C' && sl == 2) {
                bsize = (uint32_t)(full[12 + p + 4] | (full[12 + p + 5] << 8)) + 1;
                break;
            }
            p += 4 + sl;
        }
        if (!bsize) fail("BGZF block without BC subfield");
        size_t hdr_bytes = 12 + (size_t)xlen;
        size_t need = bsize - hdr_bytes;
        full.resize(hdr_bytes + need);
        if (fread(full.data() + hdr_bytes, 1, need, fp) != need) return false;
        if (buf.size() < 65536) buf.resize(65536);
        len = Bgzf::inflate_block(full.data(), bsize, buf.data(), buf.size());
        pos = 0;
        return len > 0;
    }
    FILE *fp;
    std::vector<uint8_t> buf = std::vector<uint8_t>(65536);
    size_t pos = 0, len = 0;
    uint64_t unc_ = 0;
};

// ---------------- reference FASTA ----------------
struct Fasta {
    std::string name;
    std::vector<char> seq;  // uppercase bases

    char at(int64_t p) const {
        if (p < 0 || p >= (int64_t)seq.size()) return 'N';
        return seq[p];
    }
    std::string sub(int64_t a, int64_t b) const {
        if (a < 0) a = 0;
        if (b > (int64_t)seq.size()) b = seq.size();
        if (b <= a) return std::string();
        return std::string(seq.data() + a, (size_t)(b - a));
    }
    void slice(int64_t a, int64_t b, std::string &out) const {
        out.clear();
        out.reserve((size_t)(b - a));
        for (int64_t i = a; i < b; i++) out.push_back(at(i));
    }
};

inline Fasta load_fasta_try(const std::string &path, const std::string &want);
inline Fasta load_fasta(const std::string &path, const std::string &want) {
    // prefer an exact "chr20" record, then the requested name, then the first
    try {
        if (want == "chr20") return load_fasta_try(path, "chr20");
    } catch (...) {
    }
    return load_fasta_try(path, want);
}

inline Fasta load_fasta_try(const std::string &path, const std::string &want) {
    Fasta fa;
    FILE *fp = fopen(path.c_str(), "rb");
    if (!fp) fail("cannot open " + path);
    std::string line;
    std::vector<char> buf(1 << 22);
    size_t fill = 0, lpos = 0;
    auto next_line = [&](std::string &s) -> bool {
        s.clear();
        for (;;) {
            while (lpos < fill) {
                char c = buf[lpos++];
                if (c == '\n') return true;
                if (c != '\r') s.push_back(c);
            }
            fill = fread(buf.data(), 1, buf.size(), fp);
            lpos = 0;
            if (fill == 0) return !s.empty();
        }
    };
    bool in_target = false, started = false;
    while (next_line(line)) {
        if (!line.empty() && line[0] == '>') {
            if (in_target) break;
            if (started && want.empty()) break;
            size_t sp = line.find_first_of(" \t");
            std::string nm = line.substr(1, sp == std::string::npos ? std::string::npos : sp - 1);
            if (nm == want || (!started && want.empty())) {
                in_target = true;
                fa.name = nm;
                started = true;
            }
        } else if (in_target) {
            for (char c : line) fa.seq.push_back((char)toupper((unsigned char)c));
        }
    }
    fclose(fp);
    if (fa.seq.empty()) fail("no sequence " + want + " in " + path);
    return fa;
}

}  // namespace nfl
