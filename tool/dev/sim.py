#!/usr/bin/env python3
"""Development read simulator (dev-only helper, not part of the tool).

Generates an aligned BAM for the dev 1 Mb slice from per-haplotype alignment
tapes built from the dev truth records, so the long-read code paths (PacBio
HiFi, Oxford Nanopore) can be tested without an external aligner: every read is
written together with the alignment path it came from.

Error rates are rough approximations: HiFi ~0.1-0.2% indels and ~0.1%
substitutions, ONT R10.4.1 ~1% substitutions and ~2-3% indels with a
homopolymer deletion bias, both with random long soft clips and supplementary
records for a fraction of reads.
"""
import argparse
import gzip
import os
import random
import shutil
import struct
import sys
import zlib
from collections import defaultdict


# ------------------------------------------------------------------ BGZF writer
class BgzfWriter:
    def __init__(self, path):
        self.f = open(path, 'wb')
        self.buf = b''

    def _block(self, data):
        raw = b''
        cs = 60000
        chunks = [data[i:i + cs] for i in range(0, len(data), cs)] or [b'']
        for i, c in enumerate(chunks):
            last = 1 if i == len(chunks) - 1 else 0
            raw += bytes([last]) + struct.pack('<H', len(c))
            raw += struct.pack('<H', (~len(c)) & 0xffff) + c
        bsize_m1 = 18 + len(raw) + 8 - 1
        hdr = (b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00' +
               struct.pack('<H', bsize_m1 & 0xffff))
        return hdr + raw + struct.pack('<II', zlib.crc32(data) & 0xffffffff,
                                       len(data) & 0xffffffff)

    def write(self, data):
        self.buf += data
        while len(self.buf) >= 60000:
            self.f.write(self._block(self.buf[:60000]))
            self.buf = self.buf[60000:]

    def close(self):
        if self.buf:
            self.f.write(self._block(self.buf))
            self.buf = b''
        self.f.write(b'\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00\x1b\x00'
                     b'\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00')
        self.f.close()


CODE = {'A': 1, 'C': 2, 'G': 4, 'T': 8, 'N': 15}


def encode_record(refid, pos, mapq, flag, cig, seq, qual, name):
    nam = name.encode() + b'\x00'
    cigb = b''.join(struct.pack('<I', (ln << 4) | op) for op, ln in cig)
    sq = bytearray((len(seq) + 1) // 2)
    for i, c in enumerate(seq):
        v = CODE.get(c, 15)
        sq[i // 2] |= (v << 4) if i % 2 == 0 else v
    body = struct.pack('<iiBBHHHi', refid, pos, len(nam), min(mapq, 254), 0, len(cig), flag,
                       len(seq))
    body += struct.pack('<iii', -1, -1, 0)
    body += nam + cigb + bytes(sq) + qual
    return struct.pack('<I', len(body)) + body


def revcomp(s):
    return s.translate(str.maketrans('ACGTNacgtn', 'TGCANtgcan'))[::-1]


def cig_rev(cig):
    return [(op, ln) for op, ln in reversed(cig)]


def swap_clips(cig):
    """SAM convention: for a reverse-strand record the CIGAR stays in reference
    order but the stored sequence is reverse-complemented, so the leading and
    trailing soft clips (which count stored bases) move to the opposite end."""
    c = list(cig)
    lead = 0
    if c and c[0][0] == 4:
        lead = c[0][1]
        c = c[1:]
    trail = 0
    if c and c[-1][0] == 4:
        trail = c[-1][1]
        c = c[:-1]
    if trail:
        c = [(4, trail)] + c
    if lead:
        c = c + [(4, lead)]
    return c


def load_truth(path, lo, hi):
    out = []
    with gzip.open(path, 'rt') as f:
        for line in f:
            if line[0] == '#':
                continue
            fl = line.rstrip('\n').split('\t')
            pos = int(fl[1])
            if pos < lo - 2000 or pos > hi + 2000:
                continue
            out.append((pos, fl[3].upper(), [a.upper() for a in fl[4].split(',')],
                        fl[9].split(':')[0]))
    return out


def hap_tape(refseq, lo, hi, vars, which):
    """Per-haplotype alignment tape: list of (kind, ref0, base) in read order,
    kind 'M' (consume ref0, emit base), 'D' (consume ref0), 'I' (emit base)."""
    bypos = defaultdict(list)
    for pos, ref, alts, gt in vars:
        idx = [0 if x == '.' else int(x) for x in gt.replace('|', '/').split('/')]
        for k, ai in enumerate(idx):
            if ai <= 0 or ai > len(alts):
                continue
            if k % 2 == which:
                bypos[pos].append((ref, alts[ai - 1]))
    tape = []
    n = len(refseq)
    i = lo
    while i <= hi:
        if i in bypos:
            consumed = 0
            for ref, alt in bypos[i]:
                j = i - 1
                if j >= n or refseq[j:j + len(ref)] != ref:
                    continue
                consumed = max(consumed, len(ref))
                m = min(len(ref), len(alt))
                for t in range(m):
                    tape.append(('M', j + t, alt[t]))
                if len(alt) > len(ref):
                    for t in range(m, len(alt)):
                        tape.append(('I', j, alt[t]))
                else:
                    for t in range(j + m, j + len(ref)):
                        tape.append(('D', t, ''))
            i += consumed if consumed else 1
            continue
        if i - 1 < n:
            tape.append(('M', i - 1, refseq[i - 1]))
        i += 1
    return tape


def hp_runs(refseq, lo, hi):
    """Homopolymer run length covering each reference position."""
    n = len(refseq)
    out = [0] * (hi - lo + 2)
    j = max(0, lo - 200)
    while j < min(n, hi + 200):
        k = j
        while k + 1 < n and refseq[k + 1] == refseq[j]:
            k += 1
        for t in range(j, k + 1):
            if lo - 1 <= t <= hi:
                out[t - (lo - 1)] = k - j + 1
        j = k + 1
    return out


def split_cig(cig, cut):
    a, b = [], []
    q = 0
    for op, ln in cig:
        qend = q + (ln if op in (0, 1) else 0)
        if qend <= cut:
            a.append((op, ln))
        elif q >= cut:
            b.append((op, ln))
        else:
            if op == 0:
                k = cut - q
                a.append((0, k))
                b.append((0, ln - k))
            elif op == 1:
                k = cut - q
                if k > 0:
                    a.append((1, k))
                if ln - k > 0:
                    b.append((1, ln - k))
            else:
                a.append((op, ln))
        q = qend
    return a, b


def ref_advance(cig):
    return sum(ln for op, ln in cig if op in (0, 2, 3, 7, 8))


def make_read(tape, starts, qlen, runs, lo, pM, pI, pD, hplen, hps, rng):
    """Pick a random start, emit a read and its CIGAR."""
    si = rng.randrange(len(starts))
    ti = starts[si]
    out = []
    ops = []
    refstart = tape[ti][1]
    t = ti
    while t < len(tape) and len(out) < qlen:
        kind, ri, base = tape[t]
        t += 1
        rl = runs[ri - (lo - 1)] if 0 <= ri - (lo - 1) < len(runs) else 1
        sc = hps if rl >= hplen else 1.0
        if kind == 'D':
            ops.append((2, 1))
            continue
        if kind == 'I':
            if rng.random() < pM:
                base = 'ACGT'[rng.randrange(4)]
            out.append(base)
            ops.append((1, 1))
            continue
        r = rng.random()
        if r < pD * sc:
            ops.append((2, 1))
            continue
        if r < (pD + pI) * sc:
            out.append('ACGT'[rng.randrange(4)])
            ops.append((1, 1))
            out.append(base)
            ops.append((0, 1))
            continue
        if r < (pD + pI) * sc + pM:
            o = 'ACGT'[rng.randrange(4)]
            while o == base:
                o = 'ACGT'[rng.randrange(4)]
            out.append(o)
            ops.append((0, 1))
        else:
            out.append(base)
            ops.append((0, 1))
    while ops and ops[-1][0] == 2:
        ops.pop()
    if not out or not ops:
        return None
    cig = []
    for op, ln in ops:
        if cig and cig[-1][0] == op:
            cig[-1][1] += ln
        else:
            cig.append([op, ln])
    assert sum(ln for op, ln in cig if op in (0, 1)) == len(out)
    return refstart, ''.join(out), [(op, ln) for op, ln in cig]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--platform', default='ONT')
    ap.add_argument('--cov', type=float, default=32.0)
    ap.add_argument('--out', default='tmp/sim')
    ap.add_argument('--lo', type=int, default=10000001)
    ap.add_argument('--hi', type=int, default=11000000)
    ap.add_argument('--seed', type=int, default=7)
    ap.add_argument('--pad', type=int, default=60000)
    ap.add_argument('--synth', type=int, default=0)
    ap.add_argument('--ref', default='../dev/mini/ref.fa')
    ap.add_argument('--truth', default='../dev/mini/truth.vcf.gz')
    a = ap.parse_args()
    rng = random.Random(a.seed)
    seq = []
    for line in open(a.ref):
        if line.startswith('>'):
            if seq:
                break
            continue
        seq.append(line.strip())
    refseq = ''.join(seq).upper()
    tlo, thi = a.lo - a.pad, a.hi + a.pad
    vs = load_truth(a.truth, tlo, thi) if a.truth != 'none' else []
    if a.synth:
        rng2 = random.Random(a.seed + 991)
        used = [p for p, _, _, _ in vs]
        n = 0
        tries = 0
        while n < a.synth and tries < a.synth * 60:
            tries += 1
            p = rng2.randrange(a.lo + 1000, a.hi - 1000)
            if any(abs(p - q) < 80 for q in used):
                continue
            kind = rng2.random()
            if kind < 0.55:
                ref = refseq[p - 1]
                alt = rng2.choice([c for c in 'ACGT' if c != ref])
            elif kind < 0.75:
                L = rng2.choice([1, 1, 1, 2, 3])
                ref = refseq[p - 1:p - 1 + L + 1]
                alt = ref[0]
            else:
                L = rng2.choice([1, 1, 2, 3, 4, 5, 8])
                ref = refseq[p - 1]
                alt = ref + ''.join(rng2.choice('ACGT') for _ in range(L))
            if len(ref) > 1 and refseq[p - 1:p - 1 + len(ref)] != ref:
                continue
            gt = rng2.choice(['0/1', '0/1', '0/1', '1/1', '1/1'])
            vs.append((p, ref.upper(), [alt.upper()], gt))
            used.append(p)
            n += 1
        print(f'added {n} synthetic variants')
    plat = a.platform.upper()
    if plat in ('PACBIO', 'HIFI'):
        pM, pI, pD, qm, rl, hps, hplen = 0.0012, 0.0012, 0.0020, 33, 14000, 2.0, 6
        plat = 'PACBIO'
    elif plat == 'ONT':
        pM, pI, pD, qm, rl, hps, hplen = 0.010, 0.015, 0.022, 14, 20000, 3.0, 5
    else:
        pM, pI, pD, qm, rl, hps, hplen = 0.0012, 0.0004, 0.0006, 37, 151, 1.5, 8
        plat = 'ILLUMINA'
    tapes = []
    starts = []
    for which in (0, 1):
        tp = hap_tape(refseq, tlo, thi, vs, which)
        st = []
        for i, (kind, ri, base) in enumerate(tp):
            if kind != 'I':
                st.append(i)
        tapes.append(tp)
        starts.append(st)
    runs = hp_runs(refseq, tlo, thi)
    print(f'tapes: {len(tapes[0])} and {len(tapes[1])} items, {len(starts[0])} start positions')
    os.makedirs(a.out, exist_ok=True)
    bam = os.path.join(a.out, 'reads.bam')
    nreads = max(1, int(a.cov * (a.hi - a.lo) / rl))
    hdr = f'@HD\tVN:1.6\tSO:coordinate\n@RG\tID:rg1\tPL:{plat}\tLB:lib1\tSM:SIM\n'
    hdr += '@SQ\tSN:chr20\tLN:%d\n' % len(refseq)
    body = b'BAM\x01' + struct.pack('<i', len(hdr)) + hdr.encode() + struct.pack('<i', 1)
    body += struct.pack('<i', 6) + b'chr20\x00' + struct.pack('<i', len(refseq))
    w = BgzfWriter(bam)
    w.write(body)
    recs = []
    for i in (range(nreads) if plat != "ILLUMINA" else []):
        h = i % 2
        ln = rl if plat == 'ILLUMINA' else int(rng.lognormvariate(0, 0.4) * rl)
        ln = max(300, ln)
        r = make_read(tapes[h], starts[h], ln, runs, tlo, pM, pI, pD, hplen, hps, rng)
        if r is None:
            continue
        ref0, rd, cig = r
        sc5 = sc3 = 0
        if plat != 'ILLUMINA':
            if rng.random() < 0.25:
                sc5 = rng.randrange(20, min(400, max(21, len(rd) // 4)))
            if rng.random() < 0.25:
                sc3 = rng.randrange(20, min(400, max(21, len(rd) // 4)))
        s5 = ''.join(rng.choice('ACGT') for _ in range(sc5))
        s3 = ''.join(rng.choice('ACGT') for _ in range(sc3))
        mapq = 60
        u = rng.random()
        if u < 0.03:
            mapq = rng.randrange(0, 20)
        elif u < 0.045:
            mapq = 0
        rev = rng.random() < 0.5
        supp = plat != 'ILLUMINA' and rng.random() < 0.35 and len(rd) > 4000
        parts = []
        if supp:
            cut = rng.randrange(max(1, len(rd) // 3), max(2, 2 * len(rd) // 3))
            ca, cb = split_cig(cig, cut)
            pa = ref0
            pb = ref0 + ref_advance(ca)
            ra = ([(4, sc5)] if sc5 else []) + ca
            rb = cb + ([(4, sc3)] if sc3 else [])
            parts.append((ra, s5 + rd[:cut], pa, 0))
            parts.append((rb, rd[cut:] + s3, pb, 2048))
        else:
            full = (([(4, sc5)] if sc5 else []) + cig + ([(4, sc3)] if sc3 else []))
            parts.append((full, s5 + rd + s3, ref0, 0))
        for (c, sq, p, fl) in parts:
            if not sq or not c:
                continue
            if rev:
                # standard SAM: SEQ is reverse-complemented, the CIGAR keeps
                # reference order (its query runs opposite to the stored SEQ)
                sq = revcomp(sq)
                fl |= 16
            q = bytes([max(2, min(45, int(rng.gauss(qm, 3))))] * len(sq))
            recs.append((p, encode_record(0, p, mapq, fl, c, sq, q, f'sim{i}')))
    if plat == 'ILLUMINA':
        # paired-end fragments
        nfrag = int(a.cov * (a.hi - a.lo) / (2 * rl))
        for i in range(nfrag):
            h = i % 2
            flen = max(200, int(rng.gauss(420, 70)))
            r = make_read(tapes[h], starts[h], flen, runs, tlo, pM, pI, pD, hplen, hps, rng)
            if r is None:
                continue
            ref0, frag, cig = r
            if len(frag) < 2 * rl:
                continue
            # split the fragment alignment at the mate boundaries
            qtot = sum(ln for op, ln in cig if op in (0, 1))
            c1, crest = split_cig(cig, rl)
            q1 = rl
            keep = qtot - rl
            cmid, c2 = split_cig(crest, max(0, keep - rl))
            s1 = frag[:q1]
            s2 = frag[qtot - rl:]
            p2 = ref0 + ref_advance(c1) + ref_advance(cmid)
            for m, (cc, ss, pp) in enumerate([(c1, s1, ref0), (c2, s2, p2)]):
                seg = ss if m == 0 else revcomp(ss)
                fl = 1 | (64 if m == 0 else 128) | (16 if m else 0)
                mapq = 60
                u = rng.random()
                if u < 0.008:
                    mapq = rng.randrange(1, 20)
                elif u < 0.012:
                    mapq = 0
                q = bytes([max(2, min(45, int(rng.gauss(qm, 2))))] * len(seg))
                recs.append((pp, encode_record(0, pp, mapq, fl, cc, seg, q, f'frag{i}m{m}')))
            if rng.random() < 0.10:  # optical duplicates
                for k in (0, 1):
                    sp, rec = recs[-2 + k]
                    fl, = struct.unpack('<H', rec[4 + 14:4 + 16])
                    rec2 = rec[:4 + 14] + struct.pack('<H', fl | 1024) + rec[4 + 16:]
                    recs.append((sp, rec2))
    recs.sort(key=lambda x: x[0])
    for _, rec in recs:
        w.write(rec)
    w.close()
    print(f'sim {plat} cov={a.cov}: {len(recs)} records, '
          f'{os.path.getsize(bam) / 1e6:.1f} MB -> {bam}')
    with gzip.open(os.path.join(a.out, 'truth.vcf.gz'), 'wt') as tf:
        tf.write('##fileformat=VCFv4.2\n')
        tf.write(f'##contig=<ID=chr20,length={len(refseq)}>\n')
        tf.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSIM\n')
        for p, ref, alts, gt in sorted(vs):
            tf.write(f'chr20\t{p}\t.\t{ref}\t{",".join(alts)}\t50\tPASS\t.\tGT\t{gt}\n')
    if not os.path.exists(os.path.join(a.out, 'ref.fa')):
        shutil.copy(a.ref, os.path.join(a.out, 'ref.fa'))
    try:
        shutil.copy('../dev/mini/confident.bed', os.path.join(a.out, 'confident.bed'))
    except Exception:
        pass


if __name__ == '__main__':
    main()
