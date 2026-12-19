#!/usr/bin/env python3
"""Development scorer: out.vcf vs truth.vcf.gz inside confident.bed.

Every record is turned into canonical left-aligned allele keys, one per
genotype copy. A key with the same dosage in truth and query is a true
positive; a key present in both with different dosage is a genotype error
(one false positive and one false negative, as hap.py scores it); a key only
in the query is a false positive; only in the truth a false negative.
"""
import bisect
import gzip
import sys
from collections import defaultdict


def read_confident(path):
    iv = []
    for line in open(path):
        f = line.split('\t')
        iv.append((int(f[1]), int(f[2])))
    iv.sort()
    return ([x[0] for x in iv], iv)


def in_conf(conf, pos):
    starts, iv = conf
    i = bisect.bisect_right(starts, pos)
    for j in range(max(0, i - 2), min(len(iv), i + 2)):
        if iv[j][0] <= pos < iv[j][1]:
            return True
    return False


def canon(pos, ref, alt, refseq):
    p, r, a = pos, ref.upper(), alt.upper()
    while len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    while len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        r, a = r[1:], a[1:]
        p += 1
    guard = 0
    while len(r) != len(a) and p > 1 and guard < 600:
        guard += 1
        # a pure indel can be shifted one base left when the base it releases at
        # the right equals the base it picks up at the left, i.e. when the last
        # base of ALT equals the last base of REF
        if r[-1] == a[-1]:
            prev = refseq[p - 2]
            r = prev + r[:-1]
            a = prev + a[:-1]
            p -= 1
        else:
            break
    if len(r) == 1 and len(a) == 1:
        return ('S', p, r, a)
    if len(a) == 1:
        return ('D', p + 1, len(r) - 1)
    if len(r) == 1:
        return ('I', p, a[1:])
    return ('C', p, r, a)


def load(path, refseq, conf, use_filter=True):
    dose = defaultdict(int)
    tmap = {}
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fl = line.rstrip('\n').split('\t')
            if use_filter and fl[6] not in ('PASS', '.'):
                continue
            pos = int(fl[1])
            if conf and not in_conf(conf, pos):
                continue
            gt = fl[9].split(':')[0]
            idx = [0 if x == '.' else int(x) for x in gt.replace('|', '/').split('/')]
            alts = [] if fl[4] == '.' else fl[4].split(',')
            ref = fl[3].upper()
            for ai in idx:
                if ai <= 0 or ai > len(alts):
                    continue
                k = canon(pos, ref, alts[ai - 1], refseq)
                dose[k] += 1
                tmap[k] = 'SNP' if k[0] == 'S' else 'INDEL'
    return dose, tmap



def load_ref(path):
    seq = []
    for line in open(path):
        if line.startswith('>'):
            if seq:
                break
            continue
        seq.append(line.strip())
    return ''.join(seq).upper()
