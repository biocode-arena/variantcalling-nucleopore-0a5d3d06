#!/usr/bin/env python3
import sys
sys.path.insert(0, 'tmp')
from devscore_lib import *

def main():
    args = [a for a in sys.argv[1:] if not a.startswith('-')]
    verbose = '-v' in sys.argv
    out = args[0]
    truth = args[1] if len(args) > 1 else '../dev/mini/truth.vcf.gz'
    bed = args[2] if len(args) > 2 else '../dev/mini/confident.bed'
    refp = args[3] if len(args) > 3 else '../dev/mini/ref.fa'
    refseq = load_ref(refp)
    conf = read_confident(bed)
    tdose, ttyp = load(truth, refseq, conf, use_filter=False)
    qdose, qtyp = load(out, refseq, conf)
    res = defaultdict(lambda: dict(tp=0, fp=0, fn=0, gt_err=0))
    fps, fns = [], []
    for k, t in ttyp.items():
        q, tv = qdose.get(k, 0), tdose[k]
        if q == tv:
            res[t]['tp'] += 1
        elif q > 0:
            res[t]['fn'] += 1
            res[t]['fp'] += 1
            res[t]['gt_err'] += 1
            fns.append(('GT', k, tv, q))
        else:
            res[t]['fn'] += 1
            fns.append(('MISS', k, tv, 0))
    for k, t in qtyp.items():
        q, tv = qdose[k], tdose.get(k, 0)
        if q == tv:
            continue
        if tv > 0:
            continue  # genotype error already counted on the truth side
        # is the same variant present at a nearby position (representation)?
        near = False
        if k[0] in ('D', 'I'):
            for d in range(-4, 5):
                for kk in qdose:
                    if kk == k:
                        continue
                    if kk[0] == k[0] and kk[1] == k[1] + d and kk[2:] == k[2:]:
                        pass
            for d in range(-4, 5):
                kk = (k[0], k[1] + d) + k[2:]
                if kk in ttyp:
                    near = True
        fps.append(('NEAR' if near else 'NOVEL', k, tv, q))
        res[t]['fp'] += 1
    f1s = []
    print(f"{'type':6s} {'TP':>5s} {'FP':>5s} {'FN':>5s} {'prec':>7s} {'rec':>7s} {'F1':>7s} {'gterr':>7s}")
    for typ in ('SNP', 'INDEL'):
        c = res[typ]
        prec = c['tp'] / max(1, c['tp'] + c['fp'])
        rec = c['tp'] / max(1, c['tp'] + c['fn'])
        f1 = 2 * prec * rec / max(1e-9, prec + rec)
        f1s.append(f1)
        print(f"{typ:6s} {c['tp']:5d} {c['fp']:5d} {c['fn']:5d} {prec:7.4f} {rec:7.4f} "
              f"{f1:7.4f} {c['gt_err'] / max(1, c['tp']):7.4f}")
    print(f"mean F1 = {(f1s[0] + f1s[1]) / 2:.4f}")
    if verbose:
        cnt = defaultdict(int)
        for tag, k, tv, q in fps:
            cnt[(tag, k[0])] += 1
        print('FP summary:', dict(cnt))
        cnt = defaultdict(int)
        for tag, k, tv, q in fns:
            cnt[(tag, k[0])] += 1
        print('FN summary:', dict(cnt))
        print('--- FP ---')
        for tag, k, tv, q in sorted(fps, key=lambda x: x[1][1])[:40]:
            print(' ', tag, k)
        print('--- FN ---')
        for tag, k, tv, q in sorted(fns, key=lambda x: x[1][1])[:40]:
            print(' ', tag, k, tv, q)


main()
