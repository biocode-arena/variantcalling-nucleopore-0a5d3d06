#!/usr/bin/env python3
"""Final development benchmark: run the tool on every development dataset and
print the accuracy table plus timings, for citation in NOTES.md."""
import os
import subprocess
import sys
import time

DATASETS = [
    ('illumina-35x-dev', '../dev/mini'),
    ('illumina-20x-subsamp', 'tmp/sim20x'),
    ('illumina-10x-subsamp', 'tmp/sim10x'),
    ('hifi-sim-35x', 'tmp/sim_hifi'),
    ('ont-sim-32x', 'tmp/sim_ont'),
    ('illumina-synth-sample', 'tmp/sim_ill3'),
    ('hifi-synth-sample', 'tmp/shifi2'),
    ('ont-synth-sample', 'tmp/sont2'),
    ('illumina-vntr-35x', 'tmp/sim_vntr'),
    ('illumina-vntr-10x', 'tmp/sim_vntr10'),
]
THREADS = sys.argv[1] if len(sys.argv) > 1 else '8'
rows = []
for name, d in DATASETS:
    out = f'tmp/bench_{name}.vcf'
    t0 = time.time()
    subprocess.run(['./variantcaller/bin/nrp', f'{d}/reads.bam', f'{d}/ref.fa', out, THREADS],
                   check=True, capture_output=True)
    dt = time.time() - t0
    r = subprocess.run(['python3', 'tmp/devscore.py', out, f'{d}/truth.vcf.gz',
                        f'{d}/confident.bed', f'{d}/ref.fa'], check=True, capture_output=True,
                       text=True)
    lines = r.stdout.strip().split('\n')
    def f1(line):
        p = line.split()
        return p[1], p[2], p[3], p[4], p[5], p[6], p[7]
    snp = f1(lines[1])
    ind = f1(lines[2])
    mean = lines[3].split('=')[1].strip()
    mbam = os.path.getsize(f'{d}/reads.bam') / 1e6
    rows.append((name, mbam, dt, snp, ind, mean))
    print(f'{name:22s} bam={mbam:7.1f}MB wall={dt:6.2f}s  '
          f'SNP F1={snp[5]} TP={snp[0]} FP={snp[1]} FN={snp[2]} gterr={snp[6]}  '
          f'INDEL F1={ind[5]} TP={ind[0]} FP={ind[1]} FN={ind[2]} gterr={ind[6]}  meanF1={mean}',
          flush=True)
