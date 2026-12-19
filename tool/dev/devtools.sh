#!/bin/sh
# Development driver scripts behind the numbers in NOTES.md.
# Run from the directory that *contains* variantcaller/ and the supplied slice
# at ../dev/mini. Everything written here is development scratch; the tool
# itself only needs variantcaller/build.sh + variantcaller/run.sh.
set -e
V=variantcaller
mkdir -p tmp tmp/sim10x tmp/sim20x tmp/sim_hifi tmp/sim_ont tmp/sim_ill3 tmp/shifi2 tmp/sont2

# --- build ---------------------------------------------------------------
$V/build.sh                                    # ~13 s, g++ -O2 -std=c++17 -pthread

# --- accuracy on the supplied development slice --------------------------
$V/run.sh ../dev/mini/reads.bam ../dev/mini/ref.fa out.vcf 8
python3 $V/dev/devscore.py out.vcf ../dev/mini/truth.vcf.gz \
        ../dev/mini/confident.bed ../dev/mini/ref.fa -v

# --- depth subsampling of the supplied short-read slice ------------------
python3 $V/dev/subsam.py ../dev/mini/reads.bam tmp/sim10x/reads.bam 0.29
python3 $V/dev/subsam.py ../dev/mini/reads.bam tmp/sim20x/reads.bam 0.57
cp ../dev/mini/ref.fa ../dev/mini/truth.vcf.gz ../dev/mini/confident.bed tmp/sim10x/
cp ../dev/mini/ref.fa ../dev/mini/truth.vcf.gz ../dev/mini/confident.bed tmp/sim20x/

# --- simulated long reads and an independent synthetic sample ------------
python3 $V/dev/sim.py --platform ILLUMINA --cov 35 --synth 3000 --truth none \
        --out tmp/sim_ill3 --ref ../dev/mini/ref.fa
python3 $V/dev/sim.py --platform PACBIO   --cov 35 --out tmp/sim_hifi \
        --ref ../dev/mini/ref.fa --truth ../dev/mini/truth.vcf.gz
python3 $V/dev/sim.py --platform ONT      --cov 32 --out tmp/sim_ont \
        --ref ../dev/mini/ref.fa --truth ../dev/mini/truth.vcf.gz
python3 $V/dev/sim.py --platform PACBIO   --cov 35 --synth 1200 --truth none \
        --out tmp/shifi2 --ref ../dev/mini/ref.fa
python3 $V/dev/sim.py --platform ONT      --cov 32 --synth 1200 --truth none \
        --out tmp/sont2  --ref ../dev/mini/ref.fa
cp ../dev/mini/confident.bed tmp/sim_ill3/; cp ../dev/mini/confident.bed tmp/shifi2/
cp ../dev/mini/confident.bed tmp/sont2/

# --- the whole table -----------------------------------------------------
python3 $V/dev/bench.py 8

# --- parameter sweeps (NRP_SET overrides any Cfg field) ------------------
for rm in 0.0003 0.001 0.004 0.012 0.025; do
  printf 'rate_max=%-7s ' $rm
  NRP_SET="rate_max=$rm" $V/bin/nrp ../dev/mini/reads.bam ../dev/mini/ref.fa out.vcf 8 2>/dev/null
  python3 $V/dev/devscore.py out.vcf | sed -n '2,4p' | tr '\n' ' '; echo
done
for f in 0.0002 0.005 0.02 0.04 0.08; do
  printf 'snp_floor=%-7s ' $f
  NRP_SET="snp_floor=$f" $V/bin/nrp ../dev/mini/reads.bam ../dev/mini/ref.fa out.vcf 8 2>/dev/null
  python3 $V/dev/devscore.py out.vcf | sed -n '2,4p' | tr '\n' ' '; echo
done
for q in 4 8 12 20 60; do
  printf 'pin_slack=%-3s  ' $q
  NRP_SET="pin_slack=$q" $V/bin/nrp ../dev/mini/reads.bam ../dev/mini/ref.fa out.vcf 8 2>/dev/null
  python3 $V/dev/devscore.py out.vcf | sed -n '2,4p' | tr '\n' ' '; echo
done
for d in tmp/sim10x tmp/sim20x ../dev/mini; do
  for p in "scale_min=0.45" "snv_ac=2" "indel_ac=2" "snv_excess=2.5"; do
    printf '%-12s %-16s ' $(basename $d) "$p"
    NRP_SET="$p" $V/bin/nrp $d/reads.bam $d/ref.fa out.vcf 8 2>/dev/null
    python3 $V/dev/devscore.py out.vcf $d/truth.vcf.gz $d/confident.bed $d/ref.fa | sed -n '4p'
  done
done

# Diagnostics inside bin/nrp that were used while developing (unused by run.sh):
#   --stats FILE [--region LO-HI]  per-base depth / base / indel / clip counters
#   --dumpr N                      decode records (cross-checked against an
#                                  independent Python BAM parser)
#   --selfcheck N                  internal read walk vs a straightforward re-walk
#   --dbg LO-HI LEVEL              candidates, per-read likelihoods, decisions
#   NRP_DUMPIND=FILE               dump every indel candidate group
#   NRP_DUMPDEC=FILE               dump every indel genotyping decision
