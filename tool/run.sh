#!/bin/sh
# NucleoPore entry point: run.sh <reads.bam> <ref.fa> <out.vcf> [threads]
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
BAM=${1?usage: run.sh reads.bam ref.fa out.vcf [threads]}
REF=${2?usage: run.sh reads.bam ref.fa out.vcf [threads]}
OUT=${3?usage: run.sh reads.bam ref.fa out.vcf [threads]}
THREADS=${4:-8}
if [ ! -x "$HERE/bin/nrp" ]; then
    "$HERE/build.sh"
fi
exec "$HERE/bin/nrp" "$BAM" "$REF" "$OUT" "$THREADS"
