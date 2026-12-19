Development helpers (not used by run.sh).

* `sim.py` - builds aligned BAMs for the 1 Mb development slice from per-haplotype
  alignment tapes derived from a truth VCF (`--synth N` adds N random extra
  variants, `--platform ILLUMINA|PACBIO|ONT`, `--cov`, `--pad`). Used because no
  long-read data and no second sample were supplied. Writes BGZF blocks with
  uncompressed DEFLATE members, which also exercises the caller's stored-block
  path.
* `subsam.py` - subsamples a real BAM by fragment to a target depth.
* `devscore_lib.py`, `devscore.py` - proxy scorer: canonicalises alleles
  (trim + left-shift, the SAM-spec left-alignment rule) and compares per-allele
  dosage inside a confident-regions BED.
* `bench.py` - runs the caller and the proxy scorer over every development
  dataset and prints the table quoted in NOTES.md.
* `devtools.sh` - the commands behind the numbers in NOTES.md.

Run them from the directory that contains `variantcaller/`, with the supplied
slice at `../dev/mini/`.
