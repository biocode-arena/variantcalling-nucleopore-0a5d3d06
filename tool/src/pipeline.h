#pragma once
#include <string>
#include "aln.h"
#include "bam.h"

namespace nfl {

void load_alignments(const std::string &path, uint64_t skip_unc, AlnStore &st, int32_t keep,
                     int threads);

void dump_stats(const std::string &out, AlnStore &st, const Fasta &fa, int64_t lo, int64_t hi,
                int threads);

void fix_read_orientation(AlnStore &st, const Fasta &fa, int threads);
void selfcheck(int n, AlnStore &st, const Fasta &fa);
void call_variants(const std::string &out, AlnStore &st, const Fasta &fa, int threads);

}  // namespace nfl
