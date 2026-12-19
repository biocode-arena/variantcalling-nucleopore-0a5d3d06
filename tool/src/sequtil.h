// Small sequence helpers shared by all stages.
#pragma once
#include <cstdint>

namespace nfl {

// A=0 C=1 G=2 T=3, anything else = 4
inline int base2int(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

inline const char *IBASE4 = "ACGT";

inline char comp(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}

}  // namespace nfl
