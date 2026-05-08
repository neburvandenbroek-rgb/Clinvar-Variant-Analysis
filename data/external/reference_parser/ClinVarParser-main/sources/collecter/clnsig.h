#ifndef CLNSIG_H
#define CLNSIG_H

#include <string.h>

typedef enum {
    CLNSIG_BENIGN            =  0,
    CLNSIG_LIKELY_BENIGN     =  1,
    CLNSIG_VUS               =  2,
    CLNSIG_LIKELY_PATHOGENIC =  3,
    CLNSIG_PATHOGENIC        =  4,
    CLNSIG_UNKNOWN           = -1
} ClnSig;

static inline ClnSig parse_clnsig(const char *s) {
    if (!s) return CLNSIG_UNKNOWN;
    if (strstr(s, "Likely_pathogenic"))      return CLNSIG_LIKELY_PATHOGENIC;
    if (strstr(s, "Pathogenic"))             return CLNSIG_PATHOGENIC;
    if (strstr(s, "Likely_benign"))          return CLNSIG_LIKELY_BENIGN;
    if (strstr(s, "Benign"))                 return CLNSIG_BENIGN;
    if (strstr(s, "Uncertain_significance")) return CLNSIG_VUS;
    return CLNSIG_UNKNOWN;
}

#endif /* CLNSIG_H */
