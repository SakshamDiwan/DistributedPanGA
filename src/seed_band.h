#ifndef PGA_SEED_BAND_H
#define PGA_SEED_BAND_H
#include <stdint.h>
#define PGA_BAND_SHIFT 6
static inline int64_t seed_position_band(int opposite, int64_t a, int64_t b,
                                         int64_t max_b, int64_t max_diag)
{
    int64_t diag = opposite ? max_diag - (a + b) : max_b + (a - b);
    return diag >> PGA_BAND_SHIFT;
}
#endif
