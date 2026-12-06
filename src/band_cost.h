#ifndef PGA_BAND_COST_H
#define PGA_BAND_COST_H
#include "spgemm_seed.h"
void prefix_band_costs(const SeedFactors *f, const SeedOccurrences *o,
                       const ProductRow *rows, const size_t *offsets,
                       int64_t max_b, int64_t max_diag, const int32_t *index,
                       int ranks, int cost_cap, double *cost);
#endif
