#ifndef PGA_BAND_CENSUS_H
#define PGA_BAND_CENSUS_H
#include <stdio.h>
#include "spgemm_seed.h"
typedef struct { uint64_t key, count; } CensusBin;
/* Globally summed bins are striped by owner rank. local_records bounds the
 * native rank's distinct (task,band) records; incoming bounds records received
 * at each production owner, including duplicates from different producers. */
FILE *count_bands(const SeedFactors *, const SeedOccurrences *, int64_t, int64_t,
                  const int32_t *plan_index, int rank, int ranks,
                  int64_t *local_records, int64_t *incoming);
#endif
