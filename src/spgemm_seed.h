#ifndef SPGEMM_SEED_H
#define SPGEMM_SEED_H
#include <stdint.h>
#include <stddef.h>

/* Inputs borrow the adapter's sorted entries. LCP is the semantic LCP with
 * the preceding occurrence. Payload is little-endian position + contig/strand. */
typedef struct {
    const uint8_t *entries;
    size_t n;
    int stride, mask_offset, pos_bytes, contig_bytes, ncontigs, soft_mask;
} SeedOccurrences;

typedef struct { size_t first, end; } SeedInterval;
typedef struct {
    SeedInterval *row;
    size_t count, capacity;
} PrefixRows;

typedef struct {
    uint8_t *length;               /* L: zero or selected depth, prefix implicit in input key */
    PrefixRows right[41];          /* R^T: sorted interval rows for each selected depth */
    size_t bytes;                  /* requested heap capacity, including spare interval slots */
} SeedFactors;

int seed_factors_build(SeedFactors *f, const SeedOccurrences *o, int cutoff);
void seed_factors_free(SeedFactors *f);
/* With output NULL accumulate task counts, otherwise advance task write cursors. */
void seed_product(const SeedFactors *f, const SeedOccurrences *o,
                  int64_t *tasks, uint8_t *output);
typedef struct { size_t i; uint32_t back, size; } ProductRow;
typedef void (*BandVisitor)(void *, size_t, int64_t);
ProductRow *seed_anchor_rows(const SeedFactors *f, const SeedOccurrences *o, size_t *offsets);
void seed_visit_row(const SeedFactors *f, const SeedOccurrences *o, ProductRow row,
                    int64_t max_b, int64_t max_diag, BandVisitor visit, void *context);
typedef struct {
    const int32_t *index;
    int64_t first, end;
    const int64_t *ends;
    int failed;
} SeedRange;
void seed_fill_rows(const SeedFactors *, const SeedOccurrences *, const ProductRow *,
                    size_t, SeedRange *, int64_t *, uint8_t *);
#endif
