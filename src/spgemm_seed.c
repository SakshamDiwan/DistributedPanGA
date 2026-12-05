#include "spgemm_seed.h"
#include "seed_band.h"
#include <stdlib.h>
#include <string.h>

static int lcp(const SeedOccurrences *o, size_t i)
{
    return o->entries[i * o->stride + o->mask_offset + 1];
}

static int append_interval(SeedFactors *f, int d, size_t first, size_t end)
{
    PrefixRows *r = &f->right[d];
    if (r->count == r->capacity) {
        size_t cap = r->capacity + r->capacity / 2 + 1;
        if (cap > SIZE_MAX / sizeof(*r->row)) return -1;
        SeedInterval *rows = realloc(r->row, cap * sizeof(*rows));
        if (!rows) return -1;
        f->bytes += (cap - r->capacity) * sizeof(*rows);
        r->row = rows;
        r->capacity = cap;
    }
    r->row[r->count++] = (SeedInterval){first, end};
    return 0;
}

void seed_factors_free(SeedFactors *f)
{
    free(f->length);
    for (int d = 12; d <= 40; d++) free(f->right[d].row);
    *f = (SeedFactors){0};
}

int seed_factors_build(SeedFactors *f, const SeedOccurrences *o, int cutoff)
{
    *f = (SeedFactors){0};
    if (!o->n) return 0;
    if (o->stride <= 0 || o->n > SIZE_MAX / (size_t)o->stride) return -1;
    f->length = calloc(o->n, 1);
    if (!f->length) return -1;
    f->bytes = o->n;
    size_t end[41] = {0};
    int accepted[41] = {0};
    for (size_t i = 0; i < o->n; i++) {
        int left = i ? lcp(o,i) : 0;
        int right = i+1 < o->n ? lcp(o,i+1) : 0;
        int d = left > right ? left : right;
        if (d > 40) {
            seed_factors_free(f);
            return -1;
        }
        if (d < 12) continue;
        if (o->entries[i * o->stride + o->mask_offset] >= (o->soft_mask ? d : 41))
            continue;
        if (i >= end[d]) {
            /* At a fixed depth these runs are disjoint. Count every member
             * before applying its mask. Complete 12-base runs are rank-local. */
            size_t lo = i, hi = i+1;
            while (lo && lcp(o,lo) >= d) lo--;
            while (hi < o->n && lcp(o,hi) >= d) hi++;
            end[d] = hi;
            accepted[d] = cutoff > 0 && hi-lo < (size_t)cutoff;
            if (accepted[d] && append_interval(f,d,lo,hi)) {
                seed_factors_free(f);
                return -1;
            }
        }
        if (accepted[d]) f->length[i] = (uint8_t)d;
    }
    return 0;
}

static size_t contig_id(const uint8_t *payload, const SeedOccurrences *o)
{
    const uint8_t *field = payload + o->pos_bytes;
    size_t id = field[o->contig_bytes-1] & 127;
    for (int k = o->contig_bytes-2; k >= 0; k--) id = (id << 8) | field[k];
    return id;
}

static SeedInterval selected_interval(const SeedFactors *f, size_t *cursor, size_t i, int d)
{
    const SeedInterval *rows = f->right[d].row;
    while (i >= rows[cursor[d]].end) cursor[d]++;
    return rows[cursor[d]];
}

static inline void expand_row(const SeedOccurrences *o, size_t i, int d, SeedInterval interval,
                              int64_t *tasks, uint8_t *output, int64_t max_b, int64_t max_diag,
                              BandVisitor visit, void *context, SeedRange *range)
{
    const int pbytes = o->pos_bytes + o->contig_bytes;
    const int width = 1 + 2*pbytes;
    const uint8_t *a = o->entries + i*o->stride + o->mask_offset + 2;
    size_t anchor = contig_id(a,o);
    int64_t apos = 0;
    if (visit) memcpy(&apos, a, o->pos_bytes);
    for (size_t j = interval.first; j < interval.end; j++) {
        const uint8_t *mask = o->entries + j*o->stride + o->mask_offset;
        if (i == j || *mask >= (o->soft_mask ? d : 41)) continue;
        const uint8_t *b = mask + 2;
        int opposite = (a[pbytes-1] ^ b[pbytes-1]) >> 7;
        size_t task = ((size_t)opposite*o->ncontigs + anchor)*o->ncontigs + contig_id(b,o);
        if (visit) {
            int64_t bpos = 0;
            memcpy(&bpos, b, o->pos_bytes);
            visit(context, task, seed_position_band(opposite, apos, bpos, max_b, max_diag));
            continue;
        }
        if (range) {
            int64_t t = range->index[task];
            if (t < range->first || t >= range->end) continue;
            task = t - range->first;
            if (tasks[task] >= range->ends[task]) { range->failed = 1; continue; }
        }
        int64_t slot = tasks[task]++;
        if (output) {
            uint8_t *dst = output + (size_t)slot * width;
            dst[0] = d | (opposite << 7);
            memcpy(dst+1,a,pbytes);
            dst[pbytes] &= 127;
            memcpy(dst+1+pbytes,b,pbytes);
        }
    }
}

void seed_product(const SeedFactors *f, const SeedOccurrences *o, int64_t *tasks, uint8_t *output)
{
    size_t cursor[41] = {0};
    for (size_t i = 0; i < o->n; i++) {
        int d = f->length[i];
        if (d) expand_row(o, i, d, selected_interval(f, cursor, i, d), tasks, output, 0, 0, NULL, NULL, NULL);
    }
}

/* Stable anchor grouping visits each selected product row once. No seed pairs
 * are materialized; back and size fit because accepted intervals are < FREQ. */
ProductRow *seed_anchor_rows(const SeedFactors *f, const SeedOccurrences *o, size_t *offsets)
{
    size_t n = 0, cursor[41] = {0};
    for (size_t i = 0; i < o->n; i++) {
        if (!f->length[i]) continue;
        size_t a = contig_id(o->entries + i*o->stride + o->mask_offset+2, o);
        offsets[a+1]++;
        n++;
    }
    if (n > SIZE_MAX/sizeof(ProductRow)) return NULL;
    ProductRow *rows = malloc((n ? n : 1)*sizeof(*rows));
    if (!rows) return NULL;
    for (int a=0; a<o->ncontigs; a++) offsets[a+1] += offsets[a];
    size_t *next = malloc(o->ncontigs*sizeof(*next));
    if (!next) { free(rows); return NULL; }
    memcpy(next, offsets, o->ncontigs*sizeof(*next));
    for (size_t i=0; i<o->n; i++) {
        int d = f->length[i];
        if (!d) continue;
        size_t a = contig_id(o->entries+i*o->stride+o->mask_offset+2, o);
        SeedInterval v = selected_interval(f, cursor, i, d);
        rows[next[a]++] = (ProductRow){i, (uint32_t)(i-v.first), (uint32_t)(v.end-v.first)};
    }
    free(next);
    return rows;
}

void seed_visit_row(const SeedFactors *f, const SeedOccurrences *o, ProductRow row,
                    int64_t max_b, int64_t max_diag, BandVisitor visit, void *context)
{
    size_t first = row.i-row.back;
    expand_row(o, row.i, f->length[row.i], (SeedInterval){first,first+row.size},
               NULL, NULL, max_b, max_diag, visit, context, NULL);
}

void seed_fill_rows(const SeedFactors *f, const SeedOccurrences *o, const ProductRow *rows,
                    size_t n, SeedRange *range, int64_t *cursors, uint8_t *output)
{
    for (size_t k = 0; k < n; k++) {
        ProductRow row = rows[k];
        size_t first = row.i - row.back;
        expand_row(o, row.i, f->length[row.i], (SeedInterval){first, first+row.size},
                   cursors, output, 0, 0, NULL, NULL, range);
    }
}
