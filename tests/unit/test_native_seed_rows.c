// Compare the actual native merge's ordered wire bytes to the bounded row path.
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "fastga_pipeline.h"
#include "task_plan.h"

#undef KMER

enum { CONTIGS = 4, POS = 2, CONTIG = 2, PAYLOAD = POS + CONTIG,
       STRIDE = 9 + PAYLOAD, WIRE = 1 + 2 * PAYLOAD,
       TASKS = 2 * CONTIGS * CONTIGS };

int NTHREADS = 1, VERBOSE = 0, KMER = 40, FREQ, SOFT_MASK;
int NCONTS = CONTIGS, A_PAYLOAD_BYTES = PAYLOAD, B_PAYLOAD_BYTES = PAYLOAD;
int A_POSITION_BYTES = POS, B_POSITION_BYTES = POS;
int A_CONTIG_STRAND_BYTES = CONTIG, B_CONTIG_STRAND_BYTES = CONTIG;
int PAYLOAD_STRAND_BYTE_OFFSET = PAYLOAD - 1, ADAPTER_ENTRY_BYTES = STRIDE;
int ENTRY_MASK_BYTE_OFFSET = 7, ENTRY_LCP_BYTE_OFFSET = 8, ENTRY_PAYLOAD_OFFSET = 9;

static void compare(KmerStreamAdapter *table, PayloadLayout *layout)
{
    int64_t counts[TASKS] = {0};
    Task_Seed_Counts = counts;
    self_adaptamer_merge(table, layout, 1);
    Task_Seed_Counts = NULL;

    TaskPlan plan;
    assert(task_plan_build(&plan, counts, CONTIGS, 2, 128) == 0);
    int32_t task_index[TASKS];
    for (int i = 0; i < TASKS; i++) task_index[i] = -1;
    int64 cursors[TASKS] = {0};
    int64_t end[TASKS] = {0};
    int64_t total = 0;
    for (int t = 0; t < plan.ntasks; t++) {
        const PlanTask *item = plan.tasks + t;
        int key = (item->type * CONTIGS + item->anchor) * CONTIGS + item->partner;
        task_index[key] = t;
        cursors[key] = total;
        total += counts[key];
        end[t] = total;
    }
    assert((total == 0) == (FREQ == 2));

    uint8_t *expected = calloc(total ? (size_t)total : 1, WIRE);
    uint8_t *actual = calloc(total ? (size_t)total : 1, WIRE);
    uint8_t *depth = calloc(table->num_entries, 1);
    assert(expected && actual && depth);
    Seed_Fill_Base = expected;
    Seed_Fill_Cursor = cursors;
    self_adaptamer_merge(table, layout, 1);
    Seed_Fill_Base = NULL;
    Seed_Fill_Cursor = NULL;

    size_t offsets[CONTIGS + 1] = {0};
    SeedOccurrences occ = {table->entries, (size_t)table->num_entries, STRIDE,
                           ENTRY_MASK_BYTE_OFFSET, POS, CONTIG, CONTIGS, SOFT_MASK};
    SeedFactors factors;
    assert(seed_factors_build(&factors, &occ, FREQ) == 0);
    int64_t product_counts[TASKS] = {0};
    seed_product(&factors, &occ, product_counts, NULL);
    assert(memcmp(counts, product_counts, sizeof(counts)) == 0);
    for (int key = 0; key < TASKS; key++) {
        int t = task_index[key];
        product_counts[key] = t > 0 ? end[t - 1] : 0;
    }
    seed_product(&factors, &occ, product_counts, actual);
    assert(memcmp(actual, expected, (size_t)total * WIRE) == 0);
    seed_factors_free(&factors);
    memset(actual, 0, (size_t)total * WIRE);

    SeedRow *rows = native_seed_rows(table, layout, offsets, depth);
    assert(rows);
    // A range of up to three tasks can split one anchor across epochs.
    for (int64_t first = 0; first < plan.ntasks; first += 3) {
        int64_t after = first + 3 < plan.ntasks ? first + 3 : plan.ntasks;
        int64_t next[3];
        for (int64_t t = first; t < after; t++) next[t - first] = t ? end[t - 1] : 0;
        SeedRange range = {task_index, first, after, end + first, 0};
        size_t lo = offsets[plan.tasks[first].anchor];
        size_t hi = offsets[plan.tasks[after - 1].anchor + 1];
        seed_fill_rows(depth, &occ, rows + lo, hi - lo, &range, next, actual);
        assert(!range.failed);
        for (int64_t t = first; t < after; t++) assert(next[t - first] == end[t]);
    }
    assert(memcmp(actual, expected, (size_t)total * WIRE) == 0);
    printf("f=%d soft_mask=%d tasks=%lld directed_seeds=%lld PASS\n",
           FREQ, SOFT_MASK, (long long)plan.ntasks, (long long)total);
    free(rows);
    free(depth);
    free(actual);
    free(expected);
    task_plan_free(&plan);
}

int main(void)
{
    // Constant-depth groups straddle each cutoff. The last group has nested
    // runs of identical keys at 40 bases within a shared 39-base prefix.
    const int sizes[] = {1, 2, 9, 10, 11, 49, 50, 51, 99, 100, 101, 11};
    const size_t groups = sizeof(sizes) / sizeof(*sizes);
    KmerStreamAdapter table = { .entry_bytes = STRIDE, .prefix_plus_entry_bytes = STRIDE + 3,
                                .num_prefixes = 1 << 24 };
    for (size_t p = 0; p < groups; p++) table.num_entries += sizes[p];
    table.entries = calloc(table.num_entries, STRIDE);
    table.cumulative_count_by_prefix = malloc((size_t)table.num_prefixes * sizeof(int64));
    assert(table.entries && table.cumulative_count_by_prefix);
    table.entries_end = table.entries + table.num_entries * STRIDE;

    int64_t i = 0;
    for (size_t p = 0; p < groups; p++) {
        for (int j = 0; j < sizes[p]; j++, i++) {
            uint8_t *entry = table.entries + i * STRIDE;
            int nested = p + 1 == groups;
            const uint8_t masks[] = {0, 39, 40, 41};
            entry[6] = nested ? j / 4 : 0;
            int boundary_lcp = p == 0 ? 0 : (p % 4 == 0 ? 10 : 11);
            entry[ENTRY_LCP_BYTE_OFFSET] = j ? (nested && j % 4 == 0 ? 39 : 40) : boundary_lcp;
            entry[ENTRY_MASK_BYTE_OFFSET] = masks[j % 4];
            // Include exact duplicate payloads as well as both orientations.
            entry[9] = j % 6;
            entry[10] = 1;
            entry[11] = j % CONTIGS;
            entry[12] = j % 3 ? 0 : 0x80;
        }
        table.cumulative_count_by_prefix[p] = i;
    }
    for (int p = (int)groups; p < table.num_prefixes; p++)
        table.cumulative_count_by_prefix[p] = i;

    PayloadLayout layout = {PAYLOAD, CONTIG, 101};
    const int frequencies[] = {2, 10, 50, 100};
    for (size_t k = 0; k < sizeof(frequencies) / sizeof(*frequencies); k++) {
        FREQ = frequencies[k];
        for (SOFT_MASK = 0; SOFT_MASK <= 1; SOFT_MASK++) compare(&table, &layout);
    }
    free_kmer_adapter(&table, &layout);
    return 0;
}
