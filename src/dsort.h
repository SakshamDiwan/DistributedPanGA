#ifndef DPGA_DSORT_H
#define DPGA_DSORT_H

#include <stdint.h>
#include <mpi.h>
#include "extract.h"
#include "constants.h"

// Stage 1 — gather to rank 0.
// Every rank's local RecordBuffer is gathered onto `root`. On the root, `out`
// is initialized to hold all records (with the same RecordSizing as `local`);
// on non-roots, `out` is left untouched.
//
// Both buffers must use the same RecordSizing (same record_size, position_bytes,
// contig_strand_bytes). Records are sent as MPI_BYTE; no custom datatype.
//
// On return:
//   - root rank: out->count = sum of all ranks' local->count, out->data
//                holds rank-0 records first, then rank-1, etc.
//   - non-root:  out is untouched (caller should not have init'd it).
//
// The `local` buffer is NOT freed by this call.
void mpi_gather_records(const RecordBuffer *local, RecordBuffer *out,
                        int root, MPI_Comm comm);


// Stage 2 — Alltoallv redistribution + local sort + LCP fixup.

// bucket = first 5 bases = top byte | top 2 bits of next byte.
static inline int record_bucket(const uint8_t *kmer)
{
    return ((int) kmer[0] << 2) | ((int) kmer[1] >> 6);
}

// Walk `local` and count records per 10-bit bucket. Caller-allocated
// `local_counts[NUM_BUCK]` is overwritten.
void bucket_local_counts(const RecordBuffer *local, int64_t *local_counts);

// Compute the destination map from a global histogram.
//   global_counts[NUM_BUCK]  — input, summed across all ranks
//   ksplit[world_size+1]     — output, bucket-index split points
//   select[NUM_BUCK]         — output, Select[bucket] = destination rank
// Algorithm mirrors FastGA's distribute() lines 678-697 with NPARTS = world_size.
// Deterministic given identical input → safe to compute redundantly on every rank.
void compute_destination_map(const int64_t *global_counts, int world_size,
                             int *ksplit, int *select);

// Owner map: which rank owns which k-mers (what run_stage2 uses).
//
// Whole 5-base buckets put about two buckets on each rank at 512 ranks, so one
// heavy bucket made one rank hold several fair shares (human -f 100: 4.5x). The
// owner map cuts finer: 8-base bins, and bins holding more than fair / 8 records
// refined to their 256 12-base sub-units; the units, in k-mer order, are cut at
// the cumulative targets as before (split_cumulative). A 12-base prefix is never
// split across ranks: the merge works on 12-base prefix groups (kmer_adapter's
// 3-byte prefix), so the seeds made are the same for any such cut. Ranks own
// consecutive k-mer ranges, as the boundary check and seam fixup need.
// NUM_BUCK is unchanged; the bucket functions above remain for the unit tests.
#define OWNER_BINS        65536      // 8-base bins: first 2 k-mer bytes
#define OWNER_REFINE_DIV  8          // refine bins above fair / 8

typedef struct {
    int32_t *bin;           // [OWNER_BINS] rank, or -(h+1) = refined bin number h
    int32_t *sub;           // [nrefined * 256] rank of each 12-base sub-unit
    int      nrefined;      // refined bins
    int64_t  nunits;        // units cut (whole bins + 256 per refined bin)
    int64_t  largest_unit;  // records in the largest unit (cannot be split)
    int64_t  total;         // records over all ranks
    int64_t *rank_records;  // [world_size] records each rank will own
} OwnerMap;

static inline int owner_bin(const uint8_t *kmer)
{
    return ((int) kmer[0] << 8) | (int) kmer[1];
}

static inline int owner_of(const OwnerMap *m, const uint8_t *kmer)
{
    int32_t v = m->bin[owner_bin(kmer)];
    return v >= 0 ? v : m->sub[(size_t) (-v - 1) * 256 + kmer[2]];
}

// Collective over comm (two Allreduces: 65,536 counts, then 256 per refined bin).
// Identical on every rank.
void build_owner_map(const RecordBuffer *local, int world_size, MPI_Comm comm,
                     OwnerMap *m);
void owner_map_free(OwnerMap *m);

// organize_send_buffer with the owner map instead of the bucket table.
void organize_send_buffer_owner(const RecordBuffer *local, const OwnerMap *map,
                                int world_size,
                                uint8_t **send_buf_out,
                                int64_t *send_counts_out, int64_t *send_displs_out);

// Reorganize `local` into a contiguous send buffer ordered by destination rank.
// Out-of-place per-rank lists, then concat.
//
//   local            — input buffer (read-only; caller frees later)
//   select           — Select[bucket] -> dest rank, length NUM_BUCK
//   world_size       — number of destination slots
//   send_buf_out     — *send_buf_out set to a freshly malloc'd buffer of
//                      total local->count records, grouped by destination
//   send_counts_out  — caller-supplied int64_t[world_size], byte counts
//   send_displs_out  — caller-supplied int64_t[world_size], byte displacements
//                      (int64: may exceed INT_MAX; see chunked_exchange.h)
//
// Caller frees *send_buf_out when done.
void organize_send_buffer(const RecordBuffer *local, const int *select,
                          int world_size,
                          uint8_t **send_buf_out,
                          int64_t *send_counts_out, int64_t *send_displs_out);

// Run the full stage 2 pipeline on this rank.
// Inputs:
//   local      — this rank's extracted records (from extract_to_records)
//   comm       — MPI communicator (typically MPI_COMM_WORLD)
// Output:
//   recv       — initialized to hold this rank's slice of redistributed records,
//                sorted by k-mer with LCP byte filled correctly relative to the
//                global predecessor (cross-rank LCP boundary fixed up).
//
// Caller must free `recv` (record_buffer_free) when done.
// `local` is NOT freed by this call.
//
// Experiment hook, off by default: if PGA_PRESORT_SHUFFLE is set to a
// non-negative integer seed, the received records are permuted (seeded by
// seed and rank) before sort_records. Used to test whether downstream output
// depends on the pre-sort order of equal k-mers.
void run_stage2(const RecordBuffer *local, RecordBuffer *recv, MPI_Comm comm);

// Per-rank phase times of the most recent run_stage2 call (O1-0
// instrumentation; MPI_Wtime seconds, not reduced across ranks).
typedef struct {
    double hist_s;        // build_owner_map (histograms + Allreduces + owner map)
    double pack_s;        // organize_send_buffer
    double exchange_s;    // Alltoall of counts + recv alloc + exchange
    int64_t exchange_rounds;   // 1 = single Alltoallv; >1 = chunked rounds
    int64_t exchange_staging;  // staging bytes allocated by the chunked path
    double shuffle_s;     // PGA_PRESORT_SHUFFLE permutation (0 when unset)
    double local_sort_s;  // sort_records + recalc_all_lcps
    double verify_s;      // local/cross-rank checks + seam fixup
} Stage2Timing;

extern Stage2Timing g_stage2_timing;

// Walk recv->data, assert non-decreasing k-mer-byte order.
// Returns: number of out-of-order pairs (0 = sorted). If first_bad is non-NULL
// and a violation is found, *first_bad is set to the offending record index.
int64_t verify_per_rank_sorted(const RecordBuffer *recv, int64_t *first_bad);

// Cross-rank check: every rank r exchanges its boundary k-mers with rank r-1
// and rank r+1. Asserts last_kmer[r] <= first_kmer[r+1]. Also returns this
// rank's predecessor's last k-mer in `prev_last_kmer_out` (size KBYTES) so the
// LCP fixup can reuse it. For rank 0, prev_last_kmer_out is left zeroed.
//
// Returns: 0 if all boundaries are ordered, nonzero if this rank's first k-mer
// is < the previous rank's last k-mer.
// `have_prev_out` (may be NULL) reports whether a NON-EMPTY predecessor rank
// exists at all. It is 0 for rank 0, and also for any rank whose predecessors
// all hold zero records -- in which case this rank owns the globally first
// record and its LCP must stay 0 rather than being measured against anything.
int verify_cross_rank_boundaries(const RecordBuffer *recv,
                                 uint8_t *prev_last_kmer_out,
                                 int *have_prev_out,
                                 MPI_Comm comm);

#endif
