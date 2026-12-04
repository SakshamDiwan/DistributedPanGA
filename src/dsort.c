#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>
#include <mpi.h>

#include "dsort.h"
#include "sort.h"
#include "record.h"
#include "chunked_exchange.h"

// LCP encoding.
//
// Byte 0 of every record holds a SEMANTIC LCP — the number of bases in common
// with the previous record's k-mer, range [0, 40]. This is computed by
// simple_kmer_lcp_bases (in sort.c) and applied uniformly across the buffer by
// recalc_all_lcps after sort_records, overwriting whatever msd_sort wrote.
//
// We deliberately do NOT keep msd_sort's internal byte 0 because its encoding
// mixes two formulas (intra-bucket and inter-bucket) that don't agree with
// "bases in common" at part[] boundaries. Same convention applies at rank
// seams (the cross-rank fixup in run_stage2 also writes simple_kmer_lcp_bases).

// Stage 1 — gather to rank 0.

void mpi_gather_records(const RecordBuffer *local, RecordBuffer *out,
                        int root, MPI_Comm comm)
{
    int my_rank, world_size;
    MPI_Comm_rank(comm, &my_rank);
    MPI_Comm_size(comm, &world_size);

    int rsize = local->sizing.record_size;

    int64_t local_bytes_64 = local->count * (int64_t) rsize;
    if (local_bytes_64 > INT_MAX)
    {
        fprintf(stderr, "rank %d: local byte count %lld exceeds int range\n",
                my_rank, (long long) local_bytes_64);
        MPI_Abort(comm, 1);
    }
    int local_bytes = (int) local_bytes_64;

    int *recv_counts = NULL;
    int *recv_displs = NULL;
    if (my_rank == root)
    {
        recv_counts = (int *) malloc(world_size * sizeof(int));
        recv_displs = (int *) malloc(world_size * sizeof(int));
        if (recv_counts == NULL || recv_displs == NULL)
        {
            fprintf(stderr, "mpi_gather_records: out of memory for count arrays\n");
            MPI_Abort(comm, 1);
        }
    }

    MPI_Gather(&local_bytes, 1, MPI_INT,
               recv_counts,  1, MPI_INT,
               root, comm);

    if (my_rank == root)
    {
        int64_t total_bytes = 0;
        for (int r = 0; r < world_size; r++)
        {
            recv_displs[r] = (int) total_bytes;
            total_bytes += recv_counts[r];
            if (total_bytes > INT_MAX)
            {
                fprintf(stderr,
                        "mpi_gather_records: total byte count %lld exceeds int range "
                        "(MPI_Gatherv displ uses int)\n",
                        (long long) total_bytes);
                MPI_Abort(comm, 1);
            }
        }
        int64_t total_records = total_bytes / rsize;

        out->sizing   = local->sizing;
        out->count    = total_records;
        out->capacity = total_records;
        out->data = (uint8_t *) malloc(total_bytes + 1);
        if (out->data == NULL)
        {
            fprintf(stderr,
                    "mpi_gather_records: out of memory for gathered buffer (%lld bytes)\n",
                    (long long) total_bytes);
            MPI_Abort(comm, 1);
        }
    }

    MPI_Gatherv(local->data, local_bytes, MPI_BYTE,
                (my_rank == root) ? out->data : NULL,
                recv_counts, recv_displs, MPI_BYTE,
                root, comm);

    if (my_rank == root)
    {
        free(recv_counts);
        free(recv_displs);
    }
}


// Stage 2 — bucket counting and splitter.

void bucket_local_counts(const RecordBuffer *local, int64_t *local_counts)
{
    int rsize = local->sizing.record_size;
    for (int i = 0; i < NUM_BUCK; i++)
        local_counts[i] = 0;
    for (int64_t i = 0; i < local->count; i++)
    {
        const uint8_t *kmer = local->data + i * rsize + KMER_OFFSET;
        local_counts[record_bucket(kmer)] += 1;
    }
}

// Cut nunits consecutive units (record counts counts[]) into world_size runs at the
// cumulative targets k * total / world_size; a unit that crosses a target goes to the
// side it is mostly on. Mirror of FastGA's distribute() lines 678-697 with
// NPARTS = world_size. unit_rank[u] = rank of unit u (non-decreasing); ksplit (optional)
// = first unit of each rank. Returns the number of split points made (ranks from there
// on are empty).
static int split_cumulative(const int64_t *counts, int64_t nunits, int world_size,
                            int *ksplit, int *unit_rank)
{
    int64_t total = 0;
    for (int64_t i = 0; i < nunits; i++)
        total += counts[i];

    if (ksplit) ksplit[0] = 0;
    int n = 1;
    int64_t target = total / world_size;
    int64_t cum = 0;

    for (int64_t i = 0; i < nunits; i++)
    {
        int64_t cum_before = cum;
        cum += counts[i];
        if (cum >= target)
        {
            if (cum - target > target - cum_before)
            {
                unit_rank[i] = n;
                if (ksplit) ksplit[n] = (int) i;
            }
            else
            {
                unit_rank[i] = n - 1;
                if (ksplit) ksplit[n] = (int) (i + 1);
            }
            n += 1;
            // Guard: don't overshoot the array if rounding produces too many splits.
            if (n > world_size) n = world_size;
            target = ((int64_t) n * total) / world_size;
        }
        else
        {
            unit_rank[i] = n - 1;
        }
    }
    return n;
}

void compute_destination_map(const int64_t *global_counts, int world_size,
                             int *ksplit, int *select)
{
    int n = split_cumulative(global_counts, NUM_BUCK, world_size, ksplit, select);
    ksplit[world_size] = NUM_BUCK;

    // Defensive: if rounding/empty buckets produced fewer splits than world_size,
    // fill the trailing ksplit entries with NUM_BUCK so the empty ranks get
    // empty (but well-defined) slices.
    for (int r = n; r < world_size; r++)
        ksplit[r] = NUM_BUCK;
}


// Owner map (used by run_stage2): see dsort.h.
void build_owner_map(const RecordBuffer *local, int world_size, MPI_Comm comm,
                     OwnerMap *m)
{
    int rsize = local->sizing.record_size;
    memset(m, 0, sizeof(*m));

    // 1. records per 8-base bin, summed over ranks
    int64_t *my_bin_counts = calloc(OWNER_BINS, sizeof(int64_t));
    int64_t *bin_counts = malloc(OWNER_BINS * sizeof(int64_t));
    m->bin = malloc(OWNER_BINS * sizeof(int32_t));
    if (my_bin_counts == NULL || bin_counts == NULL || m->bin == NULL)
    {
        fprintf(stderr, "build_owner_map: out of memory\n");
        MPI_Abort(comm, 1);
    }
    for (int64_t i = 0; i < local->count; i++)
        my_bin_counts[owner_bin(local->data + i * rsize + KMER_OFFSET)] += 1;
    MPI_Allreduce(my_bin_counts, bin_counts, OWNER_BINS, MPI_INT64_T, MPI_SUM, comm);

    int64_t total = 0;
    for (int b = 0; b < OWNER_BINS; b++)
        total += bin_counts[b];
    int64_t fair = total / world_size;
    int64_t refine_above = fair / OWNER_REFINE_DIV;
    if (refine_above < 1) refine_above = 1;

    // 2. bins above fair / OWNER_REFINE_DIV are refined to 12 bases (256 sub-units)
    int nrefined = 0;
    for (int b = 0; b < OWNER_BINS; b++)
        m->bin[b] = bin_counts[b] > refine_above ? -(++nrefined) : 0;
    m->nrefined = nrefined;
    int64_t *sub_counts = NULL;
    if (nrefined > 0)
    {
        int64_t *my_sub_counts = calloc((size_t) nrefined * 256, sizeof(int64_t));
        sub_counts = malloc((size_t) nrefined * 256 * sizeof(int64_t));
        if (my_sub_counts == NULL || sub_counts == NULL)
        {
            fprintf(stderr, "build_owner_map: out of memory (%d refined bins)\n", nrefined);
            MPI_Abort(comm, 1);
        }
        for (int64_t i = 0; i < local->count; i++)
        {
            const uint8_t *k = local->data + i * rsize + KMER_OFFSET;
            int32_t v = m->bin[owner_bin(k)];
            if (v < 0)
                my_sub_counts[(size_t) (-v - 1) * 256 + k[2]] += 1;
        }
        MPI_Allreduce(my_sub_counts, sub_counts, nrefined * 256, MPI_INT64_T, MPI_SUM, comm);
        free(my_sub_counts);
    }

    // 3. units in k-mer order: a whole bin, or the 256 sub-units of a refined bin
    int64_t nunits = (int64_t) OWNER_BINS - nrefined + (int64_t) nrefined * 256;
    int64_t *unit_counts = malloc(nunits * sizeof(int64_t));
    int     *unit_rank = malloc(nunits * sizeof(int));
    if (unit_counts == NULL || unit_rank == NULL)
    {
        fprintf(stderr, "build_owner_map: out of memory (%lld units)\n", (long long) nunits);
        MPI_Abort(comm, 1);
    }
    int64_t u = 0;
    for (int b = 0; b < OWNER_BINS; b++)
    {
        if (m->bin[b] < 0)
        {
            memcpy(unit_counts + u, sub_counts + (size_t) (-m->bin[b] - 1) * 256, 256 * sizeof(int64_t));
            u += 256;
        }
        else
            unit_counts[u++] = bin_counts[b];
    }
    split_cumulative(unit_counts, nunits, world_size, NULL, unit_rank);

    // 4. lookup tables: bin -> rank, or refined bin -> its 256 ranks
    m->sub = malloc(((size_t) nrefined * 256 + 1) * sizeof(int32_t));
    m->rank_records = calloc(world_size, sizeof(int64_t));
    if (m->sub == NULL || m->rank_records == NULL)
    {
        fprintf(stderr, "build_owner_map: out of memory\n");
        MPI_Abort(comm, 1);
    }
    u = 0;
    for (int b = 0; b < OWNER_BINS; b++)
    {
        if (m->bin[b] < 0)
        {
            int32_t *s = m->sub + (size_t) (-m->bin[b] - 1) * 256;
            for (int j = 0; j < 256; j++, u++)
                s[j] = unit_rank[u];
        }
        else
        {
            m->bin[b] = unit_rank[u];
            u++;
        }
    }
    int64_t largest = 0;
    for (u = 0; u < nunits; u++)
    {
        m->rank_records[unit_rank[u]] += unit_counts[u];
        if (unit_counts[u] > largest) largest = unit_counts[u];
    }
    m->nunits       = nunits;
    m->largest_unit = largest;
    m->total        = total;
    free(unit_counts); free(unit_rank); free(sub_counts); free(bin_counts); free(my_bin_counts);
}

void owner_map_free(OwnerMap *m)
{
    free(m->bin); free(m->sub); free(m->rank_records);
    memset(m, 0, sizeof(*m));
}

// One [split] line: how even the k-mer ranges are.
static void print_owner_map(const OwnerMap *m, int world_size)
{
    int64_t most = 0;
    int empty = 0;
    for (int r = 0; r < world_size; r++)
    {
        if (m->rank_records[r] > most) most = m->rank_records[r];
        if (m->rank_records[r] == 0) empty++;
    }
    double fair = (double) m->total / world_size;
    fprintf(stderr, "[split] owner map: %d 8-base bins, %d refined to 12 bases, %lld units; "
                    "largest unit %lld records (%.3f x fair); records per rank max %lld "
                    "(%.2f x fair %.0f), empty ranks %d\n",
            OWNER_BINS, m->nrefined, (long long) m->nunits,
            (long long) m->largest_unit, fair > 0 ? m->largest_unit / fair : 0.0,
            (long long) most, fair > 0 ? most / fair : 0.0, fair, empty);
}


// Stage 2 — send-side organization (per-rank lists, then concat).

// Destination of one record, either through the old bucket table (select) or the
// owner map; run_stage2 uses the owner map, the bucket path is kept for the unit tests.
typedef struct { const int *select; const OwnerMap *map; } DestCtx;

static inline int dest_of(const DestCtx *c, const uint8_t *kmer)
{
    return c->map ? owner_of(c->map, kmer) : c->select[record_bucket(kmer)];
}

static void organize_by(const RecordBuffer *local, const DestCtx *ctx, int world_size,
                        uint8_t **send_buf_out,
                        int64_t *send_counts_out, int64_t *send_displs_out);

void organize_send_buffer(const RecordBuffer *local, const int *select,
                          int world_size,
                          uint8_t **send_buf_out,
                          int64_t *send_counts_out, int64_t *send_displs_out)
{
    DestCtx c = { select, NULL };
    organize_by(local, &c, world_size, send_buf_out, send_counts_out, send_displs_out);
}

void organize_send_buffer_owner(const RecordBuffer *local, const OwnerMap *map,
                                int world_size,
                                uint8_t **send_buf_out,
                                int64_t *send_counts_out, int64_t *send_displs_out)
{
    DestCtx c = { NULL, map };
    organize_by(local, &c, world_size, send_buf_out, send_counts_out, send_displs_out);
}

static void organize_by(const RecordBuffer *local, const DestCtx *ctx, int world_size,
                        uint8_t **send_buf_out,
                        int64_t *send_counts_out, int64_t *send_displs_out)
{
    int rsize = local->sizing.record_size;

    int64_t per_rank_records[world_size];
    for (int r = 0; r < world_size; r++)
        per_rank_records[r] = 0;

    for (int64_t i = 0; i < local->count; i++)
    {
        const uint8_t *kmer = local->data + i * rsize + KMER_OFFSET;
        int dest = dest_of(ctx, kmer);
        per_rank_records[dest] += 1;
    }

    int64_t total_bytes = 0;
    for (int r = 0; r < world_size; r++)
    {
        int64_t bytes_for_r = per_rank_records[r] * (int64_t) rsize;
        send_counts_out[r] = bytes_for_r;
        send_displs_out[r] = total_bytes;
        total_bytes += bytes_for_r;
    }

    // Allocate the contiguous send buffer (+1 for any downstream sentinel).
    uint8_t *send_buf = (uint8_t *) malloc(total_bytes + 1);
    if (send_buf == NULL)
    {
        fprintf(stderr,
                "organize_send_buffer: out of memory for send buffer (%lld bytes)\n",
                (long long) total_bytes);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // Pass 2: walk records again, write each to its destination's slot.
    // cursor[r] tracks byte offset within send_buf for rank r.
    int64_t cursor[world_size];
    for (int r = 0; r < world_size; r++)
        cursor[r] = send_displs_out[r];

    for (int64_t i = 0; i < local->count; i++)
    {
        const uint8_t *src = local->data + i * rsize;
        int dest = dest_of(ctx, src + KMER_OFFSET);
        memcpy(send_buf + cursor[dest], src, rsize);
        cursor[dest] += rsize;
    }

    *send_buf_out = send_buf;
}


// Stage 2 — verification helpers.

int64_t verify_per_rank_sorted(const RecordBuffer *recv, int64_t *first_bad)
{
    int rsize = recv->sizing.record_size;
    int64_t bad = 0;
    int64_t fb = -1;
    for (int64_t i = 1; i < recv->count; i++)
    {
        const uint8_t *a = recv->data + (i - 1) * rsize + KMER_OFFSET;
        const uint8_t *b = recv->data +  i      * rsize + KMER_OFFSET;
        if (memcmp(a, b, KBYTES) > 0)
        {
            if (fb < 0) fb = i;
            bad++;
        }
    }
    if (first_bad) *first_bad = fb;
    return bad;
}

int verify_cross_rank_boundaries(const RecordBuffer *recv,
                                 uint8_t *prev_last_kmer_out,
                                 int *have_prev_out,
                                 MPI_Comm comm)
{
    int have_prev = 0;
    int my_rank, world_size;
    MPI_Comm_rank(comm, &my_rank);
    MPI_Comm_size(comm, &world_size);

    int rsize = recv->sizing.record_size;

    // Edge k-mers we own. If we have zero records, send a max-valued sentinel
    // up to our successor (so its boundary check passes vacuously) and ignore
    // what we receive from our predecessor for the comparison.
    uint8_t my_first[KBYTES];
    uint8_t my_last[KBYTES];
    int     have_records = (recv->count > 0);

    if (have_records)
    {
        memcpy(my_first, recv->data + KMER_OFFSET, KBYTES);
        memcpy(my_last,
               recv->data + (recv->count - 1) * rsize + KMER_OFFSET, KBYTES);
    }
    else
    {
        memset(my_first, 0xff, KBYTES);  // empty: any predecessor will be <= this
        memset(my_last,  0x00, KBYTES);  // empty: any successor will be >= this
    }

    uint8_t prev_last[KBYTES];
    memset(prev_last, 0, KBYTES);

    // Find the last k-mer of the nearest NON-EMPTY rank before this one.
    //
    // A one-hop MPI_Sendrecv is wrong here: a rank holding no records has no
    // last k-mer, so it would contribute an all-zero sentinel and its successor
    // would compute its seam LCP against that instead of against the real
    // predecessor, which may be several ranks back. The boundary check would
    // also pass vacuously against the sentinel.
    //
    // World size is bounded (contig assignment caps it at 127) and the payload
    // is KBYTES+1 per rank, so an Allgather is cheap and obviously correct.
    {
        int      stride = KBYTES + 1;
        uint8_t  mine[KBYTES + 1];
        uint8_t *all = (uint8_t *) malloc((size_t) world_size * stride);

        if (all == NULL)
        {
            fprintf(stderr, "verify_cross_rank_boundaries: out of memory\n");
            MPI_Abort(comm, 1);
        }

        mine[0] = (uint8_t) (have_records ? 1 : 0);
        memcpy(mine + 1, my_last, KBYTES);
        MPI_Allgather(mine, stride, MPI_BYTE, all, stride, MPI_BYTE, comm);

        for (int r = my_rank - 1; r >= 0; r--)
            if (all[(size_t) r * stride])                 // that rank had records
            {
                memcpy(prev_last, all + (size_t) r * stride + 1, KBYTES);
                have_prev = 1;
                break;
            }
        free(all);
    }

    int local_bad = 0;
    if (have_prev && have_records)
    {
        if (memcmp(prev_last, my_first, KBYTES) > 0)
            local_bad = 1;
    }

    if (prev_last_kmer_out)
        memcpy(prev_last_kmer_out, prev_last, KBYTES);
    if (have_prev_out)
        *have_prev_out = have_prev;

    int global_bad;
    MPI_Allreduce(&local_bad, &global_bad, 1, MPI_INT, MPI_SUM, comm);
    return global_bad;
}


// Stage 2 — full pipeline.

Stage2Timing g_stage2_timing;

static uint64_t splitmix64(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Fisher-Yates over whole records. Deterministic for a given (seed, rank).
static void shuffle_records(RecordBuffer *b, uint64_t seed, int rank)
{
    int rsize = b->sizing.record_size;
    uint8_t tmp[64];
    uint64_t state = seed ^ ((uint64_t) rank * 0xD1B54A32D192ED03ULL);
    if (rsize > (int) sizeof(tmp))
    {
        fprintf(stderr, "shuffle_records: record size %d too large\n", rsize);
        exit(1);
    }
    for (int64_t i = b->count - 1; i > 0; i--)
    {
        int64_t j = (int64_t) (splitmix64(&state) % (uint64_t) (i + 1));
        if (j == i) continue;
        uint8_t *a = b->data + i * rsize, *c = b->data + j * rsize;
        memcpy(tmp, a, rsize);
        memcpy(a, c, rsize);
        memcpy(c, tmp, rsize);
    }
}

void run_stage2(const RecordBuffer *local, RecordBuffer *recv, MPI_Comm comm)
{
    int my_rank, world_size;
    MPI_Comm_rank(comm, &my_rank);
    MPI_Comm_size(comm, &world_size);

    int rsize = local->sizing.record_size;
    Stage2Timing *tm = &g_stage2_timing;
    memset(tm, 0, sizeof(*tm));
    double t0 = MPI_Wtime(), t1;

    // Owner map from the global histogram, computed identically on every rank
    // (deterministic given identical input).
    OwnerMap omap;
    build_owner_map(local, world_size, comm, &omap);
    if (my_rank == 0)
        print_owner_map(&omap, world_size);
    t1 = MPI_Wtime(); tm->hist_s = t1 - t0; t0 = t1;

    int64_t *send_counts = (int64_t *) malloc(world_size * sizeof(int64_t));
    int64_t *send_displs = (int64_t *) malloc(world_size * sizeof(int64_t));
    int64_t *recv_counts = (int64_t *) malloc(world_size * sizeof(int64_t));
    if (!send_counts || !send_displs || !recv_counts)
    {
        fprintf(stderr, "run_stage2: out of memory for count arrays\n");
        MPI_Abort(comm, 1);
    }

    uint8_t *send_buf = NULL;
    organize_send_buffer_owner(local, &omap, world_size,
                               &send_buf, send_counts, send_displs);
    t1 = MPI_Wtime(); tm->pack_s = t1 - t0; t0 = t1;

    // int64 sizes: per-rank totals may exceed INT_MAX (large datasets).
    xchg_exchange_sizes(send_counts, recv_counts, comm);

    int64_t recv_total_bytes = 0;
    for (int r = 0; r < world_size; r++)
        recv_total_bytes += recv_counts[r];
    int64_t recv_record_count = recv_total_bytes / rsize;

    recv->sizing   = local->sizing;
    recv->count    = recv_record_count;
    recv->capacity = recv_record_count;
    recv->data     = (uint8_t *) malloc(recv_total_bytes + 1);
    if (recv->data == NULL)
    {
        fprintf(stderr, "run_stage2: out of memory for recv buffer on rank %d (%lld bytes)\n",
                my_rank, (long long) recv_total_bytes + 1);
        MPI_Abort(comm, 1);
    }

    // One Alltoallv when every rank's totals fit the round budget (the
    // pre-existing behaviour), otherwise bounded rounds; same bytes either way.
    XchgSource xsrc = { send_buf, NULL, NULL };
    XchgSink   xdst = { recv->data, NULL, NULL };
    XchgStats  xst;
    chunked_alltoallv(send_counts, recv_counts, rsize, xchg_round_budget_from_env(),
                      &xsrc, &xdst, comm, &xst);
    tm->exchange_rounds  = xst.rounds;
    tm->exchange_staging = xst.staging_bytes;

    free(send_buf);
    free(send_counts);
    free(send_displs);
    free(recv_counts);
    owner_map_free(&omap);
    t1 = MPI_Wtime(); tm->exchange_s = t1 - t0; t0 = t1;

    const char *shuffle_env = getenv("PGA_PRESORT_SHUFFLE");
    if (shuffle_env != NULL && shuffle_env[0] != '\0')
    {
        uint64_t seed = strtoull(shuffle_env, NULL, 10);
        if (my_rank == 0)
            fprintf(stderr, "run_stage2: PGA_PRESORT_SHUFFLE=%llu -- permuting "
                            "received records before sort (experiment)\n",
                    (unsigned long long) seed);
        shuffle_records(recv, seed, my_rank);
        t1 = MPI_Wtime(); tm->shuffle_s = t1 - t0; t0 = t1;
    }

    sort_records(recv);

#ifdef LCPs
    // Overwrite msd_sort's mixed-formula byte 0 with our base-level LCP.
    recalc_all_lcps(recv);
#endif
    t1 = MPI_Wtime(); tm->local_sort_s = t1 - t0; t0 = t1;
    int64_t first_bad = -1;
    int64_t bad = verify_per_rank_sorted(recv, &first_bad);
    if (bad != 0)
    {
        fprintf(stderr,
                "run_stage2: rank %d local sort check FAIL (%lld violations, first at %lld)\n",
                my_rank, (long long) bad, (long long) first_bad);
        MPI_Abort(comm, 2);
    }

    // Cross-rank boundary check; also collects prev_last for the LCP fixup below.
    uint8_t prev_last_kmer[KBYTES];
    int have_prev = 0;
    int boundary_bad = verify_cross_rank_boundaries(recv, prev_last_kmer,
                                                    &have_prev, comm);
    if (boundary_bad != 0)
    {
        if (my_rank == 0)
            fprintf(stderr,
                    "run_stage2: cross-rank boundary check FAIL (%d ranks reported violation)\n",
                    boundary_bad);
        MPI_Abort(comm, 3);
    }

    // LCP boundary fixup. For ranks ≥ 1, recalc_all_lcps wrote 0 into
    // recv->data[0] because it treats the rank-local first record as having no
    // predecessor. The actual predecessor is on rank r-1, exchanged above.
    // Overwrite recv->data[0] with the correct cross-rank LCP using the same
    // convention as the rest of the buffer:
    //
    //   LCPS=1 build (default):  simple_kmer_lcp_bases(prev_last, my_first)
    //                            range [0, 40], same as recalc_all_lcps used
    //                            for every other record.
    //
    //   LCPS=0 build (testing):  byte 0 is a 0/1 boundary marker.
    // Only when a non-empty predecessor actually exists. If every rank before
    // this one is empty, this rank holds the globally first record, whose LCP
    // recalc_all_lcps already set to 0 -- overwriting it here would measure it
    // against a sentinel that corresponds to no real k-mer.
    if (have_prev && recv->count > 0)
    {
        const uint8_t *my_first = recv->data + KMER_OFFSET;
#ifdef LCPs
        recv->data[0] = (uint8_t) simple_kmer_lcp_bases(prev_last_kmer, my_first, KBYTES);
#else
        int same = (memcmp(prev_last_kmer, my_first, KBYTES) == 0);
        recv->data[0] = same ? 0 : 1;
#endif
    }
    tm->verify_s = MPI_Wtime() - t0;
}
