// pga-mpi-merge: Phase 4b — distributed merge + load-balanced alignment.
//
// Each rank runs:
//   1. Read_GDB, extract its share of records.
//   2. run_stage2 (Alltoallv redistribute by k-mer range: 8-base bins, heavy bins cut
//      at 12 bases, see dsort.h OwnerMap; + sort).
//   3. Build KmerStreamAdapter on local sorted slice.
//   4. self_adaptamer_merge, counting pass: seeds per task (type, anchor, partner).
//   5. align_with_queue: same task list on every rank; fill pass writes this rank's
//      seeds in task order into MPI-allocated memory; node-shared genome; window cost
//      per task; items (batches of tasks, and window groups of giant tasks); a dynamic
//      queue hands out items, whose seeds are read from every rank with MPI_Get;
//      giants' clean-up; la_sort + la_merge.
//   6. ALNtoPAF.
//
// Seeds never leave the rank that made them except as one-sided reads, and
// alignments of different tasks are independent (FastGA's stale-bepos fix), so the
// output equals fixed FastGA's for any number of ranks.
//
// Environment: PGA_FREQ (seed frequency cutoff, FastGA -f, default 10),
// PGA_SHARED_RC=0 (no node-shared reverse complement: halves the shared genome,
// slower), PGA_SCRATCH_DIR, PGA_ALNTOPAF_TIMEOUT, PGA_PAIR_TASKS, PGA_MEM_STAGE_RESET.
//
// Usage:  mpirun -n N pga-mpi-merge <gdb-stem>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>
#include <stdint.h>
#include <limits.h>
#include <time.h>
#include <unistd.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/types.h>
#include <pthread.h>
#include <mpi.h>

#include "extract.h"
#include "record.h"
#include "sort.h"
#include "dsort.h"
#include "run_cmd.h"
#include "constants.h"
#include "GDB.h"
#include "kmer_adapter.h"
#include "task_plan.h"
#include "spgemm_seed.h"
#include "seed_spool.h"
#include "band_cost.h"
#include <errno.h>
#include "libfastk.h"
#include "align.h"
#include "alncode.h"
#include "gene_core.h"
#include "fastga_pipeline.h"
#include "chunked_exchange.h"

// constants.h's #define KMER 40 collides with the runtime int variable.
#undef KMER

#define ROOT 0

// Externs consumed by fastga_pipeline.c.
int    NTHREADS   = 1;
int    SELF       = 1;
int    SOFT_MASK  = 0;
int    VERBOSE    = 1;
int    KMER       = 40;

int    FREQ        = 10;          // PGA_FREQ overrides
int    CHAIN_BREAK = 2000;
int    CHAIN_MIN   = 170;
int    ALIGN_MIN   = 100;
double ALIGN_RATE  = 0.3;

// Byte layouts the merge works on (values for yeast7; set in main below).
//
//   adapter entry (13):  [ k-mer suffix (7) ][ mask ][ LCP ][ payload (4) ]
//                         0                   7       8      9
//   payload (4):         [ position (3, little-endian) ][ contig|strand (1) ]
//   seed (9):            [ shared bases (1) ][ A payload (4) ][ B payload (4) ]
//
// A / B are the two k-mers of a seed pair (FastGA's I / J); in self-alignment
// their widths are equal. The strand is the top bit of the payload's last byte.
int    A_PAYLOAD_BYTES,                  // payload bytes, A side (4)
       B_PAYLOAD_BYTES;                  // payload bytes, B side (4)
int    A_CONTIG_STRAND_BYTES,            // contig|strand field bytes, A side (1)
       B_CONTIG_STRAND_BYTES;            // contig|strand field bytes, B side (1)
int    A_POSITION_BYTES,                 // position bytes = offset of the contig field, A (3)
       B_POSITION_BYTES;                 // same, B side (3)
int    PAYLOAD_STRAND_BYTE_OFFSET;       // payload byte whose top bit is the strand (3)
int    ADAPTER_ENTRY_BYTES,              // bytes per adapter entry (13)
       ENTRY_MASK_BYTE_OFFSET,           // offset of the mask byte, always 0 (7)
       ENTRY_LCP_BYTE_OFFSET,            // offset of the LCP byte (8)
       ENTRY_PAYLOAD_OFFSET;             // offset of the payload (9)

int    NCONTS;
int64  AMXPOS, BMXPOS, MAXDAG;
int    DBYTE;

int    *Perm1    = NULL;
int    *Perm2    = NULL;
char   *SORT_PATH = NULL;
char   *ALGN_UNIQ = NULL;
char   *ALGN_PAIR = NULL;

// --- Instrumentation (PR 1) ----------------------------------------------
//
// Memory: each stage's peak RSS comes from VmHWM in /proc/self/status. The
// high-water mark is reset at every stage boundary by writing "5" to
// /proc/self/clear_refs (Linux >= 4.0); if that fails the peaks are
// cumulative and reset_ok is 0 in the output.
//
// The reset also resets what getrusage / wait4 report as ru_maxrss, so
// /usr/bin/time -v and sacct MaxRSS then show only the last stage. Use
// overall_peak_kb from the [pr1-mem] line instead, or set
// PGA_MEM_STAGE_RESET=0 to keep the external numbers valid (per-stage peaks
// are then cumulative).

enum { MEM_EXTRACT, MEM_STAGE2, MEM_ADAPTER, MEM_MERGE, MEM_REDIST,
       MEM_ALIGN, MEM_CONVERT, MEM_NSTAGES };
static const char *Mem_Stage_Name[MEM_NSTAGES] =
  { "extract", "stage2", "adapter", "merge", "redist", "align", "convert" };
static long Mem_Peak_KB[MEM_NSTAGES];
static long Mem_End_KB[MEM_NSTAGES];
static int  Mem_Reset_OK = 1;

static void read_rss_kb(long *rss_kb, long *hwm_kb)
{
    char line[256];
    FILE *f = fopen("/proc/self/status", "r");
    *rss_kb = *hwm_kb = -1;
    if (f == NULL) return;
    while (fgets(line, sizeof(line), f)) {
        if (strncmp(line, "VmRSS:", 6) == 0) *rss_kb = atol(line + 6);
        else if (strncmp(line, "VmHWM:", 6) == 0) *hwm_kb = atol(line + 6);
    }
    fclose(f);
}

static void reset_hwm(void)
{
    const char *e = getenv("PGA_MEM_STAGE_RESET");
    if (e != NULL && strcmp(e, "0") == 0) { Mem_Reset_OK = 0; return; }
    int fd = open("/proc/self/clear_refs", O_WRONLY);
    if (fd < 0 || write(fd, "5", 1) != 1) Mem_Reset_OK = 0;
    if (fd >= 0) close(fd);
}

// Record the stage that just ended, then start the next one.
static void mem_stage_end(int stage)
{
    long rss, hwm;
    read_rss_kb(&rss, &hwm);
    Mem_Peak_KB[stage] = hwm;
    Mem_End_KB[stage]  = rss;
    reset_hwm();
}

// Node memory. Per-rank RSS counts the pages of the node-shared genome each rank has
// touched, so it cannot be summed into node memory; the node's own number is
// MemTotal - MemAvailable from /proc/meminfo. The first rank on each node runs a
// sampler thread (once a second, no MPI calls) that keeps the peak since the last
// mark; node_mem_mark(stage) prints one [mem-node] line with the value now and the
// peak since the previous mark, and node_mem_finish prints the run's peak. Marks
// follow the first rank on the node; ranks on the node may be in other steps.
static double now_s(void);
static int             Node_Leader = 0;
static pthread_t       Node_Sampler;
static pthread_mutex_t Node_Lock = PTHREAD_MUTEX_INITIALIZER;
static volatile int    Node_Stop = 0;
static long            Node_Peak_KB = 0, Node_Run_Peak_KB = 0, Node_Total_KB = 0;
static double          Node_T0 = 0;
static char            Node_Host[64] = "?";
static int             Node_Leader_Rank = 0;

static void meminfo_kb(long *total, long *avail)
{
    char line[256];
    *total = *avail = -1;
    FILE *f = fopen("/proc/meminfo", "r");
    if (f == NULL) return;
    while (fgets(line, sizeof(line), f) && (*total < 0 || *avail < 0)) {
        if (strncmp(line, "MemTotal:", 9) == 0) *total = atol(line + 9);
        else if (strncmp(line, "MemAvailable:", 13) == 0) *avail = atol(line + 13);
    }
    fclose(f);
}

static long node_used_kb(void)
{
    long t, a;
    meminfo_kb(&t, &a);
    return (t < 0 || a < 0) ? -1 : t - a;
}

static void *node_sampler(void *arg)
{
    (void) arg;
    while (!Node_Stop) {
        long u = node_used_kb();
        pthread_mutex_lock(&Node_Lock);
        if (u > Node_Peak_KB) Node_Peak_KB = u;
        if (u > Node_Run_Peak_KB) Node_Run_Peak_KB = u;
        pthread_mutex_unlock(&Node_Lock);
        usleep(1000000);
    }
    return NULL;
}

static void node_mem_start(int my_rank)
{
    MPI_Comm nc;
    int nr;
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, my_rank, MPI_INFO_NULL, &nc);
    MPI_Comm_rank(nc, &nr);
    MPI_Comm_free(&nc);
    Node_Leader = (nr == 0);
    if (!Node_Leader) return;
    long a;
    meminfo_kb(&Node_Total_KB, &a);
    gethostname(Node_Host, sizeof(Node_Host) - 1);
    Node_Leader_Rank = my_rank;
    Node_T0 = now_s();
    Node_Peak_KB = Node_Run_Peak_KB = node_used_kb();
    fprintf(stderr, "[mem-node] host=%s rank=%d stage=start t=0.0 used_gb=%.1f peak_gb=%.1f total_gb=%.1f\n",
            Node_Host, my_rank, Node_Peak_KB / 1e6, Node_Peak_KB / 1e6, Node_Total_KB / 1e6);
    if (pthread_create(&Node_Sampler, NULL, node_sampler, NULL) != 0) Node_Leader = 0;
}

static void node_mem_mark(const char *stage)
{
    if (!Node_Leader) return;
    long u = node_used_kb();
    pthread_mutex_lock(&Node_Lock);
    if (u > Node_Peak_KB) Node_Peak_KB = u;
    if (u > Node_Run_Peak_KB) Node_Run_Peak_KB = u;
    long p = Node_Peak_KB;
    Node_Peak_KB = u;                     // next interval starts from the value now
    pthread_mutex_unlock(&Node_Lock);
    fprintf(stderr, "[mem-node] host=%s rank=%d stage=%s t=%.1f used_gb=%.1f peak_gb=%.1f total_gb=%.1f\n",
            Node_Host, Node_Leader_Rank, stage, now_s() - Node_T0, u / 1e6, p / 1e6, Node_Total_KB / 1e6);
}

static void node_mem_finish(void)
{
    if (!Node_Leader) return;
    node_mem_mark("end");
    Node_Stop = 1;
    pthread_join(Node_Sampler, NULL);
    fprintf(stderr, "[mem-node] host=%s rank=%d stage=run_peak t=%.1f used_gb=%.1f peak_gb=%.1f total_gb=%.1f\n",
            Node_Host, Node_Leader_Rank, now_s() - Node_T0, node_used_kb() / 1e6, Node_Run_Peak_KB / 1e6,
            Node_Total_KB / 1e6);
}

// Per-task alignment records: one line per align_contigs call.
static FILE *Pair_Task_File = NULL;

static void write_pair_task(const PairTaskRecord *r)
{
    fprintf(Pair_Task_File,
            "%d\t%c\t%d\t%d\t%lld\t%.6f\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
            r->tid, r->comp ? 'C' : 'N', r->anchor, r->partner,
            (long long) r->nseeds, r->seconds, (long long) r->nhits,
            (long long) r->nlass, (long long) r->nlive, (long long) r->nlcov,
            (long long) r->ndiag, (long long) r->maxdiag,
            (long long) r->alen, (long long) r->blen);
}

static double now_s(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

// Per-rank scratch directory for alignment files (.las, .1aln). Defaults to
// /tmp, which is memory-backed (tmpfs) on Perlmutter compute nodes; set
// PGA_SCRATCH_DIR (e.g. a $SCRATCH subdirectory) when those files would not
// fit in node memory alongside the process.
static char *make_temp_dir_for_rank(int rank)
{
    char tmpl[1024];
    const char *base = getenv("PGA_SCRATCH_DIR");
    if (base == NULL || base[0] == '\0') base = "/tmp";
    // Scratch file paths are built into 1024-byte buffers further on; refuse a
    // base long enough to be truncated anywhere rather than truncate silently.
    if (strlen(base) > 512) {
        fprintf(stderr, "rank %d: PGA_SCRATCH_DIR is longer than 512 characters\n", rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    snprintf(tmpl, sizeof(tmpl), "%s/pga-mpi-merge-r%d-XXXXXX", base, rank);
    char *dir = mkdtemp(tmpl);
    if (dir == NULL) { perror("mkdtemp"); MPI_Abort(MPI_COMM_WORLD, 1); }
    return strdup(dir);
}

#define ITEMS_PER_RANK   512    // queue items per rank (item target = fair share / this)
#define COST_CAP         30     // window cost of a band = min(seeds in the band, COST_CAP)
#define BLOCKS_PER_GROUP 64     // band blocks per expected window group of a giant task
#define MAX_BLOCKS       8192   // most band blocks per giant task (the unit of window groups)
#define ALLREDUCE_CHUNK  ((size_t) 1 << 26)   // elements per MPI_Allreduce (counts are int)

// Queue item: a batch of plan tasks [first, last], or one window group of a giant.
typedef struct {
    double  est;
    int64_t first, last;          // plan task range
    int64_t giant, group;         // window groups: giant index and group number; giant < 0 otherwise
    int64_t lo, hi;               // window groups: first band of the windows they own
    int64_t kf0, kf1;             // window groups: blocks fetched (one below, one above)
} QItem;

// Raw alignments of one window group, kept until the giant's clean-up (step 9).
typedef struct { int64_t giant, group, nlas, off, len; } GroupResult;

typedef struct {
    GroupResult *res;
    int64_t      n, cap;
    uint8       *raw;             // the groups' raw alignments, back to back
    int64_t      raw_bytes, raw_cap;
} GroupResults;

// Seeds of one task in one band: per rank, then summed at the task's owner rank.
typedef struct { int64_t task, band, count; } BandRec;

typedef struct { BandRec *rec; int64_t n, cap; } BandRecs;

// Giant tasks cut into band blocks (step 6). Everything but block_start is the same on
// every rank.
typedef struct {
    int64_t  ngiants, nblocks_total;
    int64_t *task;                // [ngiants] plan task of giant g
    int64_t *band_min;            // [ngiants] lowest band of giant g over all ranks
    int64_t *block_bands;         // [ngiants] bands per block
    int64_t *nblocks;             // [ngiants] blocks of giant g
    int64_t *block0;              // [ngiants] giant g's first block in block_cost
    int64_t *block_start;         // this rank's seed offset of each block within its piece
                                  // of the giant: nblocks+1 entries per giant (the last is
                                  // the piece length), giant g's at block0[g] + g
    double  *block_cost;          // [nblocks_total] window cost per block, all ranks
} Giants;

static int cmp_int64(const void *a, const void *b)
{
    int64_t x = *(const int64_t *) a, y = *(const int64_t *) b;
    return (x > y) - (x < y);
}

static int cmp_qitem_est(const void *a, const void *b)
{
    const QItem *x = a, *y = b;
    if (x->est > y->est) return -1;
    if (x->est < y->est) return 1;
    if (x->giant != y->giant) return (x->giant > y->giant) - (x->giant < y->giant);
    return (x->group > y->group) - (x->group < y->group);
}

static int cmp_group_result(const void *a, const void *b)
{
    const GroupResult *x = a, *y = b;
    if (x->giant != y->giant) return (x->giant > y->giant) - (x->giant < y->giant);
    return (x->group > y->group) - (x->group < y->group);
}

// Sum n elements over all ranks, in chunks (MPI counts are int). Collective.
static void allreduce_sum_chunked(const void *in, void *out, size_t n, MPI_Datatype type,
                                  size_t elem_bytes)
{
    for (size_t off = 0; off < n; off += ALLREDUCE_CHUNK) {
        int len = (int) (n - off < ALLREDUCE_CHUNK ? n - off : ALLREDUCE_CHUNK);
        MPI_Allreduce((const char *) in + off * elem_bytes, (char *) out + off * elem_bytes,
                      len, type, MPI_SUM, MPI_COMM_WORLD);
    }
}

// Index of a plan task in the [type][anchor][partner] count arrays.
static inline size_t task_count_index(const PlanTask *t)
{
    return ((size_t) t->type * NCONTS + t->anchor) * NCONTS + t->partner;
}

// 1. Sum this rank's per-task seed counts over all ranks; every rank builds the same
//    task list from the sums.
static void build_task_plan(TaskPlan *plan, const int64_t *my_counts, int world_size)
{
    const size_t ncount = 2 * (size_t) NCONTS * (size_t) NCONTS;
    int64_t *global_counts = malloc(ncount * sizeof(int64_t));
    if (global_counts == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    allreduce_sum_chunked(my_counts, global_counts, ncount, MPI_INT64_T, sizeof(int64_t));
    if (task_plan_build(plan, global_counts, NCONTS, world_size, ITEMS_PER_RANK) != 0)
        MPI_Abort(MPI_COMM_WORLD, 1);
    free(global_counts);
}

static inline void band_recs_push(BandRecs *r, int64_t task, int64_t band, int64_t count)
{
    if (r->n >= r->cap) {
        r->cap *= 2;
        r->rec = realloc(r->rec, r->cap * sizeof(BandRec));
        if (r->rec == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    }
    r->rec[r->n].task = task;  r->rec[r->n].band = band;  r->rec[r->n].count = count;
    r->n++;
}

// This rank's seeds per (task, band), in (task, band) order: a band histogram per task
// when its band range is dense, else a sort.
static BandRecs count_my_band_records(const TaskPlan *plan, const uint8 *my_seeds,
                                      const int64_t *task_seed_off, const int64_t *task_seed_cnt,
                                      int seed_bytes)
{
    int64_t max_task_seeds = 0;
    for (int64_t t = 0; t < plan->ntasks; t++)
        if (task_seed_cnt[t] > max_task_seeds) max_task_seeds = task_seed_cnt[t];
    int64_t *bands = malloc((max_task_seeds > 0 ? max_task_seeds : 1) * sizeof(int64_t));
    BandRecs r = { malloc(((int64_t) 1 << 20) * sizeof(BandRec)), 0, (int64_t) 1 << 20 };
    if (bands == NULL || r.rec == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    uint32_t *hist = NULL;          // kept zeroed between tasks
    int64_t   hcap = 0;
    for (int64_t t = 0; t < plan->ntasks; t++) {
        if (task_seed_cnt[t] == 0) continue;
        const uint8 *piece = my_seeds + (size_t) task_seed_off[t] * seed_bytes;
        int64_t bmin = INT64_MAX, bmax = INT64_MIN;
        for (int64_t k = 0; k < task_seed_cnt[t]; k++) {
            int64_t b = stageb_seed_band(piece + (size_t) k * seed_bytes);
            bands[k] = b;
            if (b < bmin) bmin = b;
            if (b > bmax) bmax = b;
        }
        int64_t range = bmax - bmin + 1;
        if (range <= 8 * task_seed_cnt[t] + 64) {
            if (range > hcap) {
                free(hist);
                hcap = range;
                hist = calloc((size_t) hcap, sizeof(uint32_t));
                if (hist == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
            }
            for (int64_t k = 0; k < task_seed_cnt[t]; k++) hist[bands[k] - bmin] += 1;
            for (int64_t i = 0; i < range; i++)
                if (hist[i] != 0) {
                    band_recs_push(&r, t, bmin + i, (int64_t) hist[i]);
                    hist[i] = 0;
                }
            continue;
        }
        qsort(bands, (size_t) task_seed_cnt[t], sizeof(int64_t), cmp_int64);
        for (int64_t k = 0; k < task_seed_cnt[t]; ) {
            int64_t e = k;
            while (e < task_seed_cnt[t] && bands[e] == bands[k]) e++;
            band_recs_push(&r, t, bands[k], e - k);
            k = e;
        }
    }
    free(bands); free(hist);
    return r;
}

// Stable counting sort by owner rank (task % ranks): each owner's records stay in
// (task, band) order, so every run the owner receives is sorted.
static void group_by_owner(BandRecs *r, int world_size)
{
    int64_t *start = calloc((size_t) world_size + 1, sizeof(int64_t));
    BandRec *sorted = malloc((r->n > 0 ? r->n : 1) * sizeof(BandRec));
    if (start == NULL || sorted == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t k = 0; k < r->n; k++) start[r->rec[k].task % world_size + 1] += 1;
    for (int i = 0; i < world_size; i++) start[i + 1] += start[i];
    for (int64_t k = 0; k < r->n; k++) sorted[start[r->rec[k].task % world_size]++] = r->rec[k];
    free(start); free(r->rec);
    r->rec = sorted;
}

static inline int band_run_less(const BandRec *in, const int64_t *pos, int a, int b)
{
    const BandRec *x = in + pos[a], *y = in + pos[b];
    return x->task < y->task || (x->task == y->task && x->band < y->band);
}

static inline void band_heap_sift(int *heap, int hn, int c, const BandRec *in, const int64_t *pos)
{
    for (;;) {
        int l = 2 * c + 1, s = c;
        if (l < hn && band_run_less(in, pos, heap[l], heap[s])) s = l;
        if (l + 1 < hn && band_run_less(in, pos, heap[l + 1], heap[s])) s = l + 1;
        if (s == c) break;
        int x = heap[c]; heap[c] = heap[s]; heap[s] = x; c = s;
    }
}

// Owner side: k-way merge of the runs received from every rank (run r holds rbytes[r]
// bytes and starts after the runs of ranks < r) into one (task, band)-ordered array.
static BandRec *merge_owner_runs(BandRec *in, int64_t nin, const int64_t *rbytes, int world_size)
{
    BandRec *merged = malloc((nin > 0 ? nin : 1) * sizeof(BandRec));
    int64_t *pos = malloc(world_size * sizeof(int64_t)), *lim = malloc(world_size * sizeof(int64_t));
    int *heap = malloc(world_size * sizeof(int));
    if (merged == NULL || pos == NULL || lim == NULL || heap == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    int hn = 0;
    int64_t start = 0;
    for (int r = 0; r < world_size; r++) {
        pos[r] = start / (int64_t) sizeof(BandRec);
        lim[r] = pos[r] + rbytes[r] / (int64_t) sizeof(BandRec);
        start += rbytes[r];
        if (pos[r] < lim[r]) heap[hn++] = r;
    }
    for (int i = hn / 2 - 1; i >= 0; i--) band_heap_sift(heap, hn, i, in, pos);
    int64_t nm = 0;
    while (hn > 0) {
        int r = heap[0];
        merged[nm++] = in[pos[r]++];
        if (pos[r] >= lim[r]) heap[0] = heap[--hn];
        band_heap_sift(heap, hn, 0, in, pos);
    }
    free(pos); free(lim); free(heap); free(in);
    return merged;
}

// 5. Window cost of every task = sum over its bands (diagonal strips) of
//  min(seeds in the band, COST_CAP): a band's alignment work saturates once it holds a
//  few dozen seeds (measured on primates14 and human), so seed counts misjudge tasks.
//  A band's seeds are spread over ranks, so each rank counts its own per (task, band),
//  sends the records to the task's owner rank (task % ranks), and the owner adds them up
//  and applies the cap; every rank then gets all costs and builds the plan's items.
//  Returns the owner's summed records ((task, band) order, *nowned of them): step 6 uses
//  them to cut giants by cost. Collective.
static BandRec *compute_window_costs(TaskPlan *plan, const uint8 *my_seeds,
                                     const int64_t *task_seed_off, const int64_t *task_seed_cnt,
                                     int seed_bytes, int world_size, int64_t *nowned, int64_t epoch_budget)
{
    BandRecs r = count_my_band_records(plan, my_seeds, task_seed_off, task_seed_cnt, seed_bytes);
    group_by_owner(&r, world_size);

    // int64 sizes and chunked_alltoallv (one Alltoallv when it fits, else rounds with
    // identical bytes), so no per-call 2 GB limit
    int64_t *sbytes = calloc(world_size, sizeof(int64_t)), *rbytes = calloc(world_size, sizeof(int64_t));
    if (!sbytes || !rbytes) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t k = 0; k < r.n; k++) sbytes[r.rec[k].task % world_size] += (int64_t) sizeof(BandRec);
    xchg_exchange_sizes(sbytes, rbytes, MPI_COMM_WORLD);
    int64_t received = 0;
    for (int i = 0; i < world_size; i++) received += rbytes[i];
    if (epoch_budget && received > 4*epoch_budget + ((int64_t)64<<20)) {
        fprintf(stderr, "epoch owner histogram requires %lld bytes\n", (long long)received);
        MPI_Abort(MPI_COMM_WORLD, 6);
    }
    BandRec *in = malloc((size_t) received + sizeof(BandRec));
    if (in == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    {
        XchgSource xs = { (const uint8_t *) r.rec, NULL, NULL };
        XchgSink   xd = { (uint8_t *) in, NULL, NULL };
        XchgStats  st;
        chunked_alltoallv(sbytes, rbytes, (int) sizeof(BandRec), xchg_round_budget_from_env(),
                          &xs, &xd, MPI_COMM_WORLD, &st);
    }
    free(r.rec); free(sbytes);
    int64_t nin = received / (int64_t) sizeof(BandRec);
    in = merge_owner_runs(in, nin, rbytes, world_size);
    free(rbytes);

    // add up each (task, band) in place and the owned tasks' costs
    double *cost = calloc(plan->ntasks > 0 ? plan->ntasks : 1, sizeof(double));
    double *global_cost = malloc((plan->ntasks > 0 ? plan->ntasks : 1) * sizeof(double));
    if (cost == NULL || global_cost == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    int64_t n = 0;
    for (int64_t k = 0; k < nin; ) {
        int64_t e = k, c = 0;
        while (e < nin && in[e].task == in[k].task && in[e].band == in[k].band) c += in[e++].count;
        in[n].task = in[k].task;  in[n].band = in[k].band;  in[n].count = c;
        n++;
        cost[in[k].task] += (double) (c < COST_CAP ? c : COST_CAP);
        k = e;
    }
    allreduce_sum_chunked(cost, global_cost, (size_t) plan->ntasks, MPI_DOUBLE, sizeof(double));
    free(cost);
    if (epoch_budget) {
        for (int64_t t = 0; t < plan->ntasks; t++)
            if (global_cost[t] != plan->tasks[t].est) {
                fprintf(stderr, "epoch band cost disagrees with factor pass at task %lld\n",(long long)t);
                MPI_Abort(MPI_COMM_WORLD, 6);
            }
    } else task_plan_set_costs(plan, global_cost);
    free(global_cost);
    *nowned = n;
    return in;
}

// 6. Every giant task becomes window groups.
//  - ranks agree on each giant's band range (min/max over all ranks' seeds);
//  - the range is cut into nblocks[g] blocks of block_bands[g] bands: BLOCKS_PER_GROUP per
//    expected group (cost / target, rounded up), at least BLOCKS_PER_GROUP, at most
//    MAX_BLOCKS, so the bookkeeping grows with the work, not with ranks x MAX_BLOCKS; the
//    owners' band records give each block's cost, summed over ranks;
//  - each rank sorts its local piece of the giant by block (counting sort, in place in the
//    seed window), so any run of blocks is one contiguous range per rank.
//  Collective.
static void split_giants(const TaskPlan *plan, uint8 *my_seeds, const int64_t *task_seed_off,
                         const int64_t *task_seed_cnt, int seed_bytes,
                         const BandRec *owned_bands, int64_t nowned, Giants *gi)
{
    int64_t ng = 0;
    for (int64_t i = 0; i < plan->nitems; i++)
        if (plan->items[i].kind == PLAN_GIANT) ng++;
    size_t gsz = (size_t) (ng > 0 ? ng : 1) * sizeof(int64_t);
    gi->ngiants     = ng;
    gi->task        = malloc(gsz);
    gi->band_min    = malloc(gsz);
    gi->block_bands = malloc(gsz);
    gi->nblocks     = malloc(gsz);
    gi->block0      = malloc(gsz);
    if (!gi->task || !gi->band_min || !gi->block_bands || !gi->nblocks || !gi->block0)
        MPI_Abort(MPI_COMM_WORLD, 1);
    int64_t g = 0;
    for (int64_t i = 0; i < plan->nitems; i++)
        if (plan->items[i].kind == PLAN_GIANT) gi->task[g++] = plan->items[i].first;
    gi->nblocks_total = 0;
    for (g = 0; g < ng; g++) {
        double groups = plan->target > 0 ? plan->tasks[gi->task[g]].est / plan->target : 1.0;
        double want = BLOCKS_PER_GROUP * (groups < 1.0 ? 1.0 : groups + 1.0);
        gi->nblocks[g] = want >= MAX_BLOCKS ? MAX_BLOCKS : (int64_t) want;
        if (gi->nblocks[g] < BLOCKS_PER_GROUP) gi->nblocks[g] = BLOCKS_PER_GROUP;
        gi->block0[g] = gi->nblocks_total;
        gi->nblocks_total += gi->nblocks[g];
    }
    int64_t nbt = gi->nblocks_total;
    gi->block_start = malloc((size_t) (nbt + ng + 1) * sizeof(int64_t));
    gi->block_cost  = malloc((size_t) (nbt > 0 ? nbt : 1) * sizeof(double));
    if (!gi->block_start || !gi->block_cost) MPI_Abort(MPI_COMM_WORLD, 1);

    // band range of each giant over all ranks
    int64_t *my_band_min = malloc(gsz), *my_band_max = malloc(gsz), *band_max = malloc(gsz);
    int64_t *my_block_hist = calloc((size_t) (nbt > 0 ? nbt : 1), sizeof(int64_t));
    if (!my_band_min || !my_band_max || !band_max || !my_block_hist) MPI_Abort(MPI_COMM_WORLD, 1);
    int64_t max_piece = 0;
    for (g = 0; g < ng; g++) {
        int64_t t = gi->task[g];
        my_band_min[g] = INT64_MAX; my_band_max[g] = INT64_MIN;
        for (int64_t k = 0; k < task_seed_cnt[t]; k++) {
            int64_t b = stageb_seed_band(my_seeds + (size_t) (task_seed_off[t] + k) * seed_bytes);
            if (b < my_band_min[g]) my_band_min[g] = b;
            if (b > my_band_max[g]) my_band_max[g] = b;
        }
        if (task_seed_cnt[t] > max_piece) max_piece = task_seed_cnt[t];
    }
    MPI_Allreduce(my_band_min, gi->band_min, (int) ng, MPI_INT64_T, MPI_MIN, MPI_COMM_WORLD);
    MPI_Allreduce(my_band_max, band_max,     (int) ng, MPI_INT64_T, MPI_MAX, MPI_COMM_WORLD);
    for (g = 0; g < ng; g++) {
        int64_t range = band_max[g] >= gi->band_min[g] ? band_max[g] - gi->band_min[g] + 1 : 1;
        gi->block_bands[g] = (range + gi->nblocks[g] - 1) / gi->nblocks[g];
        int64_t t = gi->task[g];
        for (int64_t k = 0; k < task_seed_cnt[t]; k++) {
            int64_t b = stageb_seed_band(my_seeds + (size_t) (task_seed_off[t] + k) * seed_bytes);
            my_block_hist[gi->block0[g] + (b - gi->band_min[g]) / gi->block_bands[g]] += 1;
        }
    }

    // local counting sort of each giant piece by block
    uint8 *tmp = malloc((size_t) max_piece * seed_bytes + 1);
    if (tmp == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    for (g = 0; g < ng; g++) {
        int64_t t = gi->task[g];
        int64_t *bo = gi->block_start + gi->block0[g] + g, *cur = my_block_hist + gi->block0[g];
        bo[0] = 0;
        for (int64_t k = 0; k < gi->nblocks[g]; k++) bo[k+1] = bo[k] + cur[k];
        for (int64_t k = 0; k < gi->nblocks[g]; k++) cur[k] = bo[k];    // histogram -> cursors
        uint8 *piece = my_seeds + (size_t) task_seed_off[t] * seed_bytes;
        for (int64_t k = 0; k < task_seed_cnt[t]; k++) {
            int64_t b = stageb_seed_band(piece + (size_t) k * seed_bytes);
            int64_t blk = (b - gi->band_min[g]) / gi->block_bands[g];
            memcpy(tmp + (size_t) (cur[blk]++) * seed_bytes, piece + (size_t) k * seed_bytes, seed_bytes);
        }
        memcpy(piece, tmp, (size_t) task_seed_cnt[t] * seed_bytes);
    }
    free(tmp); free(my_block_hist); free(my_band_min); free(my_band_max); free(band_max);

    // per-block cost of each giant, from the owners' band records, summed over ranks
    int64_t *task_giant = malloc((plan->ntasks > 0 ? plan->ntasks : 1) * sizeof(int64_t));
    double *my_block_cost = calloc((size_t) (nbt > 0 ? nbt : 1), sizeof(double));
    if (!task_giant || !my_block_cost) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t t = 0; t < plan->ntasks; t++) task_giant[t] = -1;
    for (g = 0; g < ng; g++) task_giant[gi->task[g]] = g;
    for (int64_t k = 0; k < nowned; k++) {
        int64_t gg = task_giant[owned_bands[k].task];
        if (gg < 0) continue;
        int64_t blk = (owned_bands[k].band - gi->band_min[gg]) / gi->block_bands[gg];
        my_block_cost[gi->block0[gg] + blk] +=
            (double) (owned_bands[k].count < COST_CAP ? owned_bands[k].count : COST_CAP);
    }
    allreduce_sum_chunked(my_block_cost, gi->block_cost, (size_t) nbt, MPI_DOUBLE, sizeof(double));
    free(my_block_cost); free(task_giant);
}

static void giants_free(Giants *gi)
{
    free(gi->task); free(gi->band_min); free(gi->block_bands); free(gi->nblocks);
    free(gi->block0); free(gi->block_start); free(gi->block_cost);
    memset(gi, 0, sizeof(*gi));
}

static QItem *queue_push(QItem **queue, int64_t *n, int64_t *cap)
{
    if (*n >= *cap) {
        *cap *= 2;
        *queue = realloc(*queue, *cap * sizeof(QItem));
        if (*queue == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    }
    return *queue + (*n)++;
}

// The queue: window groups of giants first (biggest first), then the batches in plan
// order (biggest first). Blocks are grouped into window groups of about plan->target
// cost; a group owns the windows whose first band is in [lo, hi] and also fetches the
// block below and the block above, so its edge windows see the same neighbouring bands
// as in the whole task. Identical on every rank.
static QItem *build_queue(const TaskPlan *plan, const Giants *gi, int64_t *nqueue, int64_t *ngroups)
{
    int64_t cap = plan->nitems + 1, n = 0;
    QItem *queue = malloc(cap * sizeof(QItem));
    if (queue == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    *ngroups = 0;
    for (int64_t g = 0; g < gi->ngiants; g++) {
        double acc = 0;
        int64_t k0 = 0, grp = 0;
        for (int64_t k = 0; k < gi->nblocks[g]; k++) {
            acc += gi->block_cost[gi->block0[g] + k];
            if ((acc >= plan->target || k == gi->nblocks[g] - 1) && acc > 0) {
                QItem *x = queue_push(&queue, &n, &cap);
                x->est = acc;
                x->first = x->last = gi->task[g];
                x->giant = g;  x->group = grp++;
                x->lo = gi->band_min[g] + k0 * gi->block_bands[g];
                x->hi = gi->band_min[g] + (k + 1) * gi->block_bands[g] - 1;
                x->kf0 = k0 > 0 ? k0 - 1 : 0;
                x->kf1 = k + 1 < gi->nblocks[g] ? k + 1 : gi->nblocks[g] - 1;
                (*ngroups)++;
                acc = 0;  k0 = k + 1;
            } else if (acc == 0)
                k0 = k + 1;
        }
    }
    qsort(queue, (size_t) n, sizeof(QItem), cmp_qitem_est);
    for (int64_t i = 0; i < plan->nitems; i++) {
        if (plan->items[i].kind == PLAN_GIANT) continue;
        QItem *x = queue_push(&queue, &n, &cap);
        x->est = plan->items[i].est;
        x->first = plan->items[i].first;  x->last = plan->items[i].last;
        x->giant = -1;  x->group = 0;  x->lo = x->hi = 0;  x->kf0 = x->kf1 = 0;
    }
    *nqueue = n;
    return queue;
}

// Keep the raw alignments a window group just left in Group_Raw.
static void keep_group_result(GroupResults *gr, int64_t giant, int64_t group)
{
    if (gr->n >= gr->cap) {
        gr->cap = gr->cap ? 2 * gr->cap : 64;
        gr->res = realloc(gr->res, gr->cap * sizeof(GroupResult));
        if (gr->res == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (gr->raw_bytes + Group_Raw_Len > gr->raw_cap) {
        gr->raw_cap = 2 * (gr->raw_bytes + Group_Raw_Len) + 1024;
        gr->raw = realloc(gr->raw, gr->raw_cap);
        if (gr->raw == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (Group_Raw_Len) memcpy(gr->raw + gr->raw_bytes, Group_Raw, Group_Raw_Len);
    gr->res[gr->n].giant = giant;
    gr->res[gr->n].group = group;
    gr->res[gr->n].nlas  = Group_Raw_Nlas;
    gr->res[gr->n].off   = gr->raw_bytes;
    gr->res[gr->n].len   = Group_Raw_Len;
    gr->raw_bytes += Group_Raw_Len;  gr->n++;
}

// 9. Clean-up: each giant's raw group results go to rank (giant % ranks), which joins
//    them in group (band) order and runs FastGA's step 6 once over the whole giant.
//    Collective.
static double cleanup_thread_seconds(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts)) return -1;
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}

static void cleanup_giants(const GroupResults *gr, int world_size, int rank,
                           int64_t first_task, int profile)
{
    double start = profile ? now_s() : 0;
    double pack_cpu = profile ? cleanup_thread_seconds() : 0;
    // int64 sizes and chunked_alltoallv (one Alltoallv when it fits, else rounds with
    // identical bytes), so no per-call 2 GB limit. Each record: 4 int64 header + raw bytes.
    int64_t *scount = calloc(world_size, sizeof(int64_t)), *sdisp = calloc(world_size, sizeof(int64_t));
    int64_t *rcount = calloc(world_size, sizeof(int64_t)), *spos = calloc(world_size, sizeof(int64_t));
    if (!scount || !sdisp || !rcount || !spos) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t k = 0; k < gr->n; k++)
        scount[gr->res[k].giant % world_size] += (int64_t) (4 * sizeof(int64_t)) + gr->res[k].len;
    int64_t stot = 0;
    for (int r = 0; r < world_size; r++) { sdisp[r] = stot; stot += scount[r]; }
    uint8 *sbuf = malloc((size_t) stot + 1);
    if (!sbuf) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t k = 0; k < gr->n; k++) {
        int d = (int) (gr->res[k].giant % world_size);
        int64_t hdr[4] = { gr->res[k].giant, gr->res[k].group, gr->res[k].nlas, gr->res[k].len };
        uint8 *dst = sbuf + sdisp[d] + spos[d];
        memcpy(dst, hdr, sizeof(hdr));
        if (gr->res[k].len) memcpy(dst + sizeof(hdr), gr->raw + gr->res[k].off, gr->res[k].len);
        spos[d] += (int64_t) sizeof(hdr) + gr->res[k].len;
    }
    double packed = profile ? now_s() : 0;
    if (profile) pack_cpu = cleanup_thread_seconds() - pack_cpu;
    xchg_exchange_sizes(scount, rcount, MPI_COMM_WORLD);
    double sized = profile ? now_s() : 0;
    int64_t rtot = 0;
    for (int r = 0; r < world_size; r++) rtot += rcount[r];
    uint8 *rbuf = malloc((size_t) rtot + 1);
    if (rbuf == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    {
        XchgSource xs = { sbuf, NULL, NULL };
        XchgSink   xd = { rbuf, NULL, NULL };
        XchgStats  st;
        chunked_alltoallv(scount, rcount, 1, xchg_round_budget_from_env(),
                          &xs, &xd, MPI_COMM_WORLD, &st);
    }
    double received = profile ? now_s() : 0;
    double local_cpu = profile ? cleanup_thread_seconds() : 0;
    // unpack, order by (giant, group), join each giant's groups and clean up
    int64_t nin = 0, capin = 64;
    GroupResult *in = malloc(capin * sizeof(GroupResult));
    if (in == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t pos = 0; pos < rtot; ) {
        int64_t hdr[4];
        memcpy(hdr, rbuf + pos, sizeof(hdr));
        if (nin >= capin) {
            capin *= 2;
            in = realloc(in, capin * sizeof(GroupResult));
            if (in == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
        }
        in[nin].giant = hdr[0];  in[nin].group = hdr[1];  in[nin].nlas = hdr[2];
        in[nin].len = hdr[3];    in[nin].off = pos + (int64_t) sizeof(hdr);
        nin++;
        pos += (int64_t) sizeof(hdr) + hdr[3];
    }
    qsort(in, (size_t) nin, sizeof(GroupResult), cmp_group_result);
    uint8 *joined = NULL;
    int64_t jcap = 0;
    for (int64_t a = 0; a < nin; ) {
        int64_t b = a, len = 0, nl = 0;
        while (b < nin && in[b].giant == in[a].giant) { len += in[b].len; nl += in[b].nlas; b++; }
        if (len + 1 > jcap) { jcap = len + 1; free(joined); joined = malloc(jcap); }
        if (joined == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
        int64_t p = 0;
        for (int64_t c = a; c < b; c++) { memcpy(joined + p, rbuf + in[c].off, in[c].len); p += in[c].len; }
        stageb_cleanup(joined, len, nl);
        a = b;
    }
    if (profile) {
        local_cpu = cleanup_thread_seconds() - local_cpu;
        fprintf(stderr, "[cleanup-profile] rank=%d first_task=%lld pack_s=%.6f size_exchange_s=%.6f "
                        "payload_exchange_s=%.6f local_s=%.6f pack_cpu_s=%.6f local_cpu_s=%.6f "
                        "group_raw_capacity=%lld group_raw_used=%lld send_bytes=%lld recv_bytes=%lld joined_capacity=%lld\n",
                rank, (long long)first_task, packed-start, sized-packed, received-sized,
                now_s()-received, pack_cpu, local_cpu, (long long)gr->raw_cap, (long long)gr->raw_bytes,
                (long long)stot, (long long)rtot, (long long)jcap);
    }
    free(joined); free(in); free(rbuf); free(sbuf); free(spos);
    free(scount); free(sdisp); free(rcount);
}

// ---------------------------------------------------------------------------
// The alignment stage. Called after the counting merge pass, which left this rank's
// seeds per task in Task_Seed_Counts.
//   1. task list from the counts summed over all ranks (build_task_plan)
//   2. this rank's seeds laid out in task order, in memory from MPI_Win_allocate
//   3. fill pass: the merge writes every seed straight into place
//   4. node-shared genome (and reverse complement, unless PGA_SHARED_RC=0)
//   5. window cost of every task, and the plan's items (compute_window_costs)
//   6. giants cut into window groups; the queue (split_giants, build_queue)
//   7. this rank's block of every queue item, in a window
//   8. dynamic queue: a shared counter on rank 0; a free rank claims the next item
//      (biggest first), reads its seeds from every rank with MPI_Get and aligns them
//   9. each giant's clean-up at rank giant % ranks (cleanup_giants)
//  10. la_sort + la_merge
// ---------------------------------------------------------------------------
typedef struct {
    const SeedOccurrences *occ;
    KmerStreamAdapter *adapter;
    PayloadLayout *layout;
    SeedFactors *factors;       // NULL selects the native adaptamer merge
    int64 genome_bases;
    SeedRow *rows;              // bounded mode only, stable within each anchor
    size_t *offsets;
    uint8_t *depth;
} SeedProvider;

static void provider_full_pass(SeedProvider *provider, int64_t *counts, uint8_t *output)
{
    if (provider->factors)
        seed_product(provider->factors, provider->occ, counts, output);
    else
        self_adaptamer_merge(provider->adapter, provider->layout, provider->genome_bases);
}

static void provider_prepare_epochs(SeedProvider *provider, int rank)
{
    double started = now_s();
    provider->offsets = calloc((size_t)NCONTS + 1, sizeof(*provider->offsets));
    if (!provider->offsets) MPI_Abort(MPI_COMM_WORLD, 6);
    if (provider->factors) {
        free(provider->adapter->cumulative_count_by_prefix);
        provider->adapter->cumulative_count_by_prefix = NULL;
        provider->rows = seed_anchor_rows(provider->factors, provider->occ, provider->offsets);
        provider->depth = provider->factors->length;
        provider->factors->length = NULL;  // the row view already has the selected interval
        seed_factors_free(provider->factors);
    } else {
        size_t n = provider->occ->n;
        provider->depth = calloc(n ? n : 1, sizeof(*provider->depth));
        if (!provider->depth) MPI_Abort(MPI_COMM_WORLD, 6);
        provider->rows = native_seed_rows(provider->adapter, provider->layout,
                                          provider->offsets, provider->depth);
        free(provider->adapter->cumulative_count_by_prefix);
        provider->adapter->cumulative_count_by_prefix = NULL;
    }
    if (!provider->rows) MPI_Abort(MPI_COMM_WORLD, 6);
    fprintf(stderr, "[seed-index] rank=%d rows=%zu depth_bytes=%zu row_bytes=%zu build_s=%.6f\n",
            rank, provider->offsets[NCONTS], provider->occ->n,
            provider->offsets[NCONTS] * sizeof(*provider->rows), now_s() - started);
}

static void provider_release(SeedProvider *provider)
{
    if (provider->factors) seed_factors_free(provider->factors);
    free(provider->rows);
    free(provider->offsets);
    free(provider->depth);
    free_kmer_adapter(provider->adapter, provider->layout);
}

typedef struct {
    TaskPlan plan;              // borrowed slice of the globally costed plan
    int64_t first_task, budget;
    const int64_t *counts;
    const int32_t *index;
    int first, last;
} SeedEpoch;

typedef struct {
    MPI_Win win;
    MPI_Comm comm;
    int64 *offsets;
} SharedGenome;

static void align_with_queue(SeedProvider *provider, GDB *gdb,
                             int my_rank, int world_size, SeedEpoch *epoch, SharedGenome *genome)
{
    const int seed_bytes = 1 + A_PAYLOAD_BYTES + B_PAYLOAD_BYTES;
    const char *rc_env = getenv("PGA_SHARED_RC");
    const int shared_rc = !(rc_env != NULL && strcmp(rc_env, "0") == 0);
    double t0 = now_s();

    int64_t *my_counts = Task_Seed_Counts;          // from the counting pass
    Task_Seed_Counts = NULL;

    // 1. task list
    TaskPlan plan;
    if (epoch) plan = epoch->plan;
    else build_task_plan(&plan, my_counts, world_size);
    double t_plan = now_s() - t0;
    node_mem_mark("plan");

    // 2. this rank's layout in task order; my_counts[] becomes the fill cursors
    t0 = now_s();
    int64_t *task_seed_off = malloc((plan.ntasks > 0 ? plan.ntasks : 1) * sizeof(int64_t));
    int64_t *task_seed_cnt = malloc((plan.ntasks > 0 ? plan.ntasks : 1) * sizeof(int64_t));
    if (task_seed_off == NULL || task_seed_cnt == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    int64_t my_nseeds = 0;
    for (int64_t t = 0; t < plan.ntasks; t++) {
        size_t ix = task_count_index(&plan.tasks[t]);
        task_seed_cnt[t] = epoch ? epoch->counts[ix] : my_counts[ix];
        task_seed_off[t] = my_nseeds;
        if (!epoch) my_counts[ix] = my_nseeds;
        my_nseeds += task_seed_cnt[t];
    }
    // Seed storage, allocated by MPI with the window: the form MPI can serve without the
    // target's help.
    uint8 *my_seeds = NULL;
    MPI_Win seed_win = MPI_WIN_NULL;
    const char *directory = getenv("PGA_SEED_FILE_DIR");
    int file_mode = directory && directory[0];
    MPI_Bcast(&file_mode, 1, MPI_INT, ROOT, MPI_COMM_WORLD);
    SeedSpool spool = {.fd = -1};
    uint8 empty_region = 0;  // a valid base for zero-length local giant pieces
    int64_t item_limit = 0;
    if (epoch && (file_mode || my_nseeds > epoch->budget / seed_bytes)) MPI_Abort(MPI_COMM_WORLD, 6);
    if (file_mode || epoch) {
        if (epoch) item_limit = ((int64_t)256<<20);
        if (my_rank == ROOT && getenv("PGA_SEED_ITEM_BYTES")) {
            char *end;
            const char *limit = getenv("PGA_SEED_ITEM_BYTES");
            errno = 0;
            item_limit = strtoll(limit, &end, 10);
            if (errno || end == limit || *end || item_limit <= 0) {
                fprintf(stderr, "PGA_SEED_ITEM_BYTES must be a positive byte count\n");
                MPI_Abort(MPI_COMM_WORLD, 6);
            }
        }
        MPI_Bcast(&item_limit, 1, MPI_INT64_T, ROOT, MPI_COMM_WORLD);
    }
    if (file_mode) {
        if (my_nseeds > INT64_MAX / seed_bytes) MPI_Abort(MPI_COMM_WORLD, 6);
        spool = seed_spool_open(directory, my_nseeds * seed_bytes, my_rank, world_size);
        my_seeds = my_nseeds ? spool.mapping : &empty_region;
    } else if (MPI_Win_allocate((MPI_Aint) my_nseeds * seed_bytes + (epoch && !my_nseeds), 1, MPI_INFO_NULL,
                                MPI_COMM_WORLD, &my_seeds, &seed_win) != MPI_SUCCESS) {
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    if (my_seeds == NULL && my_nseeds > 0) {
        fprintf(stderr, "[rank %d] cannot allocate %lld seed bytes\n",
                my_rank, (long long) my_nseeds * seed_bytes);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    // 3. fill pass: the merge writes every seed straight into place
    Seed_Fill_Cursor = (int64 *) my_counts;        // int64_t and int64 are both 64-bit
    Seed_Fill_Base   = my_seeds;
    double fill_start = now_s();
    if (epoch) {
        int64_t n = plan.ntasks;
        int64_t *cursor = malloc((n+1)*sizeof(*cursor)), *end = malloc((n+1)*sizeof(*end));
        if (!cursor || !end) MPI_Abort(MPI_COMM_WORLD, 6);
        for (int64_t t=0; t<n; t++) {
            cursor[t] = task_seed_off[t];
            end[t] = cursor[t]+task_seed_cnt[t];
        }
        SeedRange range = {epoch->index, epoch->first_task, epoch->first_task+n, end, 0};
        if (n) {
            size_t lo = provider->offsets[plan.tasks[0].anchor];
            size_t hi = provider->offsets[plan.tasks[n-1].anchor+1];
            seed_fill_rows(provider->depth, provider->occ, provider->rows+lo, hi-lo,
                           &range, cursor, my_seeds);
        }
        if (range.failed || memcmp(cursor,end,n*sizeof(*end))) MPI_Abort(MPI_COMM_WORLD, 6);
        free(end); free(cursor);
    } else {
        provider_full_pass(provider, my_counts, my_seeds);
    }
    double fill_seconds = now_s() - fill_start;
    fprintf(stderr, "[seed-fill] rank=%d fill_s=%.6f tasks=%lld seeds=%lld\n",
            my_rank, fill_seconds, (long long)plan.ntasks, (long long)my_nseeds);
    Seed_Fill_Base   = NULL;
    Seed_Fill_Cursor = NULL;
    for (int64_t t = 0; !epoch && t < plan.ntasks; t++) {
        size_t ix = task_count_index(&plan.tasks[t]);
        if (my_counts[ix] != task_seed_off[t] + task_seed_cnt[t]) {
            fprintf(stderr, "[rank %d] fill pass wrote %lld seeds for task %lld, counted %lld\n",
                    my_rank, (long long) (my_counts[ix] - task_seed_off[t]), (long long) t,
                    (long long) task_seed_cnt[t]);
            MPI_Abort(MPI_COMM_WORLD, 5);
        }
    }
    free(my_counts);
    if (!epoch) provider_release(provider);
    // Later epochs are inside the same alignment stage. Resetting VmHWM here
    // would erase the preceding epoch's worker peak.
    if (!epoch || epoch->first) mem_stage_end(MEM_MERGE);
    double t_fill = now_s() - t0;
    node_mem_mark("fill");

    // 4. Node-shared unpacked genome: the ranks of each node unpack every contig once into
    //  one MPI shared-memory block (each rank unpacks a share of the contigs with Get_Contig
    //  and copies the result verbatim); alignment reads sequences from it. With shared_rc, a
    //  second copy holds every contig complemented, for opposite-strand tasks (doubles the
    //  block; saves copying and complementing contig A per piece).
    t0 = now_s();
    MPI_Comm node_comm;
    MPI_Win  seq_win;
    int64   *seq_off;
    int64    seq_total = 0;
    if (!epoch || epoch->first) {
        int nrank, nsize;
        MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, my_rank, MPI_INFO_NULL, &node_comm);
        MPI_Comm_rank(node_comm, &nrank);
        MPI_Comm_size(node_comm, &nsize);
        seq_off = malloc((gdb->ncontig > 0 ? gdb->ncontig : 1) * sizeof(int64));
        if (seq_off == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
        for (int i = 0; i < gdb->ncontig; i++) {          // [4][bases][4 + 3 trailing][pad]
            seq_off[i] = seq_total + 1;
            seq_total += (int64) gdb->contigs[i].clen + 8;
        }
        int64 alloc = shared_rc ? 2 * seq_total : seq_total;
        char *base = NULL;
        if (MPI_Win_allocate_shared(nrank == 0 ? (MPI_Aint) alloc : 0, 1, MPI_INFO_NULL, node_comm,
                                    &base, &seq_win) != MPI_SUCCESS)
            MPI_Abort(MPI_COMM_WORLD, 1);
        MPI_Aint qsize; int qdisp;
        MPI_Win_shared_query(seq_win, 0, &qsize, &qdisp, &base);
        MPI_Win_lock_all(MPI_MODE_NOCHECK, seq_win);
        char *tmp = New_Contig_Buffer(gdb);
        if (tmp == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
        for (int i = nrank; i < gdb->ncontig; i += nsize) {
            int64 clen = gdb->contigs[i].clen;
            if (Get_Contig(gdb, i, NUMERIC, tmp) == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
            memcpy(base + seq_off[i] - 1, tmp - 1, (size_t) clen + 5);
            if (shared_rc) {       // the same bytes a per-piece copy + Complement_Seq makes
                memcpy(base + seq_total + seq_off[i] - 1, tmp - 1, (size_t) clen + 5);
                Complement_Seq(base + seq_total + seq_off[i], (int) clen);
            }
        }
        free(tmp - 1);
        // every rank's plain stores visible before any rank on the node reads
        MPI_Win_sync(seq_win);
        MPI_Barrier(node_comm);
        MPI_Win_sync(seq_win);
        *genome = (SharedGenome){seq_win, node_comm, seq_off};
        Shared_Seq = base;
        Shared_Off = seq_off;
        Shared_RC  = shared_rc ? base + seq_total : NULL;
        if (my_rank == ROOT)
            fprintf(stderr, "[align] shared genome: %.2f GB per node%s, %d ranks per node, %.2f s\n",
                    alloc / 1e9, shared_rc ? " (incl. reverse complement)" : "", nsize,
                    now_s() - t0);
    }
    double t_shared = now_s() - t0;
    node_mem_mark("shared_genome");

    // 5. window costs and items
    t0 = now_s();
    int64_t nowned = 0;
    BandRec *owned_bands = compute_window_costs(&plan, my_seeds, task_seed_off, task_seed_cnt,
                                                seed_bytes, world_size, &nowned, epoch ? epoch->budget : 0);
    double t_cost = now_s() - t0;
    node_mem_mark("window_cost");
    if (my_rank == ROOT && !epoch) {
        fprintf(stderr, "[align] window cost (sum over bands of min(seeds, %d)): %.2f s\n",
                COST_CAP, t_cost);
        task_plan_print(&plan);
    }

    // 6. giants -> window groups; the queue
    t0 = now_s();
    Giants giants;
    split_giants(&plan, my_seeds, task_seed_off, task_seed_cnt, seed_bytes, owned_bands, nowned,
                 &giants);
    free(owned_bands);
    int64_t nqueue, ngroups;
    QItem *queue = build_queue(&plan, &giants, &nqueue, &ngroups);
    double t_split = now_s() - t0;
    node_mem_mark("split");
    if (my_rank == ROOT)
        fprintf(stderr, "[align] giants=%lld blocks=%lld (%.1f MB per array) window_groups=%lld "
                        "queue_items=%lld (%.2f s)\n",
                (long long) giants.ngiants, (long long) giants.nblocks_total,
                giants.nblocks_total * 8 / 1e6, (long long) ngroups, (long long) nqueue, t_split);

    // 7. this rank's block (start, length in bytes) for every queue item, in a one-sided
    //    window: a rank that claims item i reads entry i from every rank (16 bytes each).
    //    (Each rank holds only its own entries, not a ranks x items table.)
    t0 = now_s();
    int64_t *my_item_entries = NULL;
    MPI_Win item_win;
    if (MPI_Win_allocate((MPI_Aint) (nqueue > 0 ? nqueue : 1) * 2 * (MPI_Aint) sizeof(int64_t), sizeof(int64_t),
                         MPI_INFO_NULL, MPI_COMM_WORLD, &my_item_entries, &item_win) != MPI_SUCCESS || my_item_entries == NULL)
        MPI_Abort(MPI_COMM_WORLD, 1);
    int64_t *item_entries = malloc(2 * (size_t) world_size * sizeof(int64_t));   // item i's entries, all ranks
    if (item_entries == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
    for (int64_t i = 0; i < nqueue; i++) {
        if (queue[i].giant < 0) {
            int64_t f = queue[i].first, l = queue[i].last;
            my_item_entries[2*i]   = task_seed_off[f] * seed_bytes;
            my_item_entries[2*i+1] = (task_seed_off[l] + task_seed_cnt[l] - task_seed_off[f]) * seed_bytes;
        } else {
            const int64_t *bo = giants.block_start + giants.block0[queue[i].giant] + queue[i].giant;
            my_item_entries[2*i]   = (task_seed_off[queue[i].first] + bo[queue[i].kf0]) * seed_bytes;
            my_item_entries[2*i+1] = (bo[queue[i].kf1 + 1] - bo[queue[i].kf0]) * seed_bytes;
        }
    }
    // Test-only exact range catalog. Normalize away epoch and file base offsets.
    if (getenv("PGA_TRACE_QUEUE_RANGES") && !strcmp(getenv("PGA_TRACE_QUEUE_RANGES"),"1")) {
        char path[64];
        snprintf(path,sizeof(path),"queue-ranges.rank%d.tsv",my_rank);
        FILE *trace=fopen(path,epoch && !epoch->first ? "a" : "w");
        if (!trace) MPI_Abort(MPI_COMM_WORLD,6);
        for (int64_t i=0; i<nqueue; i++) {
            const QItem *q=queue+i;
            const int64_t base=epoch ? epoch->first_task : 0;
            fprintf(trace,"%lld\t%lld\t%d\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
                    (long long)(base+q->first),(long long)(base+q->last),q->giant>=0,
                    (long long)q->group,(long long)q->lo,(long long)q->hi,
                    (long long)q->kf0,(long long)q->kf1,
                    (long long)(my_item_entries[2*i]-task_seed_off[q->first]*seed_bytes),
                    (long long)my_item_entries[2*i+1]);
        }
        if (ferror(trace) || fclose(trace)) MPI_Abort(MPI_COMM_WORLD,6);
    }
    if (file_mode) {
        for (int64_t i = 0; i < nqueue; i++) my_item_entries[2*i] += spool.base;
    }
    free(task_seed_off); free(task_seed_cnt);
    giants_free(&giants);

    // The fill and the entries above were written with plain stores: Win_sync makes them
    // visible to RMA, and the barrier makes sure every rank is done before anyone reads.
    long before, after, hwm;
    read_rss_kb(&before, &hwm);
    double publish_start = now_s();
    if (file_mode) {
        seed_spool_publish(&spool);
        my_seeds = NULL;
    } else {
        MPI_Win_lock_all(MPI_MODE_NOCHECK, seed_win);
        MPI_Win_sync(seed_win);
    }
    double publish_s = now_s() - publish_start;
    read_rss_kb(&after, &hwm);
    fprintf(stderr, "[seed-store] rank=%d mode=%s producer_bytes=%lld publish_s=%.6f "
                    "before_kib=%ld after_kib=%ld\n", my_rank, epoch ? "epoch" : file_mode ? "file" : "rma",
            (long long)(my_nseeds * seed_bytes), publish_s, before, after);
    MPI_Win_lock_all(MPI_MODE_NOCHECK, item_win);
    MPI_Win_sync(item_win);
    MPI_Barrier(MPI_COMM_WORLD);

    // 8. The dynamic queue: a shared counter on rank 0 (MPI_Win_allocate + MPI_Fetch_and_op);
    //    a free rank claims the next item in queue order. MPI background progress
    //    (MPI_THREAD_MULTIPLE + MPICH_ASYNC_PROGRESS, set up in main) serves the counter and
    //    the seed reads while their target rank is busy aligning.
    MPI_Win counter_win;
    int64_t *counter = NULL;
    MPI_Win_allocate(my_rank == ROOT ? (MPI_Aint) sizeof(int64_t) : 0, sizeof(int64_t),
                     MPI_INFO_NULL, MPI_COMM_WORLD, &counter, &counter_win);
    if (my_rank == ROOT) *counter = 0;
    MPI_Win_lock_all(MPI_MODE_NOCHECK, counter_win);
    MPI_Win_sync(counter_win);
    MPI_Barrier(MPI_COMM_WORLD);
    double t_share = now_s() - t0;

    const char *profile_env = getenv("PGA_QUEUE_PROFILE");
    int profile_queue = profile_env && !strcmp(profile_env, "1");
    FILE *profile_items = NULL;
    uint64_t *target_bytes = NULL;
    double claim_issue = 0, locate_issue = 0, fetch_issue = 0;
    uint64_t payload_gets = 0;
    int64_t epoch_first = epoch ? epoch->first_task : 0;
    if (profile_queue) {
        char path[64];
        snprintf(path, sizeof(path), "queue-perf.rank%d.tsv", my_rank);
        profile_items = fopen(path, epoch && !epoch->first ? "a" : "w");
        target_bytes = calloc((size_t) world_size, sizeof(*target_bytes));
        if (!profile_items || !target_bytes) MPI_Abort(MPI_COMM_WORLD, 1);
        if (!epoch || epoch->first)
            fputs("epoch_first\titem\tkind\tfirst_task\tlast_task\tcore_lo\tcore_hi\t"
                  "est_band_cost\tservice_s\tpayload_bytes\n", profile_items);
    }
    double t_fetch = 0, t_align = 0, t_claim = 0, t_locate = 0;
    int64_t fetched_bytes = 0, my_items = 0, max_item = 0;
    uint8 *item_buf = NULL;
    int64_t item_cap = 0;
    GroupResults group_results = { 0 };
    if (!epoch || epoch->first) stageb_begin(gdb, gdb);
    for (;;) {
        int64_t i;
        double tc = now_s();
        const int64_t one = 1;
        MPI_Fetch_and_op(&one, &i, MPI_INT64_T, ROOT, 0, MPI_SUM, counter_win);
        if (profile_queue) claim_issue += now_s() - tc;
        MPI_Win_flush(ROOT, counter_win);
        t_claim += now_s() - tc;
        if (i >= nqueue) break;
        my_items++;
        double tl = now_s();                // where item i's seeds are on every rank
        for (int r = 0; r < world_size; r++)
            MPI_Get(item_entries + 2 * (size_t) r, 2, MPI_INT64_T, r, (MPI_Aint) (2 * i), 2, MPI_INT64_T, item_win);
        if (profile_queue) locate_issue += now_s() - tl;
        MPI_Win_flush_all(item_win);
        t_locate += now_s() - tl;
        int64_t total = 0;
        for (int r = 0; r < world_size; r++) total += item_entries[2 * (size_t) r + 1];
        if (item_limit && total > item_limit) {
            fprintf(stderr, "seed item %lld giant=%lld group=%lld needs %lld bytes, limit %lld\n",
                    (long long)i, (long long)queue[i].giant, (long long)queue[i].group,
                    (long long)total, (long long)item_limit);
            MPI_Abort(MPI_COMM_WORLD, 6);
        }
        if (total + 1 > item_cap) {
            free(item_buf);
            item_cap = total + 1;
            item_buf = malloc(item_cap);
            if (item_buf == NULL) MPI_Abort(MPI_COMM_WORLD, 1);
        }
        double tf = now_s();
        int64_t pos = 0;
        for (int r = 0; r < world_size; r++) {
            int64_t s = item_entries[2 * (size_t) r], len = item_entries[2 * (size_t) r + 1];
            if (profile_queue) target_bytes[r] += (uint64_t)len;
            while (len > 0) {               // MPI counts are int: at most 1 GiB per Get
                int n = (int) (len < ((int64_t) 1 << 30) ? len : ((int64_t) 1 << 30));
                if (file_mode)
                    seed_spool_read(&spool, s, item_buf + pos, n);
                else {
                    MPI_Get(item_buf + pos, n, MPI_BYTE, r, (MPI_Aint) s, n, MPI_BYTE, seed_win);
                    if (profile_queue) payload_gets++;
                }
                pos += n; s += n; len -= n;
            }
        }
        if (profile_queue) fetch_issue += now_s() - tf;
        if (!file_mode) MPI_Win_flush_all(seed_win);
        t_fetch += now_s() - tf;
        fetched_bytes += total;
        if (total > max_item) max_item = total;
        double ta = now_s();
        if (queue[i].giant >= 0) {             // window group: windows [lo, hi] only, keep raw output
            Group_Mode = 1;  Group_Lo = queue[i].lo;  Group_Hi = queue[i].hi;
            Group_Raw_Len = 0;  Group_Raw_Nlas = 0;
            stageb_process(item_buf, total);
            Group_Mode = 0;
            keep_group_result(&group_results, queue[i].giant, queue[i].group);
        } else
            stageb_process(item_buf, total);
        double service = now_s() - ta;
        t_align += service;
        if (profile_queue) {
            const QItem *q = queue + i;
            fprintf(profile_items, "%lld\t%lld\t%s\t%lld\t%lld\t%lld\t%lld\t%.0f\t%.9f\t%lld\n",
                    (long long)epoch_first, (long long)i, q->giant < 0 ? "batch" : "giant-window",
                    (long long)(epoch_first + q->first), (long long)(epoch_first + q->last),
                    (long long)q->lo, (long long)q->hi, q->est, service, (long long)total);
        }
    }
    if (profile_queue) {
        int ok = !ferror(profile_items);
        if (fclose(profile_items) || !ok) MPI_Abort(MPI_COMM_WORLD, 1);
        char path[64];
        snprintf(path, sizeof(path), "queue-targets.rank%d.tsv", my_rank);
        FILE *targets = fopen(path, epoch && !epoch->first ? "a" : "w");
        if (!targets) MPI_Abort(MPI_COMM_WORLD, 1);
        if (!epoch || epoch->first) fputs("epoch_first\ttarget_rank\tpayload_bytes\n", targets);
        for (int r = 0; r < world_size; r++)
            fprintf(targets, "%lld\t%d\t%llu\n", (long long)epoch_first, r, (unsigned long long)target_bytes[r]);
        ok = !ferror(targets);
        if (fclose(targets) || !ok) MPI_Abort(MPI_COMM_WORLD, 1);
        free(target_bytes);
        fprintf(stderr, "[queue-rma] rank=%d epoch_first=%lld claims=%lld metadata_gets=%lld "
                        "payload_gets=%llu mpi_payload=%d claim_issue_s=%.9f claim_flush_s=%.9f "
                        "metadata_issue_s=%.9f metadata_flush_s=%.9f payload_issue_s=%.9f payload_flush_s=%.9f\n",
                my_rank, (long long)epoch_first, (long long)(my_items + 1),
                (long long)my_items * world_size, (unsigned long long)payload_gets, !file_mode,
                claim_issue, t_claim - claim_issue, locate_issue, t_locate - locate_issue,
                fetch_issue, t_fetch - fetch_issue);
    }
    node_mem_mark("align");
    free(item_buf);
    free(item_entries);
    if (file_mode) close(spool.fd);
    else MPI_Win_unlock_all(seed_win);
    MPI_Win_unlock_all(item_win);

    // 9. giants' clean-up
    double tcl = now_s();
    const char *profile = getenv("PGA_PROFILE_CLEANUP");
    cleanup_giants(&group_results, world_size, my_rank, epoch ? epoch->first_task : 0,
                   profile && !strcmp(profile, "1"));
    double t_clean = now_s() - tcl;
    node_mem_mark("cleanup");
    free(group_results.res); free(group_results.raw);
    free(Group_Raw); Group_Raw = NULL; Group_Raw_Cap = 0;

    // 10. la_sort + la_merge -> this rank's .1aln
    double ta = now_s();
    if (!epoch || epoch->last) stageb_end();
    double t_end = now_s() - ta;
    node_mem_mark("la_sort_merge");
    double tw = now_s();
    if (!file_mode) MPI_Win_free(&seed_win);                // collective: seeds stay readable until every rank is done
    MPI_Win_free(&item_win);                // (the item entries too)
    MPI_Win_unlock_all(counter_win);
    MPI_Win_free(&counter_win);
    double t_wait = now_s() - tw;
    node_mem_mark("windows_freed");
    fprintf(stderr, "[align] rank %d: items=%lld local_seeds=%lld fetched_bytes=%lld max_item_bytes=%lld plan_s=%.3f "
                    "fill_s=%.3f shared_s=%.3f cost_s=%.3f split_s=%.3f share_s=%.3f claim_s=%.3f "
                    "locate_s=%.3f fetch_s=%.3f align_s=%.3f clean_s=%.3f la_s=%.3f wait_s=%.3f\n",
            my_rank, (long long) my_items, (long long) my_nseeds, (long long) fetched_bytes,
            (long long) max_item, t_plan, t_fill, t_shared, t_cost, t_split, t_share, t_claim,
            t_locate, t_fetch, t_align, t_clean, t_end, t_wait);

    if (!epoch || epoch->last) {
        Shared_Seq = NULL; Shared_Off = NULL; Shared_RC = NULL;
        MPI_Win_unlock_all(genome->win);
        MPI_Win_free(&genome->win);
        MPI_Comm_free(&genome->comm);
        free(genome->offsets);
    }
    free(queue);
    if (!epoch) task_plan_free(&plan);
}

/* Preserve each globally planned batch/giant. Units are packed in task order
 * to exploit the anchor index; their original cost priority is restored within
 * each epoch. An oversized unit fails before allocating any seed window. */
typedef struct { PlanItem item; int64_t priority; } EpochUnit;
static int cmp_unit_task(const void *x, const void *y)
{
    const EpochUnit *a=x, *b=y;
    return (a->item.first>b->item.first)-(a->item.first<b->item.first);
}
static int cmp_unit_priority(const void *x, const void *y)
{
    const EpochUnit *a=x, *b=y;
    return (a->priority>b->priority)-(a->priority<b->priority);
}

static void align_bounded(SeedProvider *provider, GDB *gdb, int rank, int ranks,
                          int64_t budget, int plan_only, SharedGenome *genome)
{
    int64_t *counts=Task_Seed_Counts;
    Task_Seed_Counts=NULL;
    const int width = 1 + A_PAYLOAD_BYTES + B_PAYLOAD_BYTES;
    TaskPlan global;
    build_task_plan(&global,counts,ranks);
    size_t slots=2*(size_t)NCONTS*NCONTS;
    if (slots>INT32_MAX) MPI_Abort(MPI_COMM_WORLD,6);
    int32_t *index=calloc(slots,sizeof(*index));
    double *cost=calloc(global.ntasks+1,sizeof(*cost));
    if (!index || !cost) MPI_Abort(MPI_COMM_WORLD,6);
    for (int64_t t=0; t<global.ntasks; t++) index[task_count_index(global.tasks+t)]=t;
    provider_prepare_epochs(provider, rank);
    if (plan_only) node_mem_mark("epoch_index");
    double start=now_s();
    seed_band_costs(provider->depth, provider->occ, provider->rows, provider->offsets,
                    BMXPOS, MAXDAG, index, ranks, COST_CAP, cost);
    MPI_Allreduce(MPI_IN_PLACE,cost,(int)global.ntasks,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    if (plan_only) node_mem_mark("epoch_histogram");
    task_plan_set_costs(&global,cost);
    free(cost);
    int64_t nu=global.nitems;
    EpochUnit *units=calloc(nu+1,sizeof(*units));
    int64_t *mass=calloc(nu+1,sizeof(*mass)), *cuts=calloc(nu+2,sizeof(*cuts));
    int *scans=calloc(NCONTS+1,sizeof(*scans));
    if (!units || !cuts || !mass || !scans) MPI_Abort(MPI_COMM_WORLD,6);
    for (int64_t i=0; i<nu; i++) units[i]=(EpochUnit){global.items[i],i};
    qsort(units,nu,sizeof(*units),cmp_unit_task);
    for (int64_t i=0; i<nu; i++)
        for (int64_t t=units[i].item.first; t<=units[i].item.last; t++)
            mass[i]+=counts[task_count_index(global.tasks+t)];
    MPI_Allreduce(MPI_IN_PLACE,mass,(int)nu,MPI_INT64_T,MPI_MAX,MPI_COMM_WORLD);
    int64_t epochs=0, used=0, cap=budget/width;
    for (int64_t i=0; i<nu; i++) {
        if (mass[i]>cap || nu==1) {
            fprintf(stderr,"indivisible scheduler unit %lld requires up to %lld producer bytes; "
                           "epoch budget %lld, total units %lld\n",(long long)i,
                           (long long)(mass[i]*width),(long long)budget,(long long)nu);
            MPI_Abort(MPI_COMM_WORLD,6);
        }
        if (i && mass[i]>cap-used) { cuts[++epochs]=i; used=0; }
        used+=mass[i];
    }
    if (nu>1 && !epochs) cuts[++epochs]=nu/2;
    cuts[++epochs]=nu;
    int max_scans=0;
    for (int64_t e=0; e<epochs && nu; e++) {
        int a0=global.tasks[units[cuts[e]].item.first].anchor;
        int a1=global.tasks[units[cuts[e+1]-1].item.last].anchor;
        for (int a=a0; a<=a1; a++) {
            if (++scans[a]>max_scans) max_scans=scans[a];
            if (scans[a]>8) {
                fprintf(stderr,"anchor %d would be visited more than eight fill epochs\n",a);
                MPI_Abort(MPI_COMM_WORLD,6);
            }
        }
    }
    if (!rank) fprintf(stderr,"[bounded] epochs=%lld tasks=%lld producer_limit=%lld max_anchor_visits=%d "
                              "planning_s=%.3f\n",(long long)epochs,(long long)global.ntasks,
                              (long long)budget,max_scans,now_s()-start);
    free(scans); free(mass);
    int64_t local_peak=0, local_seeds=0;
    FILE *sizes=NULL;
    if (plan_only) {
        char path[64];
        snprintf(path,sizeof(path),"epoch-bytes.rank%d.tsv",rank);
        sizes=fopen(path,"w");
        if (!sizes) MPI_Abort(MPI_COMM_WORLD,6);
        fprintf(sizes,"epoch\tfirst_task\tend_task\tlocal_bytes\n");
    }
    for (int64_t e=0; e<epochs; e++) {
        int64_t lo=cuts[e], hi=cuts[e+1], first=nu?units[lo].item.first:0;
        int64_t end=nu?units[hi-1].item.last+1:0;
        if (plan_only) {
            int64_t selected=0;
            for (int64_t t=first; t<end; t++) selected+=counts[task_count_index(global.tasks+t)];
            if (selected>cap) MPI_Abort(MPI_COMM_WORLD,6);
            if (selected>local_peak) local_peak=selected;
            local_seeds+=selected;
            fprintf(sizes,"%lld\t%lld\t%lld\t%lld\n",(long long)e,(long long)first,
                    (long long)end,(long long)(selected*width));
            continue;
        }
        TaskPlan plan=global;
        plan.tasks=global.tasks+first; plan.ntasks=end-first; plan.nitems=hi-lo;
        plan.items=global.items; // overwrite the item scratch, units owns the original
        qsort(units+lo,hi-lo,sizeof(*units),cmp_unit_priority);
        for (int64_t i=lo; i<hi; i++) {
            PlanItem item=units[i].item;
            item.first-=first; item.last-=first;
            plan.items[i-lo]=item;
        }
        SeedEpoch epoch={plan,first,budget,counts,index,e==0,e+1==epochs};
        align_with_queue(provider,gdb,rank,ranks,&epoch,genome);
    }
    if (sizes && (ferror(sizes) || fclose(sizes))) MPI_Abort(MPI_COMM_WORLD,6);
    if (plan_only)
        fprintf(stderr,"[epoch-plan] rank=%d seeds=%lld peak_producer_bytes=%lld\n",
                rank,(long long)local_seeds,(long long)(local_peak*width));
    free(cuts); free(units); free(counts); free(index);
    task_plan_free(&global);
    provider_release(provider);
}

int main(int argc, char *argv[])
{
    Prog_Name = "pga-mpi-merge";

    // MPI background progress: the alignment queue's shared counter and the one-sided seed
    // reads must be served while their target rank is busy aligning. MPICH does this with
    // a helper thread (MPICH_ASYNC_PROGRESS=1, read at MPI_Init), which needs full thread
    // support. Set it unless the caller already chose a value.
    setenv("MPICH_ASYNC_PROGRESS", "1", 0);
    { int provided = 0;
      MPI_Init_thread(&argc, &argv, MPI_THREAD_MULTIPLE, &provided);
      int r; MPI_Comm_rank(MPI_COMM_WORLD, &r);
      if (r == 0 && provided != MPI_THREAD_MULTIPLE)
          fprintf(stderr, "[merge] warning: MPI_THREAD_MULTIPLE not provided; one-sided "
                          "reads and queue claims may wait for busy ranks\n");
    }
    int my_rank, world_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);
    node_mem_start(my_rank);

    if (argc != 2) {
        if (my_rank == ROOT)
            fprintf(stderr, "Usage: %s <gdb-stem>\n", argv[0]);
        MPI_Finalize();
        return 1;
    }
    char *gdb_stem = argv[1];

    // PGA_FREQ sets the seed-frequency cutoff (FastGA -f, default 10).
    { const char *fq = getenv("PGA_FREQ");
      if (fq != NULL && fq[0] != '\0') {
          FREQ = atoi(fq);
          if (FREQ < 2) {
              if (my_rank == ROOT) fprintf(stderr, "PGA_FREQ=%s: must be >= 2\n", fq);
              MPI_Abort(MPI_COMM_WORLD, 1);
          }
      }
      if (my_rank == ROOT)
          fprintf(stderr, "[merge] FREQ=%d\n", FREQ);
    }

    const char *kernel = getenv("PGA_SEED_KERNEL");
    if (!kernel) kernel = "fastga";
    int use_product = strcmp(kernel, "spgemm") == 0;
    if (!use_product && strcmp(kernel, "fastga") != 0) {
        fprintf(stderr, "rank %d: unknown PGA_SEED_KERNEL=%s (expected fastga or spgemm)\n",
                my_rank, kernel);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    int root_kernel = use_product;
    MPI_Bcast(&root_kernel, 1, MPI_INT, ROOT, MPI_COMM_WORLD);
    if (root_kernel != use_product) {
        fprintf(stderr, "rank %d: inconsistent PGA_SEED_KERNEL across ranks\n", my_rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    GDB _gdb, *gdb = &_gdb;
    if (Read_GDB(gdb, gdb_stem) < 0) {
        fprintf(stderr, "rank %d: Read_GDB failed for '%s'\n", my_rank, gdb_stem);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    if (my_rank == ROOT) {
        fprintf(stderr, "[merge] world_size=%d  GDB: %d contigs, %lld total bases\n",
                world_size, gdb->ncontig, (long long) gdb->seqtot);
    }

    RecordSizing sizing = compute_record_sizing(gdb);

    // Stage timers (max reduced and printed at the end).
    double t_extract = 0, t_sort = 0, t_merge = 0, t_alignments = 0;
    double t_stage_start;

    // ---- STAGE: extract -------------------------------------------------
    reset_hwm();
    t_stage_start = MPI_Wtime();
    RecordBuffer local;
    record_buffer_init(&local, sizing);
    extract_stats_reset();
    extract_to_records(gdb, world_size, my_rank, &local);
    t_extract = MPI_Wtime() - t_stage_start;
    int64_t extracted_records = local.count;
    node_mem_mark("extract");

    // ---- STAGE: sort ----------------------------------------------------
    t_stage_start = MPI_Wtime();
    RecordBuffer recv;
    memset(&recv, 0, sizeof(recv));
    mem_stage_end(MEM_EXTRACT);
    run_stage2(&local, &recv, MPI_COMM_WORLD);
    record_buffer_free(&local);
    t_sort = MPI_Wtime() - t_stage_start;
    mem_stage_end(MEM_STAGE2);
    node_mem_mark("sort");

    fprintf(stderr, "[merge] rank %d: own slice has %lld records (sorted)\n",
            my_rank, (long long) recv.count);

    // Per-rank extraction/stage-2 breakdown (O1-0). One line per rank,
    // key=value, so scripts can grep '^\[o1-0\]'.
    {
        const ExtractStats *es = &g_extract_stats;
        const Stage2Timing *st = &g_stage2_timing;
        fprintf(stderr,
                "[o1-0] rank %d: extract_s=%.6f contigs=%lld bases=%lld "
                "records=%lld window_reads=%lld window_bases=%lld "
                "pack_reads=%lld pack_bases=%lld window_packs=%lld "
                "hist_s=%.6f pack_s=%.6f exchange_s=%.6f shuffle_s=%.6f "
                "local_sort_s=%.6f verify_s=%.6f sort_stage_s=%.6f "
                "slice_records=%lld\n",
                my_rank, t_extract, (long long) es->contigs,
                (long long) es->bases, (long long) extracted_records,
                (long long) es->window_reads, (long long) es->window_bases,
                (long long) es->pack_reads, (long long) es->pack_bases,
                (long long) es->window_packs,
                st->hist_s, st->pack_s, st->exchange_s, st->shuffle_s,
                st->local_sort_s, st->verify_s, t_sort,
                (long long) recv.count);
    }

    // ---- STAGE: merge ---------------------------------------------------
    // Covers: build_kmer_adapter + extern setup + the counting pass of
    // self_adaptamer_merge (seeds per task). The fill pass runs in align_with_queue.
    t_stage_start = MPI_Wtime();

    KmerStreamAdapter kmer_table;
    PayloadLayout   payload_layout;
    memset(&kmer_table, 0, sizeof(kmer_table));
    memset(&payload_layout, 0, sizeof(payload_layout));
    if (build_kmer_adapter(&recv, &kmer_table, &payload_layout) < 0) {
        fprintf(stderr, "rank %d: build_kmer_adapter failed\n", my_rank);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    fprintf(stderr, "[merge] rank %d: adapter %lld entries, pbyte=%d\n",
            my_rank, (long long) kmer_table.num_entries, kmer_table.entry_bytes);
    double t_adapter = MPI_Wtime() - t_stage_start;
    int64 slice_records = recv.count;
    int64 record_bytes  = recv.count * (int64) recv.sizing.record_size;
    int64 adapter_bytes = kmer_table.num_entries * (int64) kmer_table.entry_bytes + (int64) kmer_table.num_prefixes * (int64) sizeof(int64);

    // The adapter holds its own copy of every record (build_kmer_adapter
    // copies, it does not alias), and nothing after this point reads recv.
    record_buffer_free(&recv);
    mem_stage_end(MEM_ADAPTER);
    node_mem_mark("adapter");

    // Set FastGA externs.
    KMER                       = kmer_table.kmer_length_bases;
    A_PAYLOAD_BYTES            = payload_layout.payload_bytes;
    A_CONTIG_STRAND_BYTES      = payload_layout.contig_strand_bytes;
    A_POSITION_BYTES           = A_PAYLOAD_BYTES - A_CONTIG_STRAND_BYTES;  // position comes first
    PAYLOAD_STRAND_BYTE_OFFSET = A_PAYLOAD_BYTES - 1;                      // last payload byte
    B_PAYLOAD_BYTES            = A_PAYLOAD_BYTES;                          // self-alignment: B = A
    B_CONTIG_STRAND_BYTES      = A_CONTIG_STRAND_BYTES;
    B_POSITION_BYTES           = A_POSITION_BYTES;
    ADAPTER_ENTRY_BYTES        = kmer_table.entry_bytes;
    ENTRY_MASK_BYTE_OFFSET     = kmer_table.entry_kmer_suffix_bytes;       // right after the suffix
    ENTRY_LCP_BYTE_OFFSET      = ENTRY_MASK_BYTE_OFFSET + 1;
    ENTRY_PAYLOAD_OFFSET       = ENTRY_LCP_BYTE_OFFSET + 1;
    NCONTS = gdb->ncontig;

    AMXPOS = 0;
    for (int r = 0; r < gdb->ncontig; r++) {
        int64 len = gdb->contigs[r].clen;
        if (len > AMXPOS) AMXPOS = len;
    }
    BMXPOS = AMXPOS;
    MAXDAG = AMXPOS + BMXPOS;

    DBYTE = 0;
    int64 cum = 1;
    while (cum < MAXDAG) { cum *= 256; DBYTE++; }

    Perm1 = malloc(gdb->ncontig * sizeof(int));
    Perm2 = Perm1;
    for (int i = 0; i < gdb->ncontig; i++) Perm1[i] = i;

    SORT_PATH = make_temp_dir_for_rank(my_rank);
    fprintf(stderr, "[merge] rank %d: scratch %s\n", my_rank, SORT_PATH);

    ALGN_UNIQ = Malloc(256, "algn_uniq");
    ALGN_PAIR = Malloc(256, "algn_pair");
    sprintf(ALGN_UNIQ, "_uniq.%d", getpid());
    sprintf(ALGN_PAIR, "_algn.%d", getpid());

    // Counting pass of the merge: this rank's seeds per task, [type][anchor][partner].
    if (task_counts_init(NCONTS) != 0) {
        fprintf(stderr, "[rank %d] task_counts_init(%d) failed\n", my_rank, NCONTS);
        MPI_Abort(MPI_COMM_WORLD, 1);
    }
    SeedOccurrences occ = {kmer_table.entries, (size_t)kmer_table.num_entries,
                           ADAPTER_ENTRY_BYTES, ENTRY_MASK_BYTE_OFFSET, A_POSITION_BYTES,
                           A_CONTIG_STRAND_BYTES, NCONTS, SOFT_MASK};
    SeedFactors factors = {0};
    SeedProvider provider = { .occ = &occ, .adapter = &kmer_table, .layout = &payload_layout,
                              .factors = use_product ? &factors : NULL, .genome_bases = gdb->seqtot };
    double build_s = 0;
    double t0 = now_s();
    if (use_product) {
        if (seed_factors_build(&factors, &occ, FREQ) != 0) {
            fprintf(stderr, "[rank %d] invalid sparse input or factor allocation failed\n", my_rank);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        build_s = now_s() - t0;
        t0 = now_s();
    }
    provider_full_pass(&provider, Task_Seed_Counts, NULL);
    double t_merge_core = now_s() - t0;
    fprintf(stderr, "[seed-count] rank=%d kernel=%s build_s=%.6f factor_bytes=%zu count_s=%.6f\n",
            my_rank, kernel, build_s, factors.bytes, t_merge_core);
    node_mem_mark("count");

    // No seed exchange any more: these [pr1] fields stay 0 (kept for log compatibility).
    int seed_bytes = 1 + A_PAYLOAD_BYTES + B_PAYLOAD_BYTES;
    int64 n_sent = 0, c_sent = 0, n_recv = 0, c_recv = 0;
    XchgStats n_xst, c_xst;
    memset(&n_xst, 0, sizeof(n_xst));
    memset(&c_xst, 0, sizeof(c_xst));
    double t_redist_n = 0, t_redist_c = 0, t_recompute = 0;
    t_merge = MPI_Wtime() - t_stage_start;
    mem_stage_end(MEM_REDIST);

    // ---- STAGE: alignments ----------------------------------------------
    // Covers align_with_queue (fill pass, window cost, queue, alignment) + ALNtoPAF.
    t_stage_start = MPI_Wtime();

    fprintf(stderr, "[merge] rank %d: starting alignment\n", my_rank);
    // Per-task records (pairs.rank<r>.tsv in the working directory) only when
    // PGA_PAIR_TASKS is set to something other than "0"; off by default.
    const char *pt_env = getenv("PGA_PAIR_TASKS");
    if (pt_env != NULL && pt_env[0] != '\0' && strcmp(pt_env, "0") != 0) {
        char task_path[64];
        snprintf(task_path, sizeof(task_path), "pairs.rank%d.tsv", my_rank);
        Pair_Task_File = fopen(task_path, "w");
        if (Pair_Task_File != NULL) {
            fprintf(Pair_Task_File, "tid\ttype\tanchor\tpartner\tseeds\tseconds\tnhits\tnlass"
                                    "\tnlive\tnlcov\tndiag\tmaxdiag\talen\tblen\n");
            Pair_Task_Hook = write_pair_task;
        } else
            fprintf(stderr, "rank %d: cannot open %s; per-task records disabled\n",
                    my_rank, task_path);
    }
    t0 = now_s();
    int64_t epoch_budget=0;
    if (my_rank==ROOT && getenv("PGA_SEED_EPOCH_BYTES")) {
        char *end;
        errno=0;
        epoch_budget=strtoll(getenv("PGA_SEED_EPOCH_BYTES"),&end,10);
        if (errno || *end || epoch_budget<=0 || epoch_budget>INT64_MAX/8) {
            fprintf(stderr,"invalid PGA_SEED_EPOCH_BYTES\n");
            MPI_Abort(MPI_COMM_WORLD,6);
        }
    }
    MPI_Bcast(&epoch_budget,1,MPI_INT64_T,ROOT,MPI_COMM_WORLD);
    int plan_only=0;
    if (my_rank==ROOT && getenv("PGA_EPOCH_PLAN_ONLY")) {
        if (!epoch_budget || strcmp(getenv("PGA_EPOCH_PLAN_ONLY"),"1")) MPI_Abort(MPI_COMM_WORLD,6);
        plan_only=1;
    }
    MPI_Bcast(&plan_only,1,MPI_INT,ROOT,MPI_COMM_WORLD);
    SharedGenome shared_genome;
    if (epoch_budget)
        align_bounded(&provider, gdb, my_rank, world_size, epoch_budget, plan_only, &shared_genome);
    else
        align_with_queue(&provider, gdb, my_rank, world_size, NULL, &shared_genome);
    if (plan_only) {
        if (Pair_Task_File) fclose(Pair_Task_File);
        Close_GDB(gdb); rmdir(SORT_PATH); free(SORT_PATH);
        free(ALGN_UNIQ); free(ALGN_PAIR); free(Perm1);
        node_mem_finish(); MPI_Finalize();
        return 0;
    }
    double t_pair_search = now_s() - t0;
    Pair_Task_Hook = NULL;
    if (Pair_Task_File != NULL) fclose(Pair_Task_File);
    mem_stage_end(MEM_ALIGN);

    // Convert with a time limit; keep ALNtoPAF's stderr. A failure on any
    // rank makes the run exit non-zero (see the end of main).
    char aln_path[1024], paf_path[64], err_path[64];
    snprintf(aln_path, sizeof(aln_path), "%s/%s.1aln", SORT_PATH, ALGN_UNIQ);
    snprintf(paf_path, sizeof(paf_path), "out.rank%d.paf", my_rank);
    snprintf(err_path, sizeof(err_path), "out.rank%d.alntopaf.err", my_rank);
    double conv_limit = alntopaf_timeout_from_env(600.0);
    // ALNtoPAF writes per-thread temporaries "_paf.<pid>.<thread>.paf" in its
    // current directory. Run it in this rank's private scratch directory: in a
    // shared directory two ranks on different nodes with the same PID open the
    // same temporaries and overwrite each other's output (R-07, job 62894191).
    char *aln_abs = realpath(aln_path, NULL);
    if (aln_abs == NULL) { perror("realpath .1aln"); MPI_Abort(MPI_COMM_WORLD, 1); }
    char *conv_argv[] = { "ALNtoPAF", aln_abs, NULL };
    fprintf(stderr, "[merge] rank %d: ALNtoPAF %s > %s 2> %s (limit %.0f s, in %s)\n",
            my_rank, aln_abs, paf_path, err_path, conv_limit, SORT_PATH);
    RunResult conv = run_with_timeout_in(conv_argv, SORT_PATH, paf_path, err_path,
                                         conv_limit, 10.0);
    free(aln_abs);
    int conv_failed = (conv.status != RUN_OK);
    if (conv_failed)
    {
        char why[256], partial[80];
        run_result_describe(&conv, conv_limit, why, sizeof(why));
        fprintf(stderr, "rank %d: ALNtoPAF failed: %s; stderr in %s\n",
                my_rank, why, err_path);
        snprintf(partial, sizeof(partial), "%s.partial", paf_path);
        rename(paf_path, partial);
    }
    else
    {
        struct stat st;
        if (stat(err_path, &st) == 0 && st.st_size == 0)
            unlink(err_path);
    }
    t_alignments = MPI_Wtime() - t_stage_start;
    mem_stage_end(MEM_CONVERT);
    node_mem_mark("alntopaf");

    // Per-rank merge/alignment breakdown (PR 1). Seeds are 1+A_PAYLOAD_BYTES+B_PAYLOAD_BYTES bytes.
    {
        const PairSearchStats *ps = &Pair_Search_Stats;
        fprintf(stderr,
                "[pr1] rank %d: slice_records=%lld adapter_s=%.6f merge_core_s=%.6f "
                "redist_n_s=%.6f redist_c_s=%.6f recompute_s=%.6f "
                "pair_search_s=%.6f reimport_n_s=%.6f reimport_c_s=%.6f "
                "sort_n_s=%.6f sort_c_s=%.6f search_n_s=%.6f search_c_s=%.6f "
                "la_sort_s=%.6f la_merge_s=%.6f convert_s=%.6f "
                "seed_bytes=%d sent_n_bytes=%lld sent_c_bytes=%lld "
                "recv_n_bytes=%lld recv_c_bytes=%lld seeds_n=%lld seeds_c=%lld "
                "record_bytes=%lld adapter_bytes=%lld sarray_bytes=%lld "
                "stage2_rounds=%lld stage2_staging=%lld redist_n_rounds=%lld "
                "redist_c_rounds=%lld redist_staging=%lld\n",
                my_rank, (long long) slice_records, t_adapter, t_merge_core,
                t_redist_n, t_redist_c, t_recompute,
                t_pair_search, ps->reimport_s[0], ps->reimport_s[1],
                ps->sort_s[0], ps->sort_s[1], ps->search_s[0], ps->search_s[1],
                ps->la_sort_s, ps->la_merge_s, conv.elapsed_s,
                seed_bytes, (long long) n_sent, (long long) c_sent,
                (long long) n_recv, (long long) c_recv,
                (long long) ps->nels[0], (long long) ps->nels[1],
                (long long) record_bytes, (long long) adapter_bytes,
                (long long) ps->sarray_bytes,
                (long long) g_stage2_timing.exchange_rounds,
                (long long) g_stage2_timing.exchange_staging,
                (long long) n_xst.rounds, (long long) c_xst.rounds,
                (long long) (n_xst.staging_bytes > c_xst.staging_bytes
                             ? n_xst.staging_bytes : c_xst.staging_bytes));
        char memline[512];
        long overall = 0;
        for (int s = 0; s < MEM_NSTAGES; s++)
            if (Mem_Peak_KB[s] > overall) overall = Mem_Peak_KB[s];
        int off = snprintf(memline, sizeof(memline),
                           "[pr1-mem] rank %d: reset_ok=%d overall_peak_kb=%ld",
                           my_rank, Mem_Reset_OK, overall);
        for (int s = 0; s < MEM_NSTAGES && off < (int) sizeof(memline); s++)
            off += snprintf(memline + off, sizeof(memline) - off,
                            " %s_peak_kb=%ld %s_end_kb=%ld",
                            Mem_Stage_Name[s], Mem_Peak_KB[s],
                            Mem_Stage_Name[s], Mem_End_KB[s]);
        fprintf(stderr, "%s\n", memline);
    }

    // Reduce stage timings to max-across-ranks; print + CSV on rank 0.
    {
        double local_t[4] = { t_extract, t_sort, t_merge, t_alignments };
        double max_t[4]   = { 0, 0, 0, 0 };
        MPI_Reduce(local_t, max_t, 4, MPI_DOUBLE, MPI_MAX, ROOT, MPI_COMM_WORLD);
        if (my_rank == ROOT) {
            double total = max_t[0] + max_t[1] + max_t[2] + max_t[3];
            fprintf(stderr,
                    "\n=== Stage timing (max across %d ranks) ===\n"
                    "  extract     %8.3fs\n"
                    "  sort        %8.3fs\n"
                    "  merge       %8.3fs\n"
                    "  alignments  %8.3fs\n"
                    "  TOTAL       %8.3fs\n",
                    world_size,
                    max_t[0], max_t[1], max_t[2], max_t[3], total);

            // Append CSV row for the test driver to consume.
            const char *csv_path = "pga-mpi-merge.timing.csv";
            FILE *csv_f = fopen(csv_path, "a");
            if (csv_f != NULL) {
                if (ftell(csv_f) == 0) {
                    fprintf(csv_f, "world_size,extract_s,sort_s,merge_s,"
                                   "alignments_s,total_s\n");
                }
                fprintf(csv_f, "%d,%.6f,%.6f,%.6f,%.6f,%.6f\n",
                        world_size, max_t[0], max_t[1], max_t[2],
                        max_t[3], total);
                fclose(csv_f);
            }
        }
    }

    Close_GDB(gdb);

    // Remove the scratch directory without a shell: the path may contain
    // spaces or shell metacharacters now that PGA_SCRATCH_DIR sets its base.
    char *rm_argv[] = { "rm", "-rf", "--", SORT_PATH, NULL };
    RunResult rm_res = run_with_timeout(rm_argv, NULL, NULL, 300.0, 10.0);
    if (rm_res.status != RUN_OK)
        fprintf(stderr, "rank %d: could not remove scratch directory %s\n",
                my_rank, SORT_PATH);

    free(SORT_PATH);
    free(ALGN_UNIQ);
    free(ALGN_PAIR);
    free(Perm1);

    int any_conv_failed = 0;
    MPI_Allreduce(&conv_failed, &any_conv_failed, 1, MPI_INT, MPI_MAX,
                  MPI_COMM_WORLD);
    MPI_Barrier(MPI_COMM_WORLD);
    if (my_rank == ROOT)
    {
        if (any_conv_failed)
            fprintf(stderr, "[merge] FAILED: ALNtoPAF failed on at least one "
                            "rank; PAF output is incomplete\n");
        else
            fprintf(stderr, "[merge] done\n");
    }
    node_mem_finish();
    MPI_Finalize();
    return any_conv_failed ? 4 : 0;
}
