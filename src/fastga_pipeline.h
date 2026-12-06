#ifndef FASTGA_PIPELINE_H
#define FASTGA_PIPELINE_H

#include <stdint.h>
#include "GDB.h"
#include "libfastk.h"
#include "spgemm_seed.h"
#include "kmer_adapter.h"   // KmerStreamAdapter, PayloadLayout

// The merge. Run twice by the driver: first with Task_Seed_Counts set (counts seeds
// per task), then with Seed_Fill_Base / Seed_Fill_Cursor set (writes every seed in place).
void self_adaptamer_merge(KmerStreamAdapter *kmer_table, PayloadLayout *payload_layout, int64 g1len);
// Index the accepted native rows without expanding partners. The caller
// provides zeroed offsets[ncontigs+1] and depth[num_entries].
SeedRow *native_seed_rows(KmerStreamAdapter *table, const PayloadLayout *layout,
                          size_t *offsets, uint8_t *depth);
extern uint8 *Seed_Fill_Base;
extern int64 *Seed_Fill_Cursor;

// Alignment of queue items, one at a time (see fastga_pipeline.c): stageb_begin opens
// this rank's alignment files, stageb_process aligns the seeds of one item, stageb_end
// sorts and merges the alignments into this rank's .1aln.
void stageb_begin(GDB *gdb1, GDB *gdb2);
void stageb_process(uint8 *seeds, int64 len);
void stageb_end(void);

// Node-shared unpacked genome, set by the driver before alignment: contig i starts at
// Shared_Seq + Shared_Off[i]. Shared_RC (optional, NULL when off) holds every contig
// complemented, at the same offsets.
extern char  *Shared_Seq;
extern int64 *Shared_Off;
extern char  *Shared_RC;

// Window groups of giant tasks.
int64 stageb_seed_band(const uint8 *seed);
void  stageb_cleanup(uint8 *raw, int64 len, int64 nlas);
extern int    Group_Mode;
extern int64  Group_Lo, Group_Hi;
extern uint8 *Group_Raw;
extern int64  Group_Raw_Len, Group_Raw_Cap, Group_Raw_Nlas;

// --- Instrumentation (PR 1) -------------------------------------------------
// Phase times summed over all stageb_process calls, in seconds; index 0 = normal
// (N) seeds, 1 = complemented (C) seeds.
typedef struct {
    double reimport_s[2];   // reimport_thread: seed buffer -> sort array
    double sort_s[2];       // rmsd_sort
    double search_s[2];     // search_seeds (all align_contigs calls)
    double la_sort_s;
    double la_merge_s;
    int64  nels[2];         // seeds sorted per type
    int64  sarray_bytes;    // largest sort array allocation
} PairSearchStats;

extern PairSearchStats Pair_Search_Stats;

// Optional per-task hook, called after every align_contigs call in
// search_seeds: one task = all seeds of one (anchor, partner) contig pair of
// one type. NULL (the default) disables it.
typedef struct {
    int    tid;
    int    comp;        // 0 = N (normal) seeds, 1 = C (complemented)
    int    anchor;      // contig ids as passed to align_contigs
    int    partner;
    int64  alen;        // anchor / partner contig lengths
    int64  blen;
    // Known before alignment (from the task's seeds, sorted by diagonal):
    int64  nseeds;
    int64  ndiag;       // distinct diagonals among the seeds
    int64  maxdiag;     // most seeds on any single diagonal
    // Measured:
    double seconds;     // align_contigs wall time
    int64  nhits;       // deltas of the Contig_Bundle counters for this task
    int64  nlass;       // alignments found
    int64  nlive;       // non-redundant alignments
    int64  nlcov;       // bases covered by the non-redundant alignments
} PairTaskRecord;

typedef void (*PairTaskHook)(const PairTaskRecord *rec);
extern PairTaskHook Pair_Task_Hook;

#endif
