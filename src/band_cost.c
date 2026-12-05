#include "band_cost.h"
#include <stdio.h>
typedef struct { uint64_t key, count; } CensusBin;
#include <mpi.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <unistd.h>
#include <errno.h>

/* One live anchor per epoch. Local tables flush at half a million keys.
 * The receiving table aggregates a deterministic stripe of that anchor's bands.
 * Refuse growth beyond 2 GiB/rank. */
typedef struct { CensusBin *bins; size_t n, cap; } Table;
static void fail(const char *msg)
{
    fprintf(stderr,"band census: %s (errno=%d)\n",msg,errno);
    MPI_Abort(MPI_COMM_WORLD, 7);
    abort();
}
static void *allocate(size_t n, size_t size)
{
    void *p=calloc(n?n:1,size);
    if (!p) fail("allocation");
    return p;
}
static size_t slot(uint64_t k, size_t mask)
{
    k ^= k >> 30; k *= UINT64_C(0xbf58476d1ce4e5b9);
    k ^= k >> 27; k *= UINT64_C(0x94d049bb133111eb);
    return (k ^ (k>>31)) & mask;
}
static void insert(Table *t, CensusBin bin)
{
    size_t i=slot(bin.key,t->cap-1);
    while (t->bins[i].count && t->bins[i].key!=bin.key) i=(i+1)&(t->cap-1);
    if (!t->bins[i].count) { t->bins[i].key=bin.key; t->n++; }
    t->bins[i].count+=bin.count;
}
static void add(Table *t, CensusBin bin)
{
    if (2*t->n >= t->cap) {
        Table old=*t;
        if (old.cap >= ((size_t)1<<27)) fail("anchor histogram exceeds memory allowance");
        t->cap=old.cap?2*old.cap:256;
        t->bins=allocate(t->cap,sizeof(CensusBin));
        t->n=0;
        for (size_t i=0;i<old.cap;i++) if (old.bins[i].count) insert(t,old.bins[i]);
        free(old.bins);
    }
    insert(t,bin);
}
static void count_one(void *ctx, size_t task, int64_t band)
{
    add(ctx,(CensusBin){((uint64_t)task<<32)|(uint32_t)band,1});
}
static int owner(uint64_t key,int ranks)
{
    return ((uint64_t)(uint32_t)key + (key>>32)*UINT64_C(2654435761)) % ranks;
}
static void exchange(Table *local, Table *global, int ranks, MPI_Datatype bin_type)
{
    int *sc=allocate(5*(size_t)ranks,sizeof(int));
    int *rc=sc+ranks,*sd=rc+ranks,*rd=sd+ranks,*pos=rd+ranks;
    for (size_t i=0;i<local->cap;i++) if (local->bins[i].count) {
        uint64_t key=local->bins[i].key;
        sc[owner(key,ranks)]++;
    }
    MPI_Alltoall(sc,1,MPI_INT,rc,1,MPI_INT,MPI_COMM_WORLD);
    int64_t nrecv=0;
    for(int r=0;r<ranks;r++) {
        if (r) sd[r]=sd[r-1]+sc[r-1];
        rd[r]=(int)nrecv; pos[r]=sd[r]; nrecv+=rc[r];
        if(nrecv>INT_MAX || nrecv>((int64_t)1<<26)) fail("exchange exceeds memory allowance");
    }
    CensusBin *send=allocate(local->n,sizeof(*send)), *recv=allocate(nrecv,sizeof(*recv));
    for(size_t i=0;i<local->cap;i++) if(local->bins[i].count)
        send[pos[owner(local->bins[i].key,ranks)]++]=local->bins[i];
    MPI_Alltoallv(send,sc,sd,bin_type,recv,rc,rd,bin_type,MPI_COMM_WORLD);
    free(send); free(sc);
    for(int64_t i=0;i<nrecv;i++) add(global,recv[i]);
    free(recv);
    if (local->cap) memset(local->bins,0,local->cap*sizeof(CensusBin));
    local->n=0;
}
void prefix_band_costs(const SeedFactors *f, const SeedOccurrences *o,
                       const ProductRow *rows, const size_t *offsets,
                       int64_t max_b, int64_t max_diag, const int32_t *index,
                       int ranks, int cost_cap, double *cost)
{
    if (2*(uint64_t)o->ncontigs*o->ncontigs>INT32_MAX || (max_diag>>6)>UINT32_MAX)
        fail("task or band exceeds compact key");
    MPI_Datatype pair;
    MPI_Type_contiguous(2,MPI_UINT64_T,&pair); MPI_Type_commit(&pair);
    for(int a=0;a<o->ncontigs;a++) {
        Table local={0},global={0};
        size_t i=offsets[a],end=offsets[a+1];
        int remaining;
        do {
            while(i<end && local.n<((size_t)1<<19)) {
                seed_visit_row(f,o,rows[i++],max_b,max_diag,count_one,&local);
            }
            exchange(&local,&global,ranks,pair);
            int more=i<end;
            MPI_Allreduce(&more,&remaining,1,MPI_INT,MPI_MAX,MPI_COMM_WORLD);
        } while(remaining);
        for (size_t k=0; k<global.cap; k++) {
            CensusBin bin = global.bins[k];
            if (bin.count) cost[index[bin.key>>32]] += bin.count < (uint64_t)cost_cap ? bin.count : cost_cap;
        }
        free(global.bins); free(local.bins);
    }
    MPI_Type_free(&pair);
}
