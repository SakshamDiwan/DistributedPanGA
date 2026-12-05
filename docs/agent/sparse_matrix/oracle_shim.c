/* Test-only stream and output shims. The merge body is inserted VERBATIM by
 * c_oracle.py. This does not exercise the real adapter, extraction, or MPI. */
#ifdef SPARSE_PRODUCT
#include "spgemm_seed.h"
#endif
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>
typedef unsigned char uint8;
typedef long long int64;
#define KMER 40
#define KBYTE 15
#define CBYTE 7
#define LBYTE 8
#define PAYOFF 9
#define IBYTE 6
#define JBYTE 6
#define IPOST 4
#define ICONT 2
#define ISIGN 5
#define JSIGN 5
int FREQ, SOFT_MASK, VERBOSE=0, NPARTS=1, NCONTS=300;
int A_PAYLOAD_BYTES=6, B_PAYLOAD_BYTES=6;
int A_POSITION_BYTES=4, B_POSITION_BYTES=4;
int A_CONTIG_STRAND_BYTES=2, B_CONTIG_STRAND_BYTES=2;
int PAYLOAD_STRAND_BYTE_OFFSET=5, ENTRY_MASK_BYTE_OFFSET=7;
int ENTRY_LCP_BYTE_OFFSET=8, ENTRY_PAYLOAD_OFFSET=9;
int64 *Task_Seed_Counts=NULL, *Seed_Fill_Cursor=NULL;
uint8 *Seed_Fill_Base=NULL;
int *Select;
int8_t *RankForPair=NULL;
char *Prog_Name="oracle", *SORT_PATH="/tmp", *PAIR_NAME="oracle";
typedef struct {
    int pbyte, cpre; int64 cidx;
    uint8 *csuf, *entries; int64 *index; int n;
    int *prefixes;
} Kmer_Stream;
typedef Kmer_Stream KmerStreamAdapter;
#define entry_bytes pbyte
#define current_prefix cpre
#define current_entry_index cidx
#define current_entry csuf
#define cumulative_count_by_prefix index
static void First_Kmer_Entry(Kmer_Stream *t) {
    t->cidx=0; t->csuf=t->entries;
    t->cpre=t->n ? t->prefixes[0] : 1<<24;
}
static void Next_Kmer_Entry(Kmer_Stream *t) {
    t->cidx++; t->csuf=t->entries+t->cidx*KBYTE;
    t->cpre=t->cidx<t->n ? t->prefixes[t->cidx] : 1<<24;
}
static void GoTo_Kmer_Index(Kmer_Stream *t, int64 i) {
    t->cidx=i; t->csuf=t->entries+i*KBYTE;
    t->cpre=i<t->n ? t->prefixes[i] : 1<<24;
}
typedef struct {
    uint8 *bufr, *bend, *btop; int file, inum; int64 *buck;
} IOBuffer;
typedef struct {uint8 *data; int64 len, cap;} SeedUnit;
static void seed_unit_ensure(SeedUnit *u, int64 need) {
    if(u->len+need>u->cap) {
        u->cap=(u->len+need)*2;
        u->data=realloc(u->data,u->cap);
        if(!u->data) exit(12);
    }
}
#ifdef UPSTREAM
typedef IOBuffer Unit;
#else
typedef SeedUnit Unit;
#endif
typedef struct {
    int tid,pbeg,pend; uint8 *cache; Unit *nunit,*cunit;
    Kmer_Stream *T1,*kmer_table; int64 *nbuck,*cbuck;
    int64 nhits,tseed;
} SP;
static void Clean_Exit(int code) {exit(code);}

/* INSERT_MERGE_BODY */

static int base(char c) {return c=='A'?0:c=='C'?1:c=='G'?2:3;}
int main(void) {
    int n, f, soft;
    Select=calloc(NCONTS,sizeof(int));
    while(scanf("%d %d %d",&n,&f,&soft)==3) {
        if(n<0 || n>100 || f<0 || f>100) return 2;
        FREQ=f; SOFT_MASK=soft;
        Kmer_Stream t={0}; t.n=n; t.pbyte=KBYTE;
        t.entries=calloc(n+1,KBYTE); t.prefixes=calloc(n+1,sizeof(int));
        /* tid=0 only; pend=0 makes the actual body read index[255]. */
        t.index=calloc(256,sizeof(int64)); t.index[255]=n;
        char word[41],previous[41]={0};
        for(int i=0;i<n;i++) {
            unsigned long long pos; int contig,strand,mask;
            if(scanf("%40s %llu %d %d %d",word,&pos,&contig,&strand,&mask)!=5) return 3;
            int prefix=0;
            for(int b=0;b<12;b++) prefix=(prefix<<2)|base(word[b]);
            t.prefixes[i]=prefix;
            uint8 *e=t.entries+i*KBYTE;
            for(int b=12;b<40;b++) e[(b-12)/4]|=base(word[b])<<(6-2*(b%4));
            int l=0; if(i) while(l<40 && word[l]==previous[l]) l++;
            e[CBYTE]=mask; e[LBYTE]=l;
            for(int b=0;b<4;b++) e[PAYOFF+b]=(pos>>(8*b))&255;
            e[PAYOFF+4]=contig&255; e[PAYOFF+5]=(contig>>8)|(strand<<7);
            memcpy(previous,word,41);
        }
        int64 *nb=calloc(NCONTS,sizeof(int64)),*cb=calloc(NCONTS,sizeof(int64));
        Unit units[2]={0}; FILE *files[2]={0};
#ifdef UPSTREAM
        for(int k=0;k<2;k++) {
            files[k]=tmpfile(); if(!files[k]) return 4;
            units[k].bufr=calloc(1000000,1); units[k].file=fileno(files[k]);
            units[k].buck=k?cb:nb;
        }
#endif
        SP parm={0}; parm.T1=parm.kmer_table=&t;
        parm.cache=calloc(n+1,KBYTE); parm.nunit=units; parm.cunit=units+1;
        parm.nbuck=nb; parm.cbuck=cb;
#ifdef TASK_FILL
        const size_t slots=2*(size_t)NCONTS*NCONTS;
        Task_Seed_Counts=calloc(slots,sizeof(int64));
        if(!Task_Seed_Counts) return 6;
#ifdef SPARSE_PRODUCT
        SeedOccurrences occ = {t.entries,(size_t)n,KBYTE,CBYTE,IPOST,ICONT,NCONTS,soft};
        SeedFactors factors;
        if (seed_factors_build(&factors,&occ,f)) return 10;
        int64_t *counts = calloc(slots,sizeof(int64_t));
        if (!counts) return 11;
        seed_product(&factors,&occ,counts,NULL);
        for (size_t k=0;k<slots;k++) Task_Seed_Counts[k]=counts[k];
#else
        new_self_merge_thread(&parm);
#endif
        int64 *starts=calloc(slots,sizeof(int64));
        Seed_Fill_Cursor=calloc(slots,sizeof(int64));
        if(!starts || !Seed_Fill_Cursor) return 7;
        int64 total=0;
        /* Actual plan ordering: anchor, type, partner. */
        for(int a=0;a<NCONTS;a++) for(int ty=0;ty<2;ty++) for(int b=0;b<NCONTS;b++) {
            size_t ix=((size_t)ty*NCONTS+a)*NCONTS+b;
            starts[ix]=Seed_Fill_Cursor[ix]=total;
            total+=Task_Seed_Counts[ix];
        }
        Seed_Fill_Base=calloc((size_t)total*13+1,1);
        if(!Seed_Fill_Base) return 8;
#ifdef SPARSE_PRODUCT
        for (size_t k=0;k<slots;k++) counts[k]=starts[k];
        seed_product(&factors,&occ,counts,Seed_Fill_Base);
        for (size_t k=0;k<slots;k++) Seed_Fill_Cursor[k]=counts[k];
        /* Exercise the exact bounded fill primitive against the full byte
         * stream, cutting through an anchor, a strand and a partner range. */
        int32_t *index=calloc(slots,sizeof(*index));
        size_t *offsets=calloc(NCONTS+1,sizeof(*offsets));
        int *anchors=calloc(slots,sizeof(*anchors));
        int64_t *sizes=calloc(slots,sizeof(*sizes));
        if (!index || !offsets || !anchors || !sizes) return 12;
        int active=0;
        for (int a=0; a<NCONTS; a++) for (int ty=0; ty<2; ty++) for (int b=0; b<NCONTS; b++) {
            size_t key=((size_t)ty*NCONTS+a)*NCONTS+b;
            if (Task_Seed_Counts[key]) {
                index[key]=active;
                sizes[active]=Task_Seed_Counts[key]; anchors[active++]=a;
            }
        }
        ProductRow *rows=seed_anchor_rows(&factors,&occ,offsets);
        if (!rows) return 13;
        int64_t compared=0;
        for (int lo=0; lo<active; ) {
            int hi=lo+1+lo%5;
            if (hi>active) hi=active;
            int64_t cursor[5], ends[5], num=0;
            for (int t=lo; t<hi; t++) {
                cursor[t-lo]=num; num+=sizes[t]; ends[t-lo]=num;
            }
            unsigned char *bytes=calloc(num*13+1,1);
            if (!bytes) return 14;
            SeedRange range={index,lo,hi,ends,0};
            size_t start=offsets[anchors[lo]], end=offsets[anchors[hi-1]+1];
            seed_fill_rows(&factors,&occ,rows+start,end-start,&range,cursor,bytes);
            if (range.failed || memcmp(cursor,ends,(hi-lo)*sizeof(*cursor)) ||
                memcmp(bytes,Seed_Fill_Base+13*compared,13*num)) return 15;
            free(bytes);
            compared+=num; lo=hi;
        }
        if (compared!=total) return 16;
        free(rows); free(sizes); free(anchors); free(offsets); free(index); free(counts);
        seed_factors_free(&factors);
#else
        new_self_merge_thread(&parm);
#endif
        for(size_t ix=0;ix<slots;ix++) {
            if(Seed_Fill_Cursor[ix]!=starts[ix]+Task_Seed_Counts[ix]) return 9;
            if(Task_Seed_Counts[ix]) printf("COUNT %zu %lld\n",ix,Task_Seed_Counts[ix]);
        }
        for(int64 k=0;k<total;k++) {
            uint8 *out=Seed_Fill_Base+k*13;
            printf("%c ",(out[0]&0x80)?'C':'N');
            for(int j=0;j<13;j++) printf("%02x",out[j]);
            puts("");
        }
        free(starts);free(Task_Seed_Counts);free(Seed_Fill_Cursor);free(Seed_Fill_Base);
        Task_Seed_Counts=NULL;Seed_Fill_Cursor=NULL;Seed_Fill_Base=NULL;
#else
        new_self_merge_thread(&parm);
        for(int k=0;k<2;k++) {
            uint8 *out; size_t len;
#ifdef UPSTREAM
            len=lseek(units[k].file,0,SEEK_END); lseek(units[k].file,0,SEEK_SET);
            out=malloc(len+1);
            if(read(units[k].file,out,len)!=(ssize_t)len) return 5;
            fclose(files[k]); free(units[k].bufr);
#else
            out=units[k].data; len=units[k].len;
#endif
            for(size_t b=0;b<len;b+=13) {
                printf("%c ",k?'C':'N');
                for(int j=0;j<13;j++) printf("%02x",out[b+j]);
                puts("");
            }
            free(out);
        }
#endif
        puts("END");
        free(nb);free(cb);free(parm.cache);free(t.entries);free(t.prefixes);free(t.index);
    }
    free(Select); return 0;
}
