// Queue plan for dynamic load balancing. See task_plan.h.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "task_plan.h"

int64_t *Task_Seed_Counts = NULL;

int task_counts_init(int ncont)
{
    Task_Seed_Counts = calloc(2 * (size_t) ncont * (size_t) ncont, sizeof(int64_t));
    return Task_Seed_Counts != NULL ? 0 : -1;
}

// Queue order: giants, then batches; biggest first; ties by task index, so every
// rank builds the same queue.
static int cmp_item(const void *l, const void *r)
{
    const PlanItem *a = l, *b = r;
    if (a->kind != b->kind) return a->kind - b->kind;
    if (a->est > b->est) return -1;
    if (a->est < b->est) return 1;
    return (a->first > b->first) - (a->first < b->first);
}

// Items from the tasks' costs and pl->target (see task_plan.h).
static void build_items(TaskPlan *pl)
{
    int64_t nitems = 0;
    int64_t batch_first = -1;                       // -1: no batch open
    double  batch_est = 0.0;
    for (int64_t t = 0; t < pl->ntasks; t++) {
        double e = pl->tasks[t].est;
        if (e > pl->target) {
            if (batch_first >= 0) {                 // close the open batch first
                pl->items[nitems++] = (PlanItem){ PLAN_BATCH, batch_est, batch_first, t - 1 };
                batch_first = -1;
            }
            pl->items[nitems++] = (PlanItem){ PLAN_GIANT, e, t, t };
            continue;
        }
        if (batch_first >= 0 && batch_est + e > pl->target) {
            pl->items[nitems++] = (PlanItem){ PLAN_BATCH, batch_est, batch_first, t - 1 };
            batch_first = -1;
        }
        if (batch_first < 0) { batch_first = t; batch_est = 0.0; }
        batch_est += e;
    }
    if (batch_first >= 0)
        pl->items[nitems++] = (PlanItem){ PLAN_BATCH, batch_est, batch_first, pl->ntasks - 1 };
    pl->nitems = nitems;

    qsort(pl->items, (size_t) nitems, sizeof(PlanItem), cmp_item);
    memset(pl->nkind, 0, sizeof(pl->nkind));
    memset(pl->est_kind, 0, sizeof(pl->est_kind));
    for (int64_t i = 0; i < nitems; i++) {
        pl->nkind[pl->items[i].kind] += 1;
        pl->est_kind[pl->items[i].kind] += pl->items[i].est;
    }
}

void task_plan_set_costs(TaskPlan *pl, const double *est)
{
    pl->total = 0.0;
    for (int64_t t = 0; t < pl->ntasks; t++) {
        pl->tasks[t].est = est[t];
        pl->total += est[t];
    }
    pl->fair = pl->nranks > 0 ? pl->total / pl->nranks : pl->total;
    pl->target = pl->items_per_rank > 0 ? pl->fair / pl->items_per_rank : pl->fair;
    build_items(pl);
}

int task_plan_build(TaskPlan *pl, const int64_t *global_counts, int ncont, int nranks,
                    int items_per_rank)
{
    memset(pl, 0, sizeof(*pl));
    pl->nranks = nranks;
    pl->items_per_rank = items_per_rank;

    int64_t n = 0;
    size_t nn = (size_t) ncont * (size_t) ncont;
    for (size_t k = 0; k < 2 * nn; k++)
        if (global_counts[k] > 0) n++;
    pl->tasks = malloc((n > 0 ? n : 1) * sizeof(PlanTask));
    pl->items = malloc((n > 0 ? n : 1) * sizeof(PlanItem));   // at most one item per task
    if (pl->tasks == NULL || pl->items == NULL) return -1;

    // Tasks in the shared order: anchor, then type, then partner.
    int64_t t = 0;
    for (int a = 0; a < ncont; a++)
        for (int ty = 0; ty < 2; ty++)
            for (int b = 0; b < ncont; b++) {
                int64_t s = global_counts[((size_t) ty * ncont + a) * ncont + b];
                if (s <= 0) continue;
                pl->tasks[t].type = ty;
                pl->tasks[t].anchor = a;
                pl->tasks[t].partner = b;
                pl->tasks[t].est = (double) s;
                t++;
            }
    pl->ntasks = n;
    return 0;
}

void task_plan_print(const TaskPlan *pl)
{
    static const char *name[PLAN_NKINDS] = { "giant", "batch" };
    double largest = 0.0;
    for (int64_t t = 0; t < pl->ntasks; t++)
        if (pl->tasks[t].est > largest) largest = pl->tasks[t].est;
    fprintf(stderr, "[plan] tasks=%lld total_cost=%.0f ranks=%d fair=%.0f items_per_rank=%d "
                    "target=%.0f largest_task=%.0f (%.3f x fair)\n",
            (long long) pl->ntasks, pl->total, pl->nranks, pl->fair, pl->items_per_rank,
            pl->target, largest, pl->fair > 0 ? largest / pl->fair : 0.0);
    for (int k = 0; k < PLAN_NKINDS; k++)
        fprintf(stderr, "[plan]   %-6s items=%lld cost=%.0f (%.1f%%)\n", name[k],
                (long long) pl->nkind[k], pl->est_kind[k],
                pl->total > 0 ? 100.0 * pl->est_kind[k] / pl->total : 0.0);
}

void task_plan_free(TaskPlan *pl)
{
    free(pl->tasks);
    free(pl->items);
    memset(pl, 0, sizeof(*pl));
}
