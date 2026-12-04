#ifndef TASK_PLAN_H
#define TASK_PLAN_H

// Queue plan for dynamic load balancing of the alignment stage.
//
// A task is one align_contigs call: (type, anchor contig, partner contig), with
// type 0 = same strand (N), 1 = opposite strand (C). The shared task order is
// anchor, then type, then partner, so tasks with the same anchor contig sit
// together.
//
// Every task gets a cost from the driver (task_plan_set_costs): its window cost, the
// sum over its bands of min(seeds in the band, cap). The queue hands out items of two
// kinds:
//   PLAN_GIANT : a task whose cost exceeds the item target; the driver cuts it into
//                window groups of about one target each.
//   PLAN_BATCH : one or more neighbouring tasks (task order), closed before the total
//                would exceed the target; a task near the target is a batch of one.
// target = fair share / items_per_rank, fair share = total cost / ranks.

#include <stdint.h>

enum { PLAN_GIANT, PLAN_BATCH, PLAN_NKINDS };

typedef struct {
    int     type;       // 0 = N (same strand), 1 = C (opposite strand)
    int     anchor;
    int     partner;
    double  est;        // cost (the seed count until task_plan_set_costs)
} PlanTask;

typedef struct {
    int     kind;       // PLAN_GIANT / PLAN_BATCH
    double  est;
    int64_t first;      // first and last task (inclusive), indices into TaskPlan.tasks
    int64_t last;
} PlanItem;

typedef struct {
    int       nranks, items_per_rank;
    int64_t   ntasks, nitems;
    PlanTask *tasks;    // in task order
    PlanItem *items;    // in queue order: giants, then batches; each by est descending
    double    total, fair, target;
    int64_t   nkind[PLAN_NKINDS];
    double    est_kind[PLAN_NKINDS];
} TaskPlan;

// This rank's seed counts, [type][anchor][partner], filled by the merge's counting pass
// when non-NULL. Allocated by task_counts_init; the driver takes and frees it.
extern int64_t *Task_Seed_Counts;

int  task_counts_init(int ncont);

// The tasks (every [type][anchor][partner] with seeds) from global (summed over ranks)
// counts laid out like Task_Seed_Counts. No items yet: see task_plan_set_costs.
int  task_plan_build(TaskPlan *pl, const int64_t *global_counts, int ncont,
                     int nranks, int items_per_rank);
// Set every task's cost to est[t]; compute total, fair share, target and the items.
void task_plan_set_costs(TaskPlan *pl, const double *est);
void task_plan_print(const TaskPlan *pl);
void task_plan_free(TaskPlan *pl);

#endif
