# Measured results and open gates

Only cohorts with three independent output-certified allocations appear in performance PDFs. The manifest includes one-trial controls, aborted tests, preflights, and queued jobs. The profile tables select one median-wall allocation per cutoff and keep that trial's whole pipeline and all stage fields together.

## Matched yeast7 four-way ablation

All arms at f=100 matched the 332,904-row pristine 178afcb PAF and every normalized native producer range. On two nodes × four ranks per node, trials 62724095, 62733098 and 62733099 used the same eaa144c executable. The 64 MiB cap yielded seven epochs and at most two fill visits per anchor. Memory includes the operating system and reports the largest per-node sample.

| Mode | Wall s, median [range] | Peak node GiB, median [range] | Median peak rank GiB | Producer MiB/rank | Median node-hours |
|---|---:|---:|---:|---:|---:|
| Native RMA | 20.80 [19.64, 20.84] | 28.23 [26.32, 30.23] | 0.883 | 420.17 | 0.01156 |
| Native bounded | 22.70 [22.69, 23.18] | 27.66 [25.94, 30.23] | 0.627 | 63.02 | 0.01261 |
| SpGEMM RMA | 18.69 [18.66, 19.14] | 28.42 [26.70, 30.71] | 0.897 | 420.17 | 0.01038 |
| SpGEMM bounded | 21.72 [21.70, 22.19] | 27.56 [25.84, 29.95] | 0.633 | 63.02 | 0.01207 |

Producer storage fell 85.0% and median rank RSS fell about 29% for both kernels. Whole-node ranges overlap across all four modes. SpGEMM RMA had the lowest wall times. At this size the producer saving is a small component of total sampled node memory. Job 62724359 independently validated all four modes on primates4 f=10 against the corrected reference. Its higher bounded node peaks remain a single-allocation observation.

## Queue cost and MPI overhead

Jobs 62733115, 62733117 and 62733172 paired profile on/off runs using the same b89e511 binary and 64 MiB epochs. All paired PAFs were identical to the archive for that cutoff. Repeat 2 used profile-on first. The paired wall-time changes for f=50 were −9.02%, +6.88% and −6.59%; for f=100 they were +0.18%, −2.21% and −0.28%. These three pairs give no resolved positive timing penalty at the trial's noise level. The initial attempt to submit the third job hit the debug QOS submit limit before receiving a job ID. Job 62733172 was accepted once slots freed.

The predictor is the actual scheduled item's sum of capped band counts, including the scheduler's calculated block costs for a giant window. No post-alignment outcomes enter the estimate. The four-fifths training split fits median service seconds per cost unit; the remaining fifth holds out queue indices divisible by five within each epoch. The plotted y value is the measured reimport, sort and alignment interval including raw group extraction. It excludes one-sided fetching and whole-giant cleanup. Identity is the pair of global epoch first task and queue index.

| Metric, median-wall profiled trial 62733172 | f=50 | f=100 |
|---|---:|---:|
| Items / holdout items | 4,716 / 945 | 4,646 / 932 |
| Pearson / Spearman correlation | 0.234 / 0.408 | 0.289 / 0.410 |
| Absolute error, mean ms | 10.98 | 14.89 |
| Sum of absolute errors / sum of measured service | 73.1% | 63.1% |
| Overlap with measured slowest decile | 20.2% | 21.5% |
| Atomic claims / metadata gets / seed gets | 4,764 / 37,728 / 37,728 | 4,702 / 37,168 / 37,168 |
| Logical seed payload / remote portion, GB | 3.166 / 1.583 | 3.495 / 1.748 |
| Mean rank time in direct claim, index and seed calls and flushes, s | 0.118 | 0.125 |
| Mean worker alignment service per rank, s | 9.365 | 13.047 |
| Mean rank time in cleanup size exchange, s | 0.049 | 0.167 |
| Mean rank time in window release, s | 0.283 | 0.310 |

The scheduler sizes batches toward a target cost, causing many estimates to cluster while actual service varies. The largest held-out f=50 giant-window error was 171 ms observed versus 9.6 ms predicted. At f=100 the largest error was 174 ms versus 15.7 ms. The same pre-alignment cost can therefore hide large differences in sorting and alignment work. Keep the top residuals in `fig/cost_outliers.tsv`.

Remote fraction uses physical host placement and requested MPI payload bytes, including repeated halo data. The counters do not measure fabric bytes. The measured issue intervals include request setup software. Flush intervals include MPI completion and runtime bookkeeping. Direct RMA was about 1.3% and 1.0% of mean timed worker service, respectively, on this small matched placement. Those proportions do not extrapolate to human. The separate primates14 profile in PR #23 found that per-epoch arrival skew increased time inside the first cleanup collective by 472.12 s per rank at 128 MiB. That waiting is distinct from direct one-sided RMA or payload exchange.

## Human coverage

The historical 16-node f100 1 GiB and 4 GiB anchors are both exact against the saved 32-node native and SpGEMM controls. The 4 GiB anchor reached 137.33 GiB/node in 3,700.86 s, versus 114.82 GiB/node in 5,113.89 s at 1 GiB. The 1 GiB cohort now has three exact trials. The 4 GiB cohort now also has three exact trials. The f50 64/128-rank pilots now match exactly; the 256-rank pilot still needs to run. The coverage table records each outstanding experiment.

Ten additional repetitions are queued behind the pilot gates. They cover f50 at 16 and 32 nodes, f100 at 32 nodes, and f100 at 16 nodes with 8 and 16 GiB. These ten repetitions are about 170–250 projected node-hours. Already submitted human jobs account for about 200–300 more expected hours, plus planning time. Counts and time estimates depend on pilot elapsed results and their exact gates.

The 16-node f50 preflight 62733075 passed in 69 s. It matched 11,221,858,173 directed seeds from its independent census, required two epochs, and reached 78.20 GiB/node. Its modeled full-run peak was 165.42 GiB/node. Its largest worker item was 16,259,399 bytes. This smaller workload justifies considering an eight-node point to extend the scaling interval. Planning-only jobs 62738439 (f50) and 62738440 (f100) use eight nodes × eight ranks, the same 4 GiB allocation limit and the exact matching census. No full eight-node run has been submitted. The f50 16- and 32-node pilots retain a 2 h 15 min hard cap. Their backfill minimum was reduced to 30 minutes after the 16-minute eight-node pilot.

The single verified f100 full runs also support a human queue comparison from the original timers. The 1/4 GiB placements requested the same 12.650 TB logical payload and 162.6 MB metadata. Mean per-rank time for claim, index and payload combined fell from 25.11 to 13.00 s, while arrival skew fell from 1,827.78 to 515.78 s. Mean alignment service was approximately 1,957 and 1,955 s. The original human logs have aggregate issue-plus-completion times and no per-target payload accounting. The paired yeast traces supply the direct split and remote fraction without assuming they apply at human scale.

The f50 32-node preflight 62733076 matched the same directed seed total at 256 ranks, with two epochs, 61.80 GiB/node measured planning peak and a 160.48 GiB/node alignment model. The f50 eight-node preflight 62738439 also matched that seed total, with two epochs and 111.20 GiB/node measured during planning (187.56 GiB/node model). Full eight-node f50 pilot 62739306 completed in 16:16 allocated (951.01 s pipeline, 116.16 GiB/node, 25.886 GiB max rank RSS and 2.11 pipeline node-hours). It has a complete candidate PAF with 7,652,088 rows and SHA-256 `756ae36206a96d5ac16b6ce8086238057d7216cf25eb2c7561a4c101c254f7d6`. It matched the 128-rank f50 pilot 62733096 byte for byte and now counts as one certified trial. Repetitions 62740797 and 62740799 wait for that gate.

For f100, the 32-node × eight-rank preflight 62733077 passed in 5:41, with 14 epochs, 53.60 GiB/node measured planning peak and 185.69 GiB/node modeled full peak. The materialized model at this placement is 463.36 GiB/node before headroom, leaving only 13.01 GiB under the Slurm limit. Materialized scaling at this placement is omitted. The historical 32-node × four-rank controls remain available. The eight-node × eight-rank bounded plan 62738440 passed in 19:45, with 49 epochs, 110.91 GiB/node measured planning peak and 241.78 GiB/node modeled full peak. The full pilot is 62739996. The materialized producer payload alone is 1,368 GiB/node at eight nodes. No 64-node run is scheduled pending measured scaling results.

The f50 materialized model at 16 nodes is 95.17 GiB/node before headroom. Jobs 62738493, 62738494 and 62738496 are each a paired native and SpGEMM RMA control at that common placement. They wait for the cross-placement f50 PAF gate. Their budget field is inapplicable, and their measurements do not extend the streaming scaling line.

| New 16-node f100 budget | Preflight | Planned epochs | Planned max seed payload GiB/node | Measured plan peak GiB/node | Full alignment model GiB/node | Full pilot |
|---|---:|---:|---:|---:|---:|---:|
| 8 GiB/rank | 62733078 | 13 | 55.01 | 74.77 | 235.96 | 62733125 |
| 16 GiB/rank | 62733079 | 7 | 109.55 | 81.16 | 299.96 | 62733126 |

Both new plans matched all 128 producer counts in the independent census and kept the same halo-expanded worker gate. The modeled numbers include reserve assumptions and cannot substitute for the full pilots.

Collector **62745272** waits for the human trial roster to reach terminal states and refreshes the manifest and eligible figures under `$SCRATCH/pga-eval-62745272`. It verifies the 64-rank f50 candidate byte for byte against the certified 256-rank result. The two 1 GiB repetitions 62733092 and 62733093 passed against the full saved f100 PAF and completed in 1:26:05 and 1:25:54 allocated elapsed. Including 62694424, median pipeline wall was 5,113.83 s [5,102.88, 5,113.89], median sampled peak node memory 114.25 GiB [114.15, 114.82] and median peak rank RSS 23.327 GiB [23.260, 23.373]. Both 4 GiB repetitions completed with the same exact f100 PAF. The remaining human jobs await allocation or prerequisite correctness gates.

### Replicated initial human budget comparison

| Producer budget | Trials | Wall s, median [range] | Peak node GiB, median [range] | Peak rank GiB, median [range] | Epochs |
|---|---|---:|---:|---:|---:|
| 1 GiB | 62694424, 62733092, 62733093 | 5,113.83 [5,102.88, 5,113.89] | 114.25 [114.15, 114.82] | 23.327 [23.260, 23.373] | 102 |
| 4 GiB | 62723776, 62733094, 62733095 | 3,688.15 [3,684.25, 3,700.86] | 136.57 [135.90, 137.33] | 26.325 [26.293, 27.184] | 26 |

All six runs reproduced the complete 21,625,819-row human f100 PAF. At 4 GiB, median wall fell 27.9% with 22.32 GiB more peak memory per node. Median pipeline node-hours fell from 22.73 to 16.39. This is the better runtime/memory balance among the two tested budgets. The 8 and 16 GiB models have passed and their full pilots remain queued. The budget PDF contains only the replicated 1/4 GiB observations.

The f50 128-rank pilot 62733096 took 508.96 s through conversion and peaked at 83.07 GiB/node and 19.904 GiB rank RSS. Its 64-rank counterpart 62739306 took 951.01 s at 116.16 GiB/node. Direct `cmp` passed for all 7,652,088 rows, including duplicates. The implied 1.87× speedup is a two-pilot observation; neither placement yet has three trials. The full scaling plots require a second replicated node count.

### Updated pilot and repetition status

The f50 32-node pilot **62733124** matched the exact 7,652,088-row PAF and took 278.66 s at 71.24 GiB/node and 16.009 GiB peak rank RSS. The 8-node cohort **62739306, 62740797, 62740799** has all three exact trials, with median and range 953.10 [951.01, 954.08] s, 114.63 [109.39, 116.16] GiB/node and 26.08 [25.89, 26.45] GiB peak rank RSS. At 16 and 32 nodes the initial f50 trials completed and the remaining repetitions are queued. The native and SpGEMM 16-node f50 RMA jobs have the required comparison PAF.

The 8 GiB f100 pilot **62733125** matched the complete f100 PAF and the census. At 13 epochs it took 3,330.54 s, peaked at 163.56 GiB/node and 29.658 GiB/rank, and used at most 7,315.57 MiB of producer storage per rank. Pipeline cost was 14.80 node-hours. It was 9.7% faster than the 4 GiB median at 26.99 GiB more node memory. That pilot's 163.56 GiB peak is a measurement, while the 235.96 GiB result remains an admission model. Two repetitions are queued. The 16 GiB plan is validated and its pilot remains queued.

### Evaluation paused

File-backed job **62692862** was cancelled at the user's request after 39,629 allocated seconds on 32 nodes (352.26 allocated node-hours). Its last completed pipeline marker was task planning, followed by seed-file setup. It produced no validated PAF or performance trial. All unstarted evaluation jobs and both collectors are held. The remaining four f50 scaling repetitions are 62733318–62733321. Their pilot-based expected cost is about 10 CPU node-hours. The full f100 scaling and expanded 8/16 GiB sensitivity require a separate allocation decision.
