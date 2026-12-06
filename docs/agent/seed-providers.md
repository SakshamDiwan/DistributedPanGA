# Seed providers for bounded alignment

The scheduler on PR #23 consumes counts and diagonal-band costs for complete directed contig-pair tasks. It packs whole batches and giants into epochs, fills a producer-local window, and builds the original queue with adjacent halos. The native adapter's cumulative prefix counts locate k-mer runs. They contain no index from a contig pair or anchor to its occurrences. Running the adapter merge once per epoch with an output filter would still traverse the complete candidate space.

The native merge already computes one accepted adaptive-prefix row at a time. Its `suf1`, `low`, and `hgh` point into a copy of one complete prefix run. Map them back to absolute indices in the immutable adapter entries immediately after the native frequency and anchor-mask checks. Two row-only walks reuse the rank-local native prefix cache. The first counts accepted rows per anchor and the second writes directly into the exact-sized index, in increasing occurrence order within each anchor. Both walks still inspect LCPs and perform the native cutoff lookahead. They skip the loop that emits or counts partner pairs. The existing native count pass remains the input to the scheduler and provides an independent check on regenerated task sizes.

Both bounded providers use a 16-byte descriptor with the occurrence index and relative interval, plus a depth byte per input occurrence. The sparse provider derives these from the existing factors and releases its interval lists once the descriptor index exists. The native provider derives them directly from the native LCP traversal. Each retains one adapter and one anchor index. There is no seed-pair index. The native prefix cache is transient and released before the distributed band histogram. Mask filtering on partners, task indexing, diagonal conversion, and serialization use the existing bounded row expansion for either provider.

The provider supplies count, bounded-index preparation, band enumeration and fill. The scheduler owns task order, count-checked cursors, budgets, queue publication and giant cleanup. An epoch visits only its indexed anchors. A boundary anchor may be visited by adjacent epochs subject to the existing replay limit. Within any given task, rows and their partner intervals expand in the same order as the native materialized traversal. The integrated validation checks producer counts, ordered band/halo ranges, and complete PAF multisets before considering larger datasets.

The human 4 GiB comparison uses the earlier immutable PR #23 executable. It isolates the producer budget from this provider change.

## Matched fixture validation

Job **62724095**, revision eaa144c, ran all four modes on the same two CPU nodes. Small6 used two ranks at f=10 with a 32 KiB bounded budget. Yeast7 used eight ranks at f=100 with a 64 MiB budget. Placement used block rank assignment and core binding in both cases.

| Dataset | Provider and storage | Wall s | Peak node GiB | Peak rank GiB | Producer MiB/rank | Epochs | Node-hours |
|---|---|---:|---:|---:|---:|---:|---:|
| small6 | Native RMA | 1.67 | 25.46 | 0.275 | 0.05 | 1 | 0.00093 |
| small6 | SpGEMM RMA | 1.46 | 25.37 | 0.277 | 0.05 | 1 | 0.00081 |
| small6 | SpGEMM bounded | 1.46 | 25.37 | 0.280 | 0.03 | 2 | 0.00081 |
| small6 | Native bounded | 1.93 | 25.37 | 0.276 | 0.03 | 2 | 0.00107 |
| yeast7 | Native RMA | 19.64 | 28.23 | 0.887 | 420.17 | 1 | 0.01091 |
| yeast7 | SpGEMM RMA | 18.69 | 28.42 | 0.898 | 420.17 | 1 | 0.01038 |
| yeast7 | SpGEMM bounded | 22.19 | 27.56 | 0.633 | 63.02 | 7 | 0.01233 |
| yeast7 | Native bounded | 22.70 | 27.66 | 0.628 | 63.02 | 7 | 0.01261 |

Node-hours are pipeline wall time times allocation nodes. Node peaks include the operating system; all modes ran on the same hosts in sequence, one trial each. Small6 memory and runtime differences are dominated by baseline memory and launch overhead.

Every arm matched the complete pristine standalone FastGA 178afcb sorted PAF from 62711840, with 24 small6 rows and 332,904 yeast7 rows including duplicates. All normalized per-producer task and halo ranges matched native RMA. Each kernel generated 13,930 and 387,984,509 directed seeds, respectively. The yeast7 native index used 130.04 MiB/rank at most, versus 129.80 MiB for SpGEMM. It took up to 0.44 versus 0.10 s per rank to build. The yeast7 bounded modes both required at most two visits per anchor, and the mean rank time in the initial cleanup exchange was 0.168 s for native and 0.166 s for SpGEMM. In materialized modes it was at most 0.003 s. The native bounded mode reduced peak rank RSS by 29.2% versus native RMA and added 15.6% wall time, with a 2.0% decrease in sampled node peak.

Primate PAF gates use the independent FastGA reference with the historical self-alignment correction. The pristine 178afcb primates4 reference has 218 original-only and 602 corrected-only rows. Primates14 has 528 and 1,654 respectively. These differences predate both the current provider change and the ONE sanitizer guards. See [reference provenance](streamed-seed-groups.md#independent-fastga-comparison).

### Ordered wire regression

`make test-native-seed-rows` passed eight local cases, including zero output, strict f=10/50/100 cutoff boundaries, nested prefixes, exact duplicate payloads, both orientations and masks. The test takes the actual native materialized merge as its oracle. It checks each task count and compares ordered bytes from the sparse product and the native row provider with task ranges that can split an anchor. It compared 16,698 seed records per implementation and also passed ASan/UBSan.

### Reproduce

Use `jobs/spgemm/stage-build.sh` to stage an immutable CPU build. Archive the same revision's `jobs/spgemm` beneath a unique scratch directory, export `PGA_BUILD` and `PGA_CONTROLS` to these directories, and submit `17_seed_providers.sbatch` from `$HOME/pga-jobs/spgemm`. The optional `primates4` argument uses 16 ranks on one node with a 256 MiB budget. Submit that mode with `-N1 --ntasks-per-node=16 -c16`. Set `PGA_SAN_BUILD` to a matching staged ASan/UBSan build to gate the primate trial with native bounded small6. The script verifies source-independent complete PAFs and exact producer range catalogs. The profile helpers `epoch_metrics.py`, `epoch_stages.py`, and `epoch_profile.py` read the saved artifacts.

### Primates4 and sanitizer

Job **62724359** passed ASan/UBSan on the new native bounded small6 path before the four primates4 arms. The sanitizer run used the same revisions and options as the fixture job, with address and undefined-behavior checks, the existing packed-record alignment exemption and MPI leak detection disabled. It matched all 24 pristine PAF rows. Primates4 ran f=10 on one CPU node × 16 ranks, with a 256 MiB producer cap and at most two fill visits per anchor.

| Provider and storage | Wall s | Peak node GiB | Peak rank GiB | Producer MiB/rank | Epochs | Node-hours |
|---|---:|---:|---:|---:|---:|---:|
| Native RMA | 64.40 | 50.93 | 4.520 | 739.59 | 1 | 0.01789 |
| SpGEMM RMA | 63.22 | 51.69 | 4.514 | 739.59 | 1 | 0.01756 |
| SpGEMM bounded | 77.20 | 57.13 | 4.520 | 231.33 | 4 | 0.02144 |
| Native bounded | 79.18 | 58.08 | 4.522 | 231.33 | 4 | 0.02199 |

All modes matched 1,547,869 corrected-reference PAF rows (SHA-256 `85ccec8e73e51c48d428054cfaf4750f5e39a37ea4280dca8786a89ff6340698`), 1,117,927,570 directed seeds and every normalized producer range. Native index construction took 1.63 s on the slowest rank, versus 0.48 s for SpGEMM. The measured descriptor and depth capacity across all 16 ranks was 7.36 GiB for either provider. It remains live alongside the adapter, shared genome and worker buffers. Both bounded modes peaked around alignment and cleanup of the third epoch. The largest within-host increase over startup was **30.33 / 30.14 GiB** for native / SpGEMM bounded, versus **26.04 / 25.84 GiB** for native / SpGEMM RMA. The producer reduction alone does not predict total memory savings.

Mean cumulative time in the first cleanup exchange was 1.97 / 1.94 s for native / SpGEMM RMA and 9.14 s for both bounded modes. Owner cleanup CPU stayed near 0.09 s. The similar increase in queue-arrival skew supports smoothing the per-epoch load or reducing epoch count when more producer memory is available. RMA gave the best measured runtime and total memory on this placement. The native bounded provider establishes that the scheduler can consume either kernel. Scaling the native provider to human would add a slower native count and index pass, with no measured memory advantage over bounded SpGEMM.

## Human 4 GiB storage comparison

Job **62723776** uses PR #23 commit ecc6efd, the executable from the 1 GiB run. It runs on 16 CPU nodes with eight ranks and 32 logical CPUs per rank. The submitted time limit is three hours with a 2 h 15 min backfill minimum. Admission compares the immutable executable with preflight 62716729, checks the live memory ceiling and requires at least 32 GiB headroom over the 203.96 GiB/node model. The batch checks scratch quota and available disk, then keeps the live node memory reserve guard from the 1 GiB run. The worker item limit is the census maximum of 1,048,049,704 bytes.

After alignment, the batch checks each rank's 26 epoch sizes and the complete queue statistics against the preflight and census. It sorts all 128 PAF shards, including duplicate rows, and must pass byte-for-byte comparison against 62694424 and 62692860. The native RMA run 62692861 previously matched the latter exactly. The saved independent human FastGA fixture is f=10. The human comparison uses these exact DistributedPanGA controls.

To reproduce the 4 GiB submission for a new experiment, archive the `jobs/spgemm` helpers from this branch to a scratch directory and export `PGA_CONTROLS` to that copy. Stage `10_human_bounded.sbatch` in the execution directory. Use the following paths and job options:

```bash
export PGA_BUILD="$SCRATCH/pga-spgemm-build-$(git rev-parse ecc6efd)"
export PGA_PLAN_DIR="$SCRATCH/pga-spgemm-62716729"
export PGA_32_DIR="$SCRATCH/pga-spgemm-62692860"
export PGA_1G_DIR="$SCRATCH/pga-spgemm-62694424"
cd "$HOME/pga-jobs/spgemm"
sbatch --job-name=pga-human-4g --time=03:00:00 --time-min=02:15:00 10_human_bounded.sbatch 4294967296
```

### Human epoch imbalance

The archived 1 GiB job had 467–2,575 queue items per epoch (median 757), and every one of the 128 ranks claimed at least one item in all 102 epochs. The cumulative mean arrival-skew proxy was 1,827.78 s. The ten most skewed epochs contributed 590.59 s, about one third. In the first epoch, the slowest worker was active for 153.68 s versus a mean of 24.98 s across ranks. The queue provides work to every rank, but long items keep the last ranks active after others finish. The 4 GiB trial examines whether fewer epoch boundaries improve this balance on the full workload. The policy is the same within each published epoch, and its measured proof on primates14 comes from the matched 512 MiB profile in PR #23.
