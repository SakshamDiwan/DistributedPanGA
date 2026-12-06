# Giglio manuscript completion checklist

The numerical snapshot comes from the final-evaluation inventory at ef20694. Later native human measurements enter after certification. The manuscript preserves the original LaTeX template, bibliographic entries, author order, work split and AI disclosure.

## Figure and experiment map

| Manuscript element | Inputs and certification | Work remaining |
|---|---|---|
| Pipeline and live-set diagrams | Editable report/fig/pipeline-current.tex and epoch-lifetimes.tex. Dynamic scheduler at f342355, bounded scheduler in PR #23 and both seed providers in PR #25. | Confirm terminology and stage endpoints with both developers before submission. |
| Four-way yeast7 ablation | yeast7_four_way_ablation.pdf. Jobs 62724095, 62733098, 62733099. Three matched eaa144c allocations and exact pristine PAF. | The measured figure is complete. |
| Human budget trade-off | human_budget_sensitivity.pdf. 1 GiB jobs 62694424, 62733092, 62733093 and 4 GiB jobs 62723776, 62733094, 62733095. Exact distributed PAF. | Keep 8 GiB job 62733125 as a single pilot and 16 GiB as planning only. |
| Cost prediction | predicted_vs_actual_queue_cost.pdf. Paired tracing jobs 62733115, 62733117, 62733172. Median trial and held-out queue-item evidence in fig/. | Keep calibration and claims scoped to this placement. |
| RMA and synchronization | mpi_rma_and_synchronization.pdf. The same paired trials. Primates14 job 62711683 and human timelines support interpretation. | Use the median certified trial for any additional human stage panel. Keep requested MPI bytes and collective waiting distinct from physical network traffic. |
| Historical default-cutoff figures | Original report/fig/strong_scaling.pdf and vs_fastga.pdf, with matching legacy tables. Included in the appendix with their original timing and reference boundaries. | Preserve their historical labeling. |
| Human rank sensitivity table and proposed panel | Existing 128-rank SpGEMM cohort, native 128-rank plan 62759289 and conditional jobs n128-pilot, n256-plan, n256-pilot, s256-plan and s256-pilot. | Insert certified rows with full PAF equality, epoch count, worker envelope, sampled node peak, RSS, stages and allocated elapsed. Highlight the 128-rank build difference and the matched-build 256-rank kernel comparison. |
| Human f50 end-to-end scaling panel | Existing bounded SpGEMM 8/64 cohort has three repetitions. 16/128 and 32/256 each have one exact pilot at fixed 8 ranks/node and 4 GiB/rank. | Freeze the kernel, density and budget. Under the original series, the four 16/32-node repetitions complete coverage. Any different series uses its own comparable trials. |
| Human f100 end-to-end scaling panel | Existing bounded SpGEMM 16/128, 4 GiB cohort has three exact repetitions. 32/256 planning exists for the original placement. | Freeze the configuration using the pilots. Obtain three exact comparable observations at every plotted node count. |
| Peak total-node memory versus scale | Use the same exact trials as the corresponding scaling panels. | Show sampled total node peaks and observed variability. Label rank RSS separately. Report model projections separately. |

The four current vector evaluation plots have editable generation code in make_figures.py. The two historical plots are generated from the original LaTeX timing tables by report/fig/make_report_figs.py. Insert the final vector panels via report/sec/pending-evaluation.tex.

## Claims requiring verification

- Choose the human kernel and density using whole-pipeline time, sampled memory, exactness and node-hours. The 128-rank comparison crosses an executable revision. Use a genuinely matched comparison to attribute a small effect to the kernel.
- Require three independent exact trials at each f50 and f100 scaling point. Hold ranks/node, CPU binding, budget/rank, code, oracle and timing protocol fixed within each curve. Holding rank count fixed while changing nodes is a placement experiment.
- The human f100 reference is the complete cross-kernel DistributedPanGA output. A certified independent standalone FastGA output at the same cutoff is still missing. Human f50 evidence is also distributed. The primate references carry the documented self-straddle correction.
- Obtain the original log, binary SHA, source revision, input fingerprint, timing boundary, sampled node peak and exact PAF validation for historical job 62268363 before using its roughly 21-minute timing in a controlled comparison. The current Slurm record verifies a 512-rank step and core binding.
- Determine whether human rank skew and halo requests explain remaining runtime differences after controlling for kernel, density and budget. The direct RMA timing and cost calibration come from yeast, with cleanup corroboration on primates14.
- Assess biological accuracy separately before making claims about homology, variant discovery or graph quality. Exact PAF agreement measures computational reproducibility.

## Final editing and artifacts

- [ ] Refresh the trial inventory with certified human job IDs, executable/input/output fingerprints, placements, runtimes, memory, stages and resource costs.
- [ ] Generate human rank-density, scaling and peak-memory vector panels from the saved evidence. Confirm all numerical claims against the input trial table.
- [ ] Replace the pending table and panel in sec/pending-evaluation.tex. Update the interpretation, abstract and conclusion after the evidence is fixed.
- [ ] Archive the software version and reproducibility artifacts for the final availability statement. Confirm author details and the work split. The generative AI disclosure remains verbatim for the authors to update.
- [ ] Check the final Bioinformatics format and length. The present draft uses the existing Springer Nature class. Move legacy figures and expanded provenance to supplementary material if needed.
