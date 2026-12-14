# M5 → M6 handoff

**Date:** 2026-12-14
**Status of M5:** analysis complete, awaiting review. **M6 is not started.**
**Companion documents:** [`02_roadmap_v01_to_v02.md`](02_roadmap_v01_to_v02.md) (M5 outcome entries), [`m5_checksums.sha256`](m5_checksums.sha256)

This document exists for one purpose: to carry forward the three findings that
bear on M6 and M7 more than the criterion verdicts do. Every figure here is
taken from `data/interim/lineage/sketch_full/cluster_summary.json` and
`results/tables/lineage_validation_full.txt`, not from recollection.
`scripts/verify_m5_consistency.py` checks that those records and the roadmap
still agree; run it before trusting anything below.

**The settled result.** Average-linkage clustering of mash distances at
**0.007500** over 8,144 isolates: 570 lineages, largest 736 (9.0%), 195
singletons (2.4%), AMI against sequence type 0.8699, ARI 0.8296. Assignments
reproduce byte-identically across independent processes. Four of six registered
criteria passed outright; no criterion failed.

---

## 1. The QC gate is phenotype-biased

| phenotype | measured | passed | failed | fail rate |
|---|---|---|---|---|
| resistant | 3,291 | 3,274 | 17 | **0.52%** |
| susceptible | 4,881 | 4,872 | 9 | **0.18%** |

QC failure, resistant against susceptible: **OR 2.81, 95% CI [1.25, 6.31],
Fisher's exact p = 0.0145**, over 8,172 isolates.

**Why this is the most consequential finding in M5.** The interval excludes 1,
so this is not a caveat about power — it is a measured association. Resistant
isolates are removed from the evaluated population at roughly three times the
rate of susceptible ones, which means the population every downstream model is
trained and tested on has been filtered in a way that correlates with the label
being predicted.

The pilot could not have found this. Its equivalent test gave OR 5.05 with an
interval reaching 46.87 (p = 0.1773) on five QC failures — consistent with
anything from no bias to a very large one. Only the cohort's 26 failures across
8,172 isolates resolve it.

**What M6 and M7 must do with it**

- Do not treat the 8,144 as a random sample of the 8,172. It is not.
- Any performance figure computed on QC-passing isolates alone carries this
  selection. State it wherever such a figure is reported.
- The absolute effect is small in counts — 26 exclusions total — so the
  practical distortion may be minor. That is a quantitative question and should
  be answered, not assumed: the honest statement today is that the gate is
  biased and the magnitude of its downstream effect is unmeasured.
- A sensitivity analysis that relaxes the contig threshold cannot currently be
  run at cohort scale: the distance matrix holds QC-passing isolates only, so
  relaxing the cut would require re-sketching genomes never sketched. If that
  analysis is wanted, it has to be planned into M6's annotation pass, not
  bolted on afterwards.

---

## 2. C4 is qualified: containment does not hold

**49 of 1,063 sequence types are split across lineages** — 4.6% of sequence
types, but covering **1,880 of 8,144 isolates (23.1%)**. A split ST reaches a
median of 2 lineages and at most **32**.

The other direction is unchanged in character: 204 of 570 lineages merge
sequence types, with one ST accounting for a median 67% of each lineage's
isolates (quartiles 50–83%) — the shape of coarsening, a dominant ST with a
tail of rare ones, rather than large STs fused together.

> **These figures were corrected on 2026-12-14.** The first cohort audit
> counted MLST's untyped group (62 isolates it could not type) as a sequence
> type, giving 50 of 1,064, 23.8% of isolates, 209 merging lineages, and a
> worst case of 45 lineages that was the untyped group's scatter rather than
> any real ST. The dominant-ST share is unchanged, the C4 verdict is unchanged,
> and the pilot was never affected. See [`04_m5_review.md`](04_m5_review.md).

**Why the two directions are not symmetric.** A lineage containing several
sequence types is what a lineage *is*; a clonal complex properly contains
related STs, and AMI penalises that correct coarsening. A sequence type split
*across* lineages is the partition cutting through a unit MLST calls one thing,
and that is what the criterion tested. On the pilot not one of 62 STs was
split, so this is new at scale and is not a restatement of the pilot's result.

**What is not known.** Whether each split is a real violation or an artefact of
cutting a continuous distance at a single threshold. The audit does not claim
either way, and neither should M6.

**What M6 and M7 must do with it**

- A lineage-aware split does **not** guarantee sequence-type separation. Nearly
  a quarter of isolates belong to an ST that appears in more than one lineage,
  so holding out a lineage can leave close relatives of held-out isolates in
  training.
- If the M7 claim is about generalising to unseen population structure, that
  claim needs either ST-level holdout as well, or an explicit statement that
  lineage holdout is the weaker guarantee it actually is.
- Checking whether particular merges correspond to named clonal complexes is a
  manual step and **has not been performed** at this scale. No such
  correspondence is claimed anywhere in the M5 outputs.

---

## 3. C6's crude and stratified estimates oppose each other

| | odds ratio | 95% CI | p | population |
|---|---|---|---|---|
| **Registered (crude 2×2, Fisher's exact)** | 0.84 | [0.59, 1.18] | 0.3582 | 8,144 |
| **Mantel–Haenszel, stratified by ST** | **2.13** | **[1.05, 4.30]** | **0.0430** | 7,510 in 491 strata |

Crude 2×2: worst contig quartile 43 singleton / 2,009 clustered; rest 152
singleton / 5,940 clustered.

**They sit on opposite sides of 1.** Within sequence types, more fragmented
assemblies are *more* likely to be singletons. Across the whole cohort they
appear *less* likely. The structure producing this reversal is that a rare
sequence type supplies singletons whatever their assembly quality, and those
isolates are not especially fragmented — the crude comparison mixes "singleton
because rare" with "singleton because fragmented".

**The registered criterion was not rewritten.** C6 tests the crude table by
Fisher's exact test and still does, with the same statistic and p-value it has
always produced. Changing it after seeing which version returns a significant
answer is how a preregistration stops meaning anything. The consequence,
stated in the audit: C6's recorded verdict of *not demonstrated* **understates**
the evidence for an association rather than overstating it.

Note also that the crude interval still admits a 1.7-fold association in the
protective direction. "Not demonstrated" means the test failed to resolve the
question, not that there is no effect.

**What M6 and M7 must do with it**

- Treat fragmentation as plausibly associated with singleton status, on the
  stratified estimate — not as ruled out by the crude one.
- 195 singletons cannot serve as held-out lineages. M7's fold construction has
  no stated rule for them yet, and whichever rule is chosen interacts with this
  finding: if singletons are partly an assembly-quality artefact, dropping them
  removes quality-correlated isolates, and keeping them puts unpooled isolates
  in folds.
- Which of the two estimates should govern a downstream decision is **not
  settled** by M5 and is listed among its unresolved questions.

---

## Carried-over limitations, not new findings

These were recorded in M5 and remain true; they are repeated here only so M6
does not rediscover them.

- **The threshold-selection procedure is not preregistered.** It was written
  alongside the pilot analysis and is documented retrospectively in
  `configs/lineage.yaml` under `stage_2_record`. Deterministic and fully
  specified, but not pre-specified.
- **The selection objective maximises agreement with MLST**, so the lineages are
  partly a restatement of sequence types rather than independent population
  structure. This matters directly to any claim about generalising to unseen
  structure.
- **C1's determinant labels come from the AMR Portal cache**, not this project's
  own AMRFinderPlus run, which covers the pilot only. A known and quantified
  substitution (M4 measured median Jaccard 0.83 for AMR elements, ours finding
  more), and 33 isolates in the clustered population were never annotated by
  that source at all — for those, a `false` in `carries_target_determinant` is
  absence of a record, not evidence of gene absence.
- **Phylogroup assignment is deliberately omitted**, so MLST is the only
  biological cross-check.
- **Pilot lineage labels do not carry over.** `L001` in the pilot and `L001` in
  the cohort are different groups.

---

## What M6 inherits, concretely

Annotating the full cohort with AMRFinderPlus is the M6 task (~21 h measured).
Two notes that follow from M5 rather than from M6 planning:

1. The assemblies are staged on the WSL filesystem at
   `~/amrtrace/data/raw/genomes`, verified byte-identical, and recorded in
   `configs/amrfinder.yaml` under `staged_inputs`. **Nothing reads it**, and the
   measured benefit is about 0.1% of the annotation run, so there is no speed
   reason to switch the path. Re-verify before any use: nothing keeps the copy
   in step with the source, and identical filenames make a stale copy fail
   silently.
2. Once the cohort is annotated, C1 can be re-tested on this project's own
   determinant calls rather than the portal's. That is the one M5 limitation
   M6 removes as a by-product, and it is worth doing explicitly rather than
   leaving the substitution in place.
