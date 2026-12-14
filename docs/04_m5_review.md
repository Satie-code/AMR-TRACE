# M5 review — draft for the reviewer

**Date:** 2026-12-14
**Reviewing:** tag `m5-complete`, commit `94671b6`
**Status:** DRAFT. Prepared for review, not a review verdict.

> **Conflict of interest, stated up front.** I produced the work this document
> assesses. A self-assessment is not an independent review, and the usual
> failure mode is that it reads as advocacy. I have tried to counter that by
> grounding every claim in a named artefact and by leading each answer with the
> strongest objection rather than the strongest defence. Where I could check a
> figure independently I did, and **one such check found a defect in the
> reported C4 figures — see Q2 — which had propagated into all four records.**
> Treat the objections as the useful part and the verdicts as proposals.

Answers to the four questions posed for the M5 gate.

---

## Q1. Is the selected lineage method defensible?

**Proposed answer: defensible as a documented, reproducible choice; not
defensible as an independently validated one. The distinction matters and the
project should not claim the stronger version.**

### The objection that matters most: the objective is circular with C4

The selection procedure (`configs/lineage.yaml`, `stage_2_record`) filters the
180-setting grid by the registered C2 thresholds, then **takes the setting with
the highest adjusted mutual information against MLST sequence type**.

C4 then grades the result on *concordance with MLST sequence types*.

So the operating point was chosen to maximise the quantity that one of the six
criteria uses to judge it. AMI 0.8699 is not independent evidence that the
lineages are biologically sound; it is close to a restatement of the selection
objective. This does not invalidate C4 — the *containment* direction C4 tests
is not what the objective maximises, and that direction is where C4 found
trouble — but it does mean:

- the 0.8699 figure should never be reported as validation;
- the lineages are, by construction, partly a restatement of sequence types,
  which bears directly on any M7 claim about generalising to *unseen population
  structure*, since the structure is substantially the MLST structure;
- a reviewer should read C4's qualification as the informative part of C4 and
  the AMI as near-tautological.

This is recorded in the existing limitations, but it is listed there among
several caveats rather than identified as the central one. I think it is the
central one.

### What is genuinely defensible

- **The algorithm class is appropriate and the invalid options were excluded
  for a stated reason.** Only single, average and complete linkage were
  considered; ward, centroid and median are absent because they assume
  Euclidean coordinates mash distances do not provide. That is a correctness
  constraint, not a preference.
- **The procedure is fully specified and deterministic.** 60 thresholds from
  0.000500 to 0.030000, three linkages, one `scipy` linkage per method reused
  across thresholds. Tie-breaking resolves to single before average before
  complete and to the lowest threshold — and this was **verified empirically**,
  by constructing an all-equal sweep and observing where the argmax landed,
  rather than taken from documentation.
- **It is reproducible in the strict sense.** Byte-identical assignments across
  independent processes with randomised hash seeds (C3).
- **The selected point is not fragile.** 135 of 180 settings satisfied
  registered C2, and the recorded sensitivity point (0.011500 → 193 clusters,
  AMI 0.7338) also satisfies it. The choice is a maximum within a broad
  admissible region, not a knife-edge.

### The remaining weaknesses, plainly

1. **Retrospective, not preregistered.** `stage_2_record` says so in its own
   first line: Stage 1 registered the criteria and selected no method; the
   Stage 2 registration was written after the pilot. The record is honest about
   being the weaker claim, and no full-cohort result informed it. But it is the
   weaker claim.
2. **Tie-breaking is deterministic but arbitrary** — an artefact of pandas
   `idxmax` ordering, not a principled preference. It did not bind here, but it
   would decide silently if it ever did.
3. **No independent method comparison at cohort scale.** PopPUNK was rejected
   on the pilot (55.8% singletons). Nothing independent was run on the 8,144.
   So "average linkage at 0.007500 is the best choice" is supported *within the
   grid* and not against a different family of methods.
4. **The threshold is unitless and uncalibrated.** 0.007500 mash distance is
   not tied to any external definition of a lineage (no ANI cutoff, no
   phylogroup check — the latter deliberately omitted), so the partition is
   internally coherent but externally unanchored.

---

## Q2. Did the registered criteria actually pass?

**Proposed answer: four passed outright, one is qualified, one is recorded as
pass-but-not-demonstrated. None failed, and none was altered. But "no failure"
is weaker than "the questions are settled", and in C4's case the reported
figures are wrong.**

| | verdict | is the pass real? |
|---|---|---|
| C1 label leakage | pass | **Yes — strongest result in the set** |
| C2 structure | pass | Yes, with a wide margin |
| C3 reproducibility | pass | Yes, in the strict byte-identical sense |
| C4 biological plausibility | qualified | Verdict right, **figures wrong** |
| C5 confounding | pass | Yes, with a caveat the audit states |
| C6 fragmentation | pass (not demonstrated) | Test ran as registered; question unresolved |

### A DEFECT IN THE REPORTED C4 FIGURES

**The C4 analysis counts MLST's "untyped" group as a sequence type.**

`data/processed/lineage_assignments_full.csv` holds 1,064 distinct values in
`sequence_type`, of which one is `-`: 62 isolates MLST could not type.
`evaluation_summary.json` records `n_distinct_st: 1063`, correctly excluding
it. C4 uses 1,064.

Because those 62 untyped isolates are unrelated to each other, they scatter
across **45 lineages** — and that is the "at most 45" reported as the worst
split sequence type. It is not a sequence type, and its scattering is expected
rather than a containment violation.

| | as reported | corrected |
|---|---|---|
| STs split | 50 of 1,064 | **49 of 1,063** |
| isolates affected | 1,942 (23.8%) | **1,880 (23.1%)** |
| maximum lineages for one ST | **45** | **32** |
| lineages merging >1 ST | 209 of 570 | **204 of 570** |

Computed directly from the assignments table, independently of the audit code.

The merge direction was not in this table when the review was first drafted;
applying the fix surfaced it. Five lineages counted as "merging sequence types"
only because an untyped isolate sat beside a real ST, and one lineage consists
of untyped isolates alone. The dominant-ST share is unaffected (median 67%,
quartiles 50–83% either way), so the characterisation of merges as coarsening
rather than fusion stands on its own.

**What this does and does not change.** The C4 verdict stands: 49 genuine
sequence types are still split, still 23.1% of isolates, still a real
containment failure, and "qualified" is still right. The headline figures are
modestly overstated and the single most dramatic number in the M5 reporting —
one ST across 45 lineages — is an artefact of treating "untyped" as a type.

**Where it propagated, and what was done about it.** The figures appeared in
`results/tables/lineage_validation_full.txt` (6 places),
`docs/02_roadmap_v01_to_v02.md`, `docs/03_m5_to_m6_handoff.md` and the
`m5-complete` tag message.

**Corrected on 2026-12-14**, on the instruction that the next stage should not
be built on figures already known to be wrong. `containment()` in
`scripts/15_lineage_validate.py` now excludes MLST's untyped markers from the
inner groups, and takes the outer denominator before that exclusion so that
"N of 570 lineages" keeps counting every lineage. The audit, roadmap and
handoff were regenerated or edited; the verdicts, the gate arithmetic and every
other section of the audit are byte-identical.

The `m5-complete` tag is deliberately **left as it was**. It records the state
that was examined, including this defect, and rewriting it would destroy the
evidence that the review found something. The corrected record carries its own
reference instead.

The pilot audit regenerated byte-identical, because the pilot had no untyped
isolates — which is also why the defect survived the pilot's review and only
appeared at cohort scale.

### On the other five

- **C1 is the one to trust.** The pre-registered concern was that shared
  accessory content would draw determinant-sharing isolates together. Overall
  they *are* slightly closer (P = 0.5604), which population structure predicts
  — but **within a sequence type the association reverses**: sharing pairs are
  further apart (P = 0.2957), across 706,535 pairs spread over 491 sequence
  types with the largest supplying 36%. Holding ancestry approximately constant
  is the right test, it had the power the pilot's 117 pairs lacked, and it
  refuted the concern rather than confirming it. The audit records it as a
  refuted expectation rather than quietly dropping it, which is the correct
  handling.
- **C2 passed on the registered thresholds**, not the supplementary ones:
  largest cluster 9.0% against ≤50%, and 213 clusters of five or more against
  ≥5. The supplementary C2_S block is explicitly marked as not governing the
  gate and was not used in selection. That separation held.
- **C3's pass is narrow but real.** It establishes that the pipeline is
  deterministic, not that the lineages are correct.
- **C5 is honest about its own limits.** AMI(lineage, source) 0.1940 is 22% of
  the ST agreement and **not zero**, and the audit says so: a lineage-held-out
  evaluation still carries some source separation. Across all 180 settings
  AMI(lineage, phenotype) never exceeds 0.0499, so the weak phenotype
  association is a property of the data, not of the chosen cutoff. The
  source–phenotype confounding in the cohort itself remains, and is correctly
  deferred to M7 rather than claimed away.
- **C6's label is the most misleading thing in the report**, through no fault
  of the analysis. "pass (not demonstrated)" means the registered crude test
  returned OR 0.84 with CI [0.59, 1.18] and did not resolve the question. The
  ST-stratified estimate points the other way (2.13, CI [1.05, 4.30]). The
  criterion was deliberately not rewritten after seeing which version was
  significant, which is correct preregistration discipline, and the audit
  states that the verdict therefore *understates* the evidence. A reader
  skimming verdicts will take "pass" at face value.

---

## Q3. Which questions remain unresolved?

Ordered by how much they bear on M7.

1. **The C4 reporting defect above** — needs a decision on whether to correct
   the preserved artefacts.
2. **Whether the 49 genuine ST splits are real or threshold artefacts.** C4
   measures that containment fails; nothing establishes whether a given split
   reflects true divergence within an ST or a single global cutoff slicing a
   continuous distance. Until this is known, the size of the problem for
   lineage-aware splitting is not known either.
3. **Which C6 estimate should govern a downstream decision.** Crude and
   stratified oppose each other. M5 does not settle it, and the choice changes
   how singletons are treated in M7 folds.
4. **The downstream magnitude of the phenotype-biased QC gate.** The bias is
   established (OR 2.81, CI [1.25, 6.31]). Its effect on a model trained on the
   survivors is unmeasured. The sensitivity analysis that would bound it cannot
   currently be run: the distance matrix holds QC-passing isolates only, so
   relaxing the contig cut needs genomes that were never sketched.
5. **The circularity in Q1.** Unaddressed, not merely unresolved. Nothing in
   M5 breaks the dependence of the lineage definition on MLST.
6. **No independent method comparison at cohort scale.**
7. **How the 195 singletons enter M7's folds.** No rule stated, and the rule
   interacts with (3).
8. **C1 rests on portal labels, not this project's own annotation**, with 33
   isolates in the clustered population never annotated by that source. M6
   removes this limitation as a by-product; until then a `false` in
   `carries_target_determinant` can mean "no record" rather than "no gene".

---

## Q4. Is the cohort ready for M6 modelling?

**Proposed answer: ready for M6 as scoped. Not ready to carry the M7
generalisation claim in its current framing.**

**Ready for M6 (annotating the 8,144 with AMRFinderPlus).** M6 is a mechanical
step over a population that is now defined, reconciled and reproducible. It
depends on none of the unresolved questions above, and it *removes* item 8 by
replacing portal labels with this project's own determinant calls. The
reconciliation balances exactly — 8,172 → 8,170 verified → 8,144 clustered, 0
unassigned — and the inputs are checksummed. Nothing argues for delay.

**Not ready for the M7 claim as framed.** The claim M5 exists to support is
that a lineage-aware split measures generalisation to unseen population
structure. Three findings weaken that:

- Lineage holdout does not imply sequence-type separation. 23.1% of isolates
  sit in a sequence type that appears in more than one lineage, so holding out
  a lineage can leave close relatives in training. The guarantee is weaker than
  the phrase "lineage-aware split" suggests.
- The lineages are partly a restatement of MLST by construction (Q1), so
  "unseen population structure" partly means "unseen sequence types" — a
  narrower and more circular claim than intended.
- The evaluated population is phenotype-filtered (QC bias), so even a correct
  split measures generalisation within a biased sample.

None of these is fatal and none requires redoing M5. They require M7 to state
a weaker, accurate claim, or to add ST-level holdout alongside lineage holdout.

**Recommendation:** proceed to M6, and treat the split strategy for M7 as an
open design question that M5 has informed rather than settled.

---

## What I would want a reviewer to check hardest

Not the arithmetic — `scripts/verify_m5_consistency.py` and
`docs/m5_checksums.sha256` cover that, and the C4 defect above shows the useful
checks are the ones no automated comparison was looking for. Rather:

1. Whether the circularity in Q1 is acceptable for the project's purpose, or
   whether the lineage definition needs an objective independent of MLST.
2. Whether "pass (not demonstrated)" is an acceptable label for C6 given that
   a reader will read "pass".
3. Whether the QC gate bias should block M7 until bounded, or be carried as a
   stated limitation.
4. ~~Whether anything else in the audit shares the C4 defect's shape.~~
   **Checked — it does not.** C1's within-ST comparison uses 491 sequence
   types, and the typed-only count of STs with at least two isolates is
   exactly 491 (492 if untyped is included), so C1 excludes the untyped group
   correctly. C6's Mantel-Haenszel stratification uses the same 491 and states
   its 62 exclusions explicitly. `source_database` has no blank or unknown
   category among its 17 values, and `phenotype` holds only susceptible
   (4,870) and resistant (3,274).

   Those phenotype counts also reconcile the last open edge of the
   reconciliation: the QC table records 4,872 susceptible and 3,274 resistant
   passing QC, and the clustered population has exactly two fewer susceptible.
   Those two are the identity-verification exclusions, so both were
   susceptible — which is consistent with, and slightly reinforces, the
   phenotype-biased-gate finding, since neither removal was a resistant
   isolate.

   **C4 is the only place the defect occurs.** It is a localised reporting
   error, not a systemic one.
