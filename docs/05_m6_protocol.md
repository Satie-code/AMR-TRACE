# M6 protocol — pre-specified before annotation

**Date:** 2026-12-14
**Status:** DRAFT for approval. **Nothing in M6 has been run.**
**Written against:** tag `m5-corrected` (`d79fb95`)
**Supersedes nothing. Amended only by the procedure in §7.**

This document is written **before** the analyses it governs. That is the whole
point of it, and it is the one thing M5 could not claim: M5's method-selection
procedure was documented retrospectively, honestly labelled as such in
`configs/lineage.yaml` (`stage_2_record`), and the project should not have to
make that concession twice. Where this protocol fixes a choice, it fixes it
while the outcome is still unknown.

Two of the five requirements below are settled by evidence already in hand, two
are genuine design decisions needing approval, and one — MLST-independent
validation — **cannot be met by anything currently in the pipeline** and
requires a scope decision. Each is marked.

---

## 0. What M6 actually is

The roadmap describes M6 as "re-run M3–M5 at full scale". Most of that has
already happened. What remains:

| step | state |
|---|---|
| Assembly QC over the cohort | **done** — 8,172 assessed, 26 failures |
| MLST at full scale | **done** — 8,144 typed, 62 untyped |
| Lineage clustering | **done** — `m5-corrected` |
| Portal genotype cache | **done** — `portal_genotype_full.csv` |
| **AMRFinderPlus annotation** | **NOT DONE — this is M6** |
| **Feature matrix** | **NOT DONE — this is M6** |

So M6 is: annotate with AMRFinderPlus, build the feature matrix, and settle the
questions below. ~21 h measured, resumable via
`scripts/wsl/11_run_amrfinder.sh`. Nothing in M6 re-measures assemblies, so
**M6 cannot change C2, C3, C4 or C6** — those depend on assembly statistics and
distances, not annotations. It can change C1, and it is expected to, because
C1 currently rests on portal labels rather than this project's own calls.

#### The annotation population, reconciled exactly

**Annotate 8,170, not 8,144.** The 26 QC failures must be annotated too, or the
sensitivity analysis required by §3 becomes impossible after the fact without
re-running the distance triangle.

| population | n | how it is reached |
|---|---|---|
| Manifest, QC assessed | 8,172 | every downloaded assembly |
| − identity-verification failures | −2 | 1 `biosample_mismatch`, 1 `organism_mismatch`; **both QC-passing** |
| **Verified = M6 annotation target** | **8,170** | 8,144 gated + 26 QC-failing |
| − QC failures | −26 | 23 `contigs>500`, 3 `contigs>500;contig_n50<20000` |
| **Gated = clustered = M7 primary** | **8,144** | matches `lineage_assignments_full.csv` exactly |

The 2 identity failures stay excluded at every stage. A biosample or organism
mismatch is not a quality problem and no sensitivity analysis rehabilitates it;
both happened to be QC-passing and both were susceptible, so their removal does
not offset the gate's phenotype bias (§3).

**What M6 must reproduce.** `amrfinder_hits_long_full.csv` carries exactly 8,170
distinct `assembly_id` values, and `features_full.csv` exactly 8,170 rows. Any
other count is a stop condition (§6), not something to reconcile afterwards.

**Not to be confused with the portal cache**, which is a different population
and is used only for C1's current labels and for Q-B:

| | n |
|---|---|
| Portal cache assemblies | 8,138 |
| …of those, clustered | 8,111 |
| …of those, not clustered | 27 |
| Clustered isolates with **no** portal rows | 33 |

8,111 + 33 = 8,144, and 8,111 + 27 = 8,138. Those 33 are why a `false` in
`carries_target_determinant` currently means "no record" rather than "no gene",
and why §5.3 re-tests C1 once this project's own calls exist for all 8,170.

---

## 1. Which lineage definition is used for the primary held-out evaluation

**DECIDED — no open question.**

`data/processed/lineage_assignments_full.csv`, as published at `m5-corrected`,
pinned by digest:

```
8903adf4722f30a93fde8d051829f2d6de73cbc3083f17fad939a0d4086d69ca
```

Average linkage on mash distances at **0.007500** over 8,144 isolates: 570
lineages, largest 736 (9.0%), 195 singletons (2.4%). The `lineage` column is
the grouping variable for regime B (`StratifiedGroupKFold`). M7 must assert
this digest before splitting; a mismatch is a hard stop, not a warning.

Pilot assignments are **not** usable for this and never were: `L001` in the
pilot and `L001` in the cohort are different groups.

### The singleton rule, which M5 left unstated

195 isolates are lineages of one. Under `StratifiedGroupKFold` each is its own
group, appears in exactly one test fold, and has no same-lineage relative in
training — which is formally correct holdout.

The problem is that C6 gives reason to doubt they are lineages at all. Within
sequence types, more fragmented assemblies are more likely to be singletons
(OR 2.13, CI [1.05, 4.30]). If a singleton is a fragmented member of a real
lineage that mash pushed away, its true relatives **remain in training**, and
holding it out measures nothing.

**Pre-specified, both reported, neither contingent on the result:**

- **Primary:** singletons retained, each its own group. This is the registered
  lineage definition used exactly as published, with no post-hoc adjustment.
- **Pre-specified sensitivity:** singletons excluded entirely (n = 7,949), and
  the regime A/B gap recomputed.

If the two agree, singleton handling is not driving the headline. If they
disagree, that disagreement is a finding about the lineage definition and must
be reported as one — not resolved by picking the more convenient version.

---

## 2. How MLST-independent validation will be performed

**SCOPE DECISION REQUIRED. Nothing currently in the pipeline can do this.**

The problem is structural, not procedural. The operating point was selected by
maximising AMI against MLST, and C4 grades the result on agreement with MLST,
so **every biological check the project currently owns is the same check**.
Phylogroup assignment was deliberately omitted in M5, leaving MLST as the only
cross-reference. No amount of re-analysis of existing outputs breaks this; it
needs an input the project does not have.

### What would and would not count

| candidate | independent of MLST? | verdict |
|---|---|---|
| cgMLST / wgMLST | No — same allele-calling family | Rejected |
| fastANI / ANI clustering | Of MLST, yes; of **mash**, no — same k-mer signal | Rejected: validates the measure against itself |
| **Phylogroup (ClermonTyping)** | Yes — 4 marker genes, none an MLST locus | **Proposed** |
| **Serotype (ECTyper, O:H)** | Yes — O- and H-antigen loci | **Proposed as secondary** |

**Proposal: ClermonTyping for phylogroup, as the primary independent check, with
ECTyper serotyping secondary.** Both are standard in *E. coli*, both run on the
assemblies already on disk, and neither touches the seven MLST loci.

### Pre-specified analysis and its honest limits

- Report AMI and ARI of lineage against phylogroup, and the proportion of
  lineages that are phylogroup-pure, with the same Wilson intervals used in C5.
- **Pre-registered expectation:** lineages will be largely phylogroup-pure.
- **Pre-registered statement of what that would and would not show.** There are
  only ~8 phylogroups for 570 lineages, so purity is a *coarse* test. It can
  falsify a badly wrong partition — lineages straddling phylogroups would be
  damning — but high purity is close to guaranteed by the granularity mismatch
  and **must not be reported as confirmation that the lineages are correct.**
  Writing this down now is the point: it stops a near-certain result from being
  presented as a successful validation after the fact.
- Serotype is reported descriptively only. O:H types are recombination-prone,
  so disagreement with lineage is expected and is not evidence against it.

### What this costs, stated plainly

Two new tools, their versions pinned in `configs/` and recorded in the lock
file, plus an install and a run over 8,170 assemblies. If that is refused, the
honest alternative is **not** a weaker substitute: it is to state in M7 that the
lineage definition has no MLST-independent validation, and to narrow the
generalisation claim accordingly. Of the two, declining the tools is defensible;
substituting ANI and calling it independent validation is not.

---

## 3. How phenotype-associated QC exclusion will be disclosed and assessed

**DECIDED by a pre-existing commitment that has now fired.**

The roadmap's Decision 5 pre-committed: *"Do not quietly keep the gate without
re-testing — if the association with phenotype survives at n = 8,170, the gate
is a confounder and the result must be reported both ways."*

M5 re-tested it. The association survives: resistant isolates fail QC at 0.52%
(17/3,291) against susceptible 0.18% (9/4,881), **OR 2.81, 95% CI [1.25, 6.31],
Fisher's exact p = 0.0145**, over 8,172 isolates. The interval excludes 1.

**The condition is met, so reporting both ways is now mandatory, not Option C
chosen on preference.** This protocol records that the trigger fired rather
than treating the decision as still open.

### Disclosure

Every performance table, figure and abstract sentence that reports a metric on
the QC-passing population states: the population (8,144 of 8,170 verified), the
exclusion count (26), and the measured association (OR 2.81, CI [1.25, 6.31]).
Not a footnote on one table — the condition travels with the number.

### Assessment

All 26 failures are contig-threshold failures: 23 on `contigs>500` alone, 3 on
`contigs>500` with `contig_n50<20000`. **None** failed on total length, GC or
ambiguous-base fraction. So the gate that removes them is, in practice, a single
contig-count cut.

- **Primary analysis:** gated, at the registered thresholds, unchanged.
- **Pre-specified sensitivity:** ungated — all 8,170 verified isolates,
  annotated in M6 for exactly this purpose. Report the regime A/B gap both
  ways.
- The ungated arm needs mash sketches for the 26, which the current distance
  matrix does not contain. **Sketching them is part of M6**, not a later
  retrofit; left until M7 it cannot be done without re-running the triangle.
- Pre-specified reporting rule: if the gated and ungated estimates differ by
  more than their confidence intervals overlap, the gate is reported as
  materially affecting the result, whichever direction it favours.

The two identity-verification exclusions are reported separately and remain
excluded. Both were susceptible, so neither removal offsets the gate's bias —
if anything it compounds it slightly.

---

## 4. How crude and stratified C6 findings will be interpreted

**PROPOSED — needs approval, because it sets which estimate guides design.**

| | odds ratio | 95% CI | p | population |
|---|---|---|---|---|
| Registered C6 (crude 2×2, Fisher) | 0.84 | [0.59, 1.18] | 0.3582 | 8,144 |
| Mantel–Haenszel, stratified by ST | **2.13** | **[1.05, 4.30]** | **0.0430** | 7,510 in 491 strata |

They sit on opposite sides of 1. M6 changes neither: annotation does not alter
contig counts or distances, so **C6 is not re-tested in M6** and no new evidence
on it will arrive before M7.

**Proposed rule, fixed now so it cannot be chosen once M7's results are known:**

1. **The registered verdict is not restated or revised.** C6 tested the crude
   table by Fisher's exact test and returned "not demonstrated". That stands,
   in those words, wherever the six criteria are listed. Rewriting a criterion
   after seeing which version of it is significant is the failure
   preregistration exists to prevent.
2. **For design decisions, the stratified estimate governs.** Sequence type is
   a measured confounder of both fragmentation and singleton status, the
   reversal has an identified mechanism — rare STs supply singletons regardless
   of assembly quality — and the stratified interval excludes 1. Where the two
   conflict about *what to do*, the stratified estimate decides, and §1's
   singleton sensitivity analysis is its concrete consequence.
3. **Neither is reported as the C6 result alone.** Both appear together with
   their populations wherever C6 is discussed, because quoting either by itself
   misrepresents the evidence in a specific, predictable direction.
4. **The honest summary sentence, fixed here:** the registered verdict
   understates the evidence for an association between fragmentation and
   singleton status; it does not establish that none exists.

This is deliberately the opposite of the usual post-hoc move. The stratified
estimate is given authority over *design* while being refused authority over
the *verdict*, because the verdict was registered and the design was not.

---

## 5. Which analyses are confirmatory and which are exploratory

**PROPOSED — this is the one you asked to weigh in on.**

The confirmatory set is deliberately small. Everything else is exploratory, and
exploratory results carry no inferential claim, no p-value framed as a test, and
no abstract sentence.

### Confirmatory — fixed by this document, before any result

**Three sections, four analyses**: §5.1 holds one, §5.2 holds two (Q-A and
Q-B), §5.3 holds one. Each is specified to the point where it could be run by
someone who disagrees with the expected answer.

Every analysis this protocol governs is classified exactly once, here:

| | analysis | class |
|---|---|---|
| 5.1 | Regime A against regime B, Δ in AUROC | **confirmatory** |
| 5.2 | **Q-A** fragmentation against distinct AMR features | **confirmatory** |
| 5.2 | **Q-B** portal agreement by annotation mode | **confirmatory** |
| 5.3 | C1 re-tested on our own determinant calls | **confirmatory** |
| — | **E-1** annotation mode against phenotype | exploratory (demoted; §5.2) |
| 2 | Phylogroup and serotype validation | exploratory |
| 3 | Ungated sensitivity analysis | exploratory (pre-specified) |
| 1 | Singleton-excluded sensitivity analysis | exploratory (pre-specified) |
| — | Version sensitivity, 4.0.23 against 4.2.7 | exploratory |
| — | Per-source and per-AST-standard breakdowns | exploratory |
| 3 | QC gate against phenotype | **already answered in M5** |

Q-B and E-1 both concern `annotation_tool_mode` and are **different questions**:
Q-B asks whether our agreement with the portal depends on mode, E-1 whether
phenotype does. Q-B is confirmatory; E-1 is not.

#### 5.1 The primary experiment: regime A against regime B

| | |
|---|---|
| **Population** | Gated, 8,144, pinned by the §1 digest |
| **Features** | M6 feature matrix, `min_isolate_count: 2` as configured |
| **Primary model** | Regularised logistic regression |
| **Secondary models** | Random forest, gradient boosting — reported, not primary |
| **Folds** | k = 5, **both** regimes |
| **Regime A** | `StratifiedKFold(5)` |
| **Regime B** | `StratifiedGroupKFold(5)`, groups = `lineage` |
| **Repeats** | 10, seeds 0–9, the **same seeds in both regimes** |
| **Tuning** | Inner 5-fold, inside the training fold only |
| **Primary endpoint** | **AUROC** |
| **Primary statistic** | Δ = AUROC(A) − AUROC(B), paired by seed |
| **Pre-registered expectation** | **Δ > 0** — B scores lower |

#### Fold construction, as measured rather than assumed

`StratifiedGroupKFold` was run over the real `lineage` and `phenotype` columns
at both candidate k, for the ten seeds this protocol specifies. No model was
fitted; these are properties of the split alone. **50 folds at k = 5, 100 at
k = 10:**

| | k = 5 | k = 10 |
|---|---|---|
| fold size | 1,596 – 1,710 | 757 – 1,084 |
| test-fold prevalence | 0.396 – 0.423 | 0.321 – 0.479 |
| prevalence spread | **0.027** | **0.158** |
| lineages per fold | 12 – 175 | 9 – 97 |
| lineages on both sides | **0** | **0** |

Cohort prevalence is 0.402.

**k = 5 is chosen on this evidence.** Its prevalence spread is nearly six times
tighter and its fold sizes are far more even. The argument from the largest
lineage still holds — 736 isolates is 0.90 of an ideal k = 10 fold against 0.45
at k = 5 — but the measured spread is the stronger reason.

**A correction to an earlier draft of this protocol.** It argued for AUROC over
AUPRC on the grounds that grouped folds have "widely varying resistance
prevalence by construction", citing the 320 of 570 phenotype-pure lineages.
**The measurement does not support that at k = 5:** prevalence stays within
0.396–0.423, a spread of 0.027, because `StratifiedGroupKFold` balances the
label while respecting groups and succeeds at this k. The claim is true at
k = 10 (spread 0.158) and was carried over to k = 5 without being checked.

AUROC remains the primary endpoint, on the narrower and still sound ground that
it is prevalence-invariant and the comparison must not be sensitive to residual
prevalence drift. But the practical difference between the two metrics at k = 5
is small, and this protocol should not have implied otherwise. AUPRC is
reported as a secondary quantity with per-fold prevalence beside it.

**The real fold-construction constraint is lineage count, not prevalence.** At
k = 5 a test fold holds between **12 and 175 lineages** — a fifteen-fold range,
because the folds are balanced on isolate count and label, which forces the
large lineages to sit alone. A fold containing 12 lineages evaluates far less
population diversity than one containing 175, so:

- per-fold AUROC under regime B is **not** exchangeable across folds, and the
  spread across folds must not be read as sampling noise around a single
  quantity;
- the lineage count of every test fold is reported alongside its score;
- Δ is paired **by seed**, never by fold, because folds are not comparable
  units.

**Why logistic regression is primary.** The question is the size of the A/B
gap, not which model wins. The simplest model makes it least likely that the
gap is an artefact of tuning depth, and it is the one whose behaviour on small
grouped folds is most predictable.

**How Δ is summarised, and what the interval is not.** Δ is computed per seed,
on matched splits, and reported as the mean with a 10th–90th percentile range
across the 10 repeats. That range is **descriptive**. Repeated cross-validation
folds share training data, so the usual variance estimators are
anticonservative; the range is not a confidence interval and no p-value is
computed from it. Saying this now prevents the range being promoted to a test
once the numbers exist.

**Mandatory reporting with the primary result:** the per-fold resistance
prevalence range under regime B, the number of lineages in each test fold, and
the M4 rule as a row in every table.

#### When AUROC is undefined

AUROC does not exist for a test fold containing only one class. Regime B can in
principle produce one, because folds are built from whole lineages and 320 of
the 570 carry a single phenotype.

**Measured: it does not happen in the specified configuration.** Across the 50
folds at k = 5, the minority class per test fold runs **633 to 715**, and no
fold is single-class (0 of 50; 0 of 100 at k = 10). The reason is that the 320
phenotype-pure lineages hold only **765 isolates between them**, the largest
being 44, so they cannot fill a fold of roughly 1,628. The rule below is
therefore a safeguard rather than an expected path — but the sensitivity arms
run on different populations (singleton-excluded, n = 7,949; ungated, n = 8,170)
and the subgroup breakdowns on smaller strata still, so it is specified rather
than assumed away.

**The rule, pre-specified:**

1. A fold whose test set holds one class is recorded as **undefined**, with its
   size, lineage count and class composition. It is **never silently dropped**:
   an undefined fold under regime B has no counterpart under regime A, so
   discarding it without saying so biases Δ by removing the hardest folds from
   one arm only.
2. The seed's mean is computed over its defined folds, and the count of
   undefined folds is printed beside it in the same cell. A seed mean standing
   on fewer than k folds is never reported as if it stood on k.
3. If any seed yields an undefined fold, that fact appears in the primary
   table, not only in an appendix.
4. **Stop condition.** If more than one fold in any seed is undefined, or any
   seed has an undefined fold in more than two of the ten repeats, regime B's
   split is declared unusable at that configuration. It is then re-specified by
   a dated amendment under §7 — **not** by quietly raising or lowering k, which
   would be choosing a split on the basis of the scores it produces.
5. The same rule governs every subgroup breakdown: a single-class stratum
   yields an undefined statistic that is reported as undefined, not omitted.

**Falsification, stated in advance.** If Δ ≤ 0 — regime B scoring at or above
regime A — that is **not** a favourable result. It means either the grouped
split is leaking or the lineages are not capturing structure that the model
uses. Both are reportable failures, and the leak-injection test below is what
distinguishes them.

**Validation, before any result is believed:**

- an assertion that no lineage appears on both sides of any regime B split;
- a **leak-injection test** — copy a training isolate into the test fold and
  confirm regime B's score rises. If it does not, the test is measuring
  nothing and the whole comparison is void;
- an assertion that every preprocessing step is fitted on training folds only.

#### 5.2 The two remaining confirmatory questions

Both need the M6 annotation, so neither can be answered from data now on disk,
and both have a registered prior expectation taken from the pilot.

**Q-A. Does fragmentation cost distinct AMR features?**

This is the QC gate's entire stated justification, and the pilot did not
support it: QC-failed and QC-passed assemblies had the **same** median count of
distinct features (8.0), and ρ(distinct features, contig count) was only
**−0.178** on 100 genomes.

- *The counted quantity, defined exactly.* "Distinct AMR features" for an
  assembly is the number of distinct `element_symbol` values in
  `amrfinder_hits_long_full.csv` with `element_type == "AMR"`, across **both**
  the `AMR` and `POINT` subtypes, counting partial methods as present
  (`count_partial_as_present: true`), **before** the `min_isolate_count: 2`
  rarity filter is applied.

  Each clause of that is load-bearing, and the definition was **confirmed by
  reproducing the pilot's published figures**, not chosen:

  | definition | median | ρ |
  |---|---|---|
  | `element_type == "AMR"`, both subtypes, raw | **8.0** | **−0.178** |
  | subtype `AMR` only | 5.0 | −0.118 |
  | retained matrix columns, post-filter | 7.0 | — |

  Only the first reproduces the median 8.0 and ρ = −0.178 that the roadmap
  records, so it is the definition the prior was computed under and the only one
  the full-cohort result is comparable to. `STRESS` and `VIRULENCE` elements are
  excluded. The count is taken **before** the rarity filter because that filter
  removes features by cohort-wide frequency, and fragmentation is a plausible
  cause of exactly the singleton detections it removes — filtering first would
  partly subtract the effect being measured.
- *Test:* Spearman ρ between `number_of_contigs` and that count, over all 8,170
  annotated isolates, with the contig-quartile comparison reported alongside.
- *Registered expectation:* ρ stays near zero. The pilot's −0.178 is the prior.
- *Pre-stated consequence, both directions.* If ρ is materially negative, the
  gate gains the justification it currently lacks and §3's ungated arm becomes
  a robustness check. If ρ stays near zero at n = 8,170, **the gate's stated
  rationale is not supported by the project's own data**, and Decision 5's
  Option B — drop the gate — becomes live on evidence rather than preference.
  Fixing both readings now is the point: this question has a result that would
  be uncomfortable, and that is exactly the kind that gets reinterpreted.

**Q-B. Does agreement between our annotation and the portal depend on
annotation mode?**

This bears directly on C1, which rested on portal labels throughout M5. The
pilot already shows a gap: median Jaccard **0.8000** for Fast (n = 73) against
**1.0000** for Full (n = 25), overall 0.8333.

- *Test:* per-assembly Jaccard of our element set against the portal's, by
  `annotation_tool_mode`, over the 8,111 clustered isolates with portal rows;
  Mann–Whitney with effect size, the same statistic C1 uses.
- *Registered expectation:* Full agrees better than Fast, as on the pilot.
- *Pre-stated limit, which no amount of data removes.* Mode and tool version
  are **perfectly collinear** in this cache — all 56,616 Fast rows are
  mettannotator 1.5.0 and all 23,464 Full rows are 1.6.0, with no crossover.
  The test therefore measures mode, version and parameters **combined** and
  cannot attribute the difference to any one of them. This is the confound the
  roadmap already names for M3; it is recorded here so the M6 result is not
  reported as a mode effect.

#### 5.3 C1, re-tested on this project's own determinant calls

C1 currently rests on the portal cache, with 33 of the 8,144 clustered isolates
never annotated by that source — for those, a `false` in
`carries_target_determinant` means "no record", not "no gene". M6 removes the
substitution. Same within-ST comparison, same statistic, same pre-specification
as the registered criterion.

#### What is no longer in the confirmatory set, and why

- **Whether QC failure is associated with phenotype at n = 8,170** is
  **already answered** (§3) and is not re-opened.
- **Whether annotation mode associates with phenotype** — listed above as
  **E-1** — has been **demoted to exploratory**, for two reasons, both recorded
  rather than quietly applied.
  First, it needs no M6 output: `annotation_tool_mode` is a portal field
  already on disk for all 8,111 annotated clustered isolates, so it was never
  gated on the annotation run and does not belong among M6's questions.
  Second, and decisively, **its 2×2 table was inspected on 2026-12-14 while
  this protocol was being drafted**, during a check that the field existed and
  was usable. Having seen the table, nobody can call a test of it blind. It is
  answerable today, as a declared non-blind analysis, and Q-B above is the
  mode question that genuinely needs M6.

### Exploratory — reported as such

- MLST-independent validation (§2). New tools, no registered expectation beyond
  the stated coarseness limit.
- The ungated sensitivity analysis (§3) and the singleton-excluded sensitivity
  analysis (§1). Both are pre-specified *as sensitivity analyses*, which is not
  the same as confirmatory: they bound a known threat rather than test a
  hypothesis.
- Version sensitivity: 4.0.23 + database 2025-07-16.1 against 4.2.7 + database
  4.2, reporting how many isolate-level features change. The roadmap already
  plans this; feature instability across tool versions is a transferability
  finding in its own right.
- **E-1. Does annotation mode associate with phenotype?** The question
  demoted from the confirmatory set (§5.2 records why). Reported with its 2×2
  table, its effect size, and the disclosure that the table was seen on
  2026-12-14 before this protocol was frozen. **E-1 is not Q-B**: Q-B asks
  whether our *agreement with the portal* depends on mode and is confirmatory;
  E-1 asks whether *phenotype* does and is not. They are separate questions
  about the same field and must not be reported as one.
- Per-source and per-AST-standard breakdowns.
- Anything suggested by looking at results.

### The rule that makes the distinction mean something

**Nothing moves from exploratory to confirmatory after any result is seen.**
Additions to the confirmatory set require a dated amendment to this document,
committed **before** the analysis runs, stating what is being added and why. An
amendment made after seeing results is a post-hoc hypothesis and must be
labelled one.

---

## 6. Stop rules

M6 halts and reports rather than continuing if:

- the annotation fails for more than 1% of assemblies (≈82) after the resumable
  rerun, which would make the feature matrix unrepresentative;
- the observed AMRFinderPlus version or database version does not match
  `configs/amrfinder.yaml`, applying the same declared-versus-observed gate M3
  already enforces;
- the annotated isolate set does not reconcile exactly to 8,170, by the same
  arithmetic M5 used.

M7 does not begin until the M6 report is reviewed, on the same basis M5 was.

---

## 7. Amendment procedure

**This document is immutable once published.** Its commit and SHA-256 digest
are published with it, and no later change is made by editing it silently.
Every change is a dated amendment, recorded as below, and the digest of the
version in force at any analysis is the one that analysis reports.

Any change to §§1–5 is a commit to this file that states the date, what
changed, and whether any result bearing on the change had been seen at the time
of writing. A change made with results in hand is recorded as such.

Git is what makes the version in force at any analysis recoverable: every M6
output should record the commit of this file that governed it, the way M5's
outputs record their configuration digests. An M6 checksum manifest, when one
is written, should include this file. There is no such manifest yet, and this
section does not pretend otherwise.

---

## Summary of what needs your decision

| § | item | status |
|---|---|---|
| 1 | Pinned lineage definition and digest | decided, no question |
| 1 | Singleton rule: primary + sensitivity | **approve** |
| 2 | ClermonTyping + ECTyper, or accept no independent validation | **decide — scope** |
| 3 | Report both ways | decided; trigger already fired |
| 4 | Stratified governs design, crude keeps the verdict | **approve** |
| 5.1 | A/B mechanics: k = 5, LR primary, AUROC, Δ paired by seed, B expected lower | **approve** |
| 5.1 | Δ ≤ 0 declared a failure in advance, not a good result | **approve** |
| 5.2 | Q-A fragmentation vs distinct features, with both readings pre-stated | **approve** |
| 5.2 | Q-B portal agreement by annotation mode, confound stated | **approve** |
| 5.2 | Mode-vs-phenotype demoted to exploratory: its table was seen on 2026-12-14 | **note** |
| 5 | Nothing moves to confirmatory after a result is seen | **approve** |
| 0 | Annotation population reconciled: annotate 8,170, expect 8,170 rows | settled |
| 5.1 | Fold constraints measured; k = 5 on evidence; folds not exchangeable | settled |
| 5.1 | AUPRC justification corrected — it did not hold at k = 5 | **note** |
| 5.2 | Feature count defined and confirmed against the pilot's 8.0 / −0.178 | settled |
| 5.1 | AUROC-undefined rule: never silently dropped, with a stop condition | settled |
| 5 | Classification inventory: 4 confirmatory, 6 exploratory, E-1 ≠ Q-B | settled |
| 7 | Immutable after publication; changes are dated amendments | settled |
