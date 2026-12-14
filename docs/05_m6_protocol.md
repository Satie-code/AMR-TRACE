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

**Annotate 8,170, not 8,144.** The 26 QC failures must be annotated too, or the
sensitivity analysis required by §3 becomes impossible after the fact. The 2
identity-verification failures stay excluded: a biosample or organism mismatch
is not a quality problem and no sensitivity analysis rehabilitates it.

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

1. **The primary experiment.** Regime A (stratified random CV) against regime B
   (grouped CV on the pinned lineage assignments), on the gated population, with
   the M4 rule as a row in every table. The pre-registered expectation, recorded
   now: **B scores lower than A.** If it does not, either the split is leaking
   or the lineages are not capturing structure, and both are reportable
   failures rather than good news.
2. **The two M6 questions still open.** Does the portal's Fast/Full annotation
   mode associate with phenotype at full scale? Does fragmentation cost distinct
   features once there are enough fragmented assemblies? Both were registered as
   M6's questions and both were underpowered on 100 genomes.
3. **C1 re-tested on this project's own determinant calls.** Currently it rests
   on the portal cache, with 33 clustered isolates never annotated by that
   source. M6 removes the substitution; the test is the same within-ST
   comparison, pre-specified, with the same statistic.

Question 1 of M6's original three — whether QC failure is associated with
phenotype at n = 8,170 — is **already answered** (§3) and is not re-opened.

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
| 5 | Confirmatory set of three; all else exploratory | **approve** |
