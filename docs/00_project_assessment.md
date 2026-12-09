# AMR-TRACE — Project Assessment (entry review)

**Date:** 2026-12-09
**Reviewed by:** Claude (incoming computational-biology/ML review)
**Scope:** repository state, dataset integrity, scientific risks, feasibility, research gap.

Every number in this document was re-derived from the live AMR Portal release during this
review. The reproducible script is [`scripts/audit_release_cohort_bias.py`](../scripts/audit_release_cohort_bias.py),
and its full output is saved to `data/metadata/release_audit_2026-07.txt`.

---

## 1. Understanding of the project

AMR-TRACE asks whether a genomic machine-learning model that predicts antimicrobial
resistance can be trusted on bacterial lineages it has never seen, and whether uncertainty
estimates can flag the predictions that should not be trusted. The initial task is binary
resistant/susceptible prediction for *Escherichia coli* against tetracycline, using features
derived independently from genome assemblies. The experimental core is a contrast between
two evaluation regimes — conventional random splitting versus lineage-aware splitting where
genetically related isolates are kept out of training — combined with calibration,
uncertainty estimation and confidence-based abstention measured under both regimes.

The scientific claim is not "we predict resistance well". It is a claim about *evaluation
honesty and reliability reporting*. That framing is the project's strongest asset, and
section 6 argues it should be sharpened further rather than broadened.

---

## 2. What has genuinely been completed

Verified by inspection of the repository on 2026-12-09.

| Item | Status | Evidence |
|---|---|---|
| Python 3.12.10 virtual environment | **Done** | `.venv`, 28 packages incl. pandas 3.1.0, scikit-learn 1.9.1, duckdb 2.0.0, biopython 1.88 |
| Directory skeleton | **Done** | `configs/ data/ scripts/ workflows/ results/ tests/ docs/` all exist |
| `.gitignore` | **Done** | correctly excludes `.venv/`, `data/raw/`, `data/interim/`, `data/processed/`, `results/*` |
| Four exploratory audit scripts | **Done** | `scripts/audit_dataset.py`, `audit_datastructure.py`, `audit_candidates.py`, `audit_merged_dataset.py` |
| `scripts/01_build_cohort.py` | **Done, runs** | produced `cohort.csv` (3,917 rows), `assembly_manifest.tsv`, `cohort_audit.txt` |
| `scripts/02_validate_assemblies.py` | **Done, runs** | produced `assembly_accession_audit.csv`; all 3,917 accessions are format-valid GCA |
| NCBI `datasets` CLI | **Present** | `tools/datasets.exe`, version 18.40.0 — downloaded but not yet used |

### Not completed, despite appearing in the brief

- **`scripts/03_prepare_pilot.py` does not exist.** The brief says it "was prepared". It is
  absent from the repository. No pilot genome selection exists.
- **No genomes have been downloaded.** `data/raw/genomes/` is empty.
- **No features, no models, no results.** `data/interim/`, `data/processed/`,
  `results/tables/`, `results/figures/` are all empty. `results/dataset_audit.csv` contains
  a header row and no data.
- **No configs, no tests, no workflows.** Those three directories are empty, so the
  "reproducible configurations, random seeds and logs" commitment is not yet implemented.
- **Nothing is under version control.** `git log` reports *no commits yet* on `master`;
  everything is untracked. This is the single cheapest risk to close and it should be closed
  today — the current state is one accidental deletion away from being lost.

Honest one-line summary for any presentation: *the phenotype cohort definition is built and
reproducible; no genomic data has been processed and no model exists yet.*

---

## 3. Data inconsistencies and scientific risks

### 3.1 RESOLVED — the 3,918 vs 3,917 discrepancy

The brief asks that this be reconciled before freezing the cohort. It is now reconciled, and
nothing is wrong with the pipeline.

In the merged table, the E. coli/tetracycline slice contains 3,950 (sample, assembly) pairs:
3,217 labelled only resistant, 700 only susceptible, 32 only intermediate, and **exactly one
pair carrying both R and S labels**. That pair is `SAMEA4652178 / GCA_018317325.1`, which
holds a CLSI disk-diffusion *resistant* result and a EUCAST broth-dilution *susceptible*
result (MIC ≤ 4 mg/L), both from PATRIC.

- 3,217 + 700 + 1 = **3,918** → the earlier audit's "unique BioSample IDs" count, which
  included the conflicting isolate.
- `01_build_cohort.py` drops it via `WHERE phenotype_count = 1` → **3,917**.

The pipeline's behaviour is scientifically correct. The defect is that **the exclusion is
silent**: the audit file never says that one isolate was dropped for conflicting labels.
Fix this in §7.1. In the full phenotype table there are 3 such conflicting isolates, so the
reconciliation logic must survive a change of cohort source.

### 3.2 CRITICAL — the merged file is a biased cohort source, and susceptible isolates are being thrown away

This is the most serious finding of this review and it changes the data plan.

The AMR Portal documentation states that `phenotype_genotype_merged.parquet` is a join of
the phenotype and genotype tables on `BioSample_ID`, `assembly_ID` and
`antibiotic_ontology`, and that a genome processed with **no AMR annotations is not included
in the Parquet files at all**. So the merged table only retains an isolate when it already
carries an AMR annotation linked to that antibiotic. Building the cohort from it conditions
the sample on the genotype — the very thing the model is supposed to predict.

Measured effect, from `phenotype.parquet` (the unconditioned source):

| | Isolates with assembly, single label | Present in merged | Retained |
|---|---:|---:|---:|
| Resistant | 3,291 | 3,196 | **97.1 %** |
| Susceptible | 4,881 | 698 | **14.3 %** |

The merged file keeps nearly every resistant isolate and discards six of every seven
susceptible ones. Two consequences:

1. **The apparent class imbalance is an artefact.** The 82 % resistant / 18 % susceptible
   split in the current cohort is a product of the join, not of the data. The unconditioned
   cohort is **8,172 isolates, 40.3 % resistant / 59.7 % susceptible** — over twice the size
   and very nearly balanced. The project's planned class-imbalance machinery is largely
   solving a self-inflicted problem.
2. **It biases the science toward a trivial answer.** Susceptible isolates survive the join
   mainly when they carry a tetracycline-linked annotation, i.e. the discordant ones. Any
   model trained on this cohort is trained on a distorted genotype–phenotype relationship.

**Action: rebuild the cohort from `phenotype.parquet`, not from the merged file.** Use the
merged/genotype tables only for comparison and sanity checks, never to define membership.
This roughly doubles the cohort (8,172 isolates) and balances the classes — a strict
improvement on every axis, and it must happen before any genome download at scale.

### 3.3 CRITICAL — the trivial baseline is already at ~0.98 balanced accuracy

Using the portal's own AMRFinderPlus annotations on the unconditioned cohort, the one-line
rule *"an acquired tetracycline-class gene is present → resistant"* gives:

```
TP=3190  FN=85  TN=4796  FP=66
sensitivity = 0.974   specificity = 0.986   balanced accuracy = 0.980
discordant isolates: 151 of 8,137 (1.86 %)
```

This is consistent with the literature: tetracycline is one of the drugs where gene presence
explains the phenotype almost completely in *E. coli*.

The implication is uncomfortable but important, and it is better to face it now than in a
reviewer's question:

- **There is almost no headroom for machine learning to demonstrate value on accuracy.** A
  sophisticated model that reaches 0.98 has matched a rule a student could write in an hour.
- Any ML result **must** be reported against this rule-based baseline. Reporting only model
  metrics would be the single most criticisable choice the project could make.
- **This strengthens, not weakens, the reliability framing.** The right question becomes:
  *where does the easy signal fail, and can the model know when it is failing?* The 151
  discordant isolates — 85 resistant without any known determinant, 66 susceptible carrying
  one — are the scientifically interesting population, and they are exactly where
  uncertainty estimation should earn its place.

These figures are **exploratory**: they use the portal's precomputed annotations, which mix
two pipeline versions (mettannotator 1.5.0 "Fast" on 13,497 E. coli assemblies, 1.6.0
"Full" on 10,047). They must be re-derived after independent genome processing with one
pipeline version, which is also the project's stated methodological commitment.

### 3.4 Label quality is heterogeneous and this is a real confounder

Phenotype labels come from pooled sources with very different resistance prevalence:

| Source | Isolates | % resistant |
|---|---:|---:|
| NCBI_antibiogram | 4,134 | 38.2 |
| NCBI_antibiogram;NDARO | 2,684 | 45.6 |
| NARMS | 684 | 16.8 |
| PATRIC | 324 | 64.2 |
| COMPARE_ML | 136 | 25.7 |

Testing standards are mixed too: CLSI broth dilution (3,777 isolates), **null standard**
(2,736), EUCAST (751), plus disk diffusion and E-test. 2,002 isolates with an assembly have
a MIC measurement but **no SIR label at all** — recoverable later by applying breakpoints,
but out of scope for now.

Risk: `database` and `ast_standard` correlate with both lineage and label, so a model can
learn *provenance* rather than *biology*, and a lineage-aware split will partly confound
with a source split. Mitigation: record these as metadata for every isolate, report
performance stratified by source and standard, and discuss the confounding explicitly.

### 3.5 Other confirmed risks

- **`marR_S3N` is a trap.** This point mutation is annotated as tetracycline-linked but is
  carried by 615 susceptible and only 161 resistant isolates. Including efflux/regulatory
  point mutations naively in a feature set will *hurt* and will look like a modelling
  failure when it is a feature-definition failure. Keep acquired genes and point mutations
  as separate, clearly labelled feature blocks.
- **35 isolates have no AMRFinderPlus rows at all** (16 R, 19 S) — either unprocessed or
  genuinely annotation-free. Independent processing resolves which; they must not be silently
  dropped.
- **Accession existence is unverified.** All 3,917 accessions are *format*-valid GCA, which
  says nothing about retrievability. Must be checked against NCBI before planning storage.
- **Assemblies are not uniform-quality references.** Per the portal, these are
  AllTheBacteria/CABBAGE assemblies built with Shovill. Draft assembly quality varies, and
  gene detection is sensitive to fragmentation — QC is not optional.
- **1,999 isolates lack a collection year and sampling spans 1999–2024 across 24
  countries.** Temporal and geographic structure is a second axis of distribution shift,
  worth reporting even if not modelled.
- **No tests exist.** For a project whose claim is methodological rigour, a leak in the
  split logic would be fatal and invisible. Unit tests on the splitter are mandatory.

---

### 3.6 The two tables disagree about species — *Shigella* inside *E. coli*

Found while verifying the M1 rebuild. 23 assemblies present in the old
merged-derived cohort are absent from the new phenotype-derived one. They are not a
filter defect: the phenotype table calls them *Shigella flexneri* / *S. sonnei*, while
the merged table calls the same assemblies *Escherichia coli*. The merged table takes
`species` from the genotype side, i.e. from genome-based taxonomy.

This is biologically real rather than a data error — *Shigella* is phylogenetically
*within* the *E. coli* species complex. The scale:

| Phenotype-table species | Isolates with TET AST + assembly | R | S |
|---|---:|---:|---:|
| *Escherichia coli* | 10,222 | 3,291 | 4,881 |
| *Shigella sonnei* | 1,191 | 818 | 371 |
| *Shigella flexneri* | 177 | 158 | 19 |
| *S. boydii* / *S. dysenteriae* / *Shigella* sp. | 18 | 13 | 5 |

Genome-based taxonomy in the genotype table agrees on most of these (1,183 called
*S. sonnei*) but reassigns **34 assemblies to *E. coli***, which is where the 23 came
from. So the disagreement affects a narrow taxonomic boundary, not all 1,386 isolates.

Two consequences:

1. **Another defect in the old cohort source.** It silently admitted 23 isolates that
   the phenotype table calls *Shigella*. The new cohort uses one consistent species
   definition from one table, and excludes them.
2. **A genuine scientific opportunity, and a decision the team must make.** Including
   *Shigella* would add 1,386 isolates (989 R / 394 S) that form deep, strongly
   differentiated lineages inside the *E. coli* phylogeny — close to an ideal natural
   test case for lineage-aware evaluation, since they are exactly the "previously unseen
   lineage" the hypothesis concerns. It would also change the stated organism scope and
   complicate the clinical framing. **Do not decide this silently**; see Decision 3 in
   the roadmap.

## 4. Feasibility with available hardware

Verified on this machine: AMD Ryzen 7 7445HS, **12 logical cores**, **15.3 GB RAM**,
**218 GB free** on C:, NVIDIA RTX 4050 Laptop **6 GB VRAM**, and — importantly —
**WSL2 with Ubuntu 24.04 already installed** (plus Docker Desktop).

WSL2 is the key finding: AMRFinderPlus, Mash and PopPUNK are Linux/bioconda tools. The
project does not need HPC to run its pipeline, and does not need to fight Windows ports.

**Storage.** E. coli assemblies are ~5 MB uncompressed, ~1.5 MB gzipped. The full
unconditioned cohort of 8,172 genomes is ~41 GB uncompressed or **~12 GB kept gzipped**.
Comfortable within 218 GB. Keep them gzipped; AMRFinderPlus and Mash read compressed input.

**Compute.**

| Task | Estimate on this laptop | Verdict |
|---|---|---|
| Download 8,172 assemblies (NCBI datasets CLI) | hours, network-bound | fine |
| AMRFinderPlus, ~10–30 s/genome, 12 cores | **~2–6 h for the full cohort** | fine |
| Mash sketch + all-pairs distances (8,172 genomes) | minutes | fine |
| PopPUNK clustering | tens of minutes, RAM-sensitive | fine, watch 15 GB ceiling |
| Logistic regression / RF / gradient boosting on ~10²–10³ gene features | seconds to minutes | fine |
| Repeated nested CV × many seeds | minutes to hours | fine |

**Conclusion: the entire V0.1–V0.2 programme is feasible on this laptop.** PARAM-SHAVAK is
genuinely needed only if the project later scales to k-mer/unitig feature matrices across
many species-drug pairs, where memory becomes the binding constraint. The RTX 4050's 6 GB
is irrelevant for now — none of the planned models are GPU workloads. Treat HPC as an
enabler of *scale-up*, never as a prerequisite; the 64 GB request is reasonable for the
k-mer scenario but should not block anything.

One real constraint: 15.3 GB RAM means a dense k-mer matrix over 8,172 genomes will not fit
naively. Plan sparse representations and feature pre-filtering from the start.

---

## 5. Literature review and the defensible research gap

Full comparison table with verified DOIs: [`docs/01_literature_review.md`](01_literature_review.md).
All citations were verified against Europe PMC during this review; none are reconstructed
from memory.

### What is already established (and must not be claimed as novel)

1. **Genomic AMR prediction in E. coli** — a mature field. Moradigaravand et al. 2018
   (1,936 E. coli genomes, 0.91 mean accuracy, PLoS Comput Biol); Ren et al. 2022; Wan et al.
   2026 (1,952 isolates, 10 antibiotics). Tetracycline specifically is near-saturated.
2. **Gene-presence rules work well for tetracycline** — Tyson et al. 2015 reported 99.6 %
   sensitivity / 97.8 % specificity in E. coli with "perfect genotype-phenotype correlation"
   for tetracyclines; Feldgarden et al. 2019 validated AMRFinder across 6,242 isolates.
   §3.3 reproduces this. **AMR-TRACE cannot claim novelty in predicting tetracycline resistance.**
3. **Lineage-/phylogeny-aware validation is established practice.** Hicks et al. 2019;
   Lüftinger et al. 2021 (explicitly shows random k-fold CV is ill-suited to small bacterial
   datasets and offers genomic-distance CV); Hu et al. 2024 (78 species-antibiotic datasets ×
   3 splitting methods); Yu, Wheeler & Barquist 2025 (PLoS Biol) shows population-structure-
   driven sampling bias confounds ML AMR prediction across 24,000+ genomes. **This is not a
   novel idea and the proposal must stop implying it might be.**
4. **The direction of the effect is contested, which is useful.** Aselstyne et al. 2026
   (preprint) found random CV was a *closer* proxy for downstream clinical performance than
   phylogeny-aware splits in all nine species-antibiotic combinations tested. So the
   project's hypothesis genuinely needs testing rather than assuming.
5. **Calibration and conformal prediction have reached AMR.** Inda-Díaz et al. 2026 (mBio)
   combine deep learning with conformal prediction at patient level; Hessel et al. 2026
   (preprint) report abstention rates of 9.6/14/22 % at 90/95/97.5 % confidence; Corvelo Benz
   et al. 2026 apply conformal prediction to MALDI-TOF. Critically, **Neupane et al. 2026
   already did a close cousin of this project's experiment**: 7,274 E. coli genomes,
   ciprofloxacin, UK-trained model transferred to Norway and South Asia, discrimination
   preserved (AUROC 0.992→0.968/0.970) while **calibration broke** (slope 0.726). Read this
   paper before finalising the design.
6. **Calibration is under-reported in AMR AI.** Gulyás-Oldal et al. 2026 appraised 80
   studies: only 23 % assessed calibration, none of 18 deep-learning studies reported it,
   and 8.8 % called a random split external validation.

### The defensible gap

Not "lineage-aware validation" and not "uncertainty estimation" — both exist. The genuinely
open question that this project's own data supports is:

> **When a near-saturated genomic AMR task is evaluated across unseen lineages, does
> probability calibration survive, and can confidence-based abstention isolate the small
> discordant population where the easy genotypic signal fails?**

Four things make this defensible:

1. **Discrimination vs calibration are measured separately, under lineage shift.** Neupane
   et al. did this across *geography* for ciprofloxacin; doing it across *lineage* for a
   near-saturated drug is adjacent, not duplicative.
2. **The rule-based baseline is the comparator throughout.** Few ML AMR papers report one;
   §3.3 shows why that omission flatters models.
3. **The target population is specified in advance**: the ~1.9 % discordant isolates. Asking
   "can uncertainty find the cases where genes alone are wrong?" is a sharp, falsifiable
   question with a clear negative result available.
4. **Honest negative results are publishable here**, given the Gulyás-Oldal finding that
   calibration is systematically under-reported. If calibration survives lineage shift, that
   is a useful finding; if abstention cannot enrich for discordance, that is also useful.

Framing to use: *"a reliability audit of a near-saturated genomic AMR task"*, not *"a better
AMR predictor"*. Never claim clinical readiness; cite Ellington et al. 2017 (EUCAST
subcommittee) for why.

---

## 6. Prioritised roadmap to V0.2

Milestones are ordered by dependency. Each states purpose, inputs, method, outputs,
validation and failure modes, as the brief requires.

### M0 — Repository hygiene (today, < 1 hour)

*Purpose:* stop risking the work. **Method:** `git add` + first commit; add
`configs/cohort.yaml` holding release URL, organism, antibiotic, seed; add `requirements.txt`
pinned from `pip freeze`. **Validation:** `git log` shows a commit; a fresh clone plus
`pip install -r requirements.txt` reproduces the environment. **Failure mode:** none.

### M1 — Cohort rebuild from the unconditioned source (1–2 days) ← **do this first**

*Purpose:* remove the selection bias in §3.2 and the silent drop in §3.1.
*Inputs:* `phenotype.parquet` (not merged). *Method:* rewrite `01_build_cohort.py` to read
the phenotype table, resolve conflicting labels explicitly and **report every exclusion with
a reason**; carry `database`, `ast_standard`, `laboratory_typing_method`, `measurement`,
`collection_year`, `country`, `isolation_source_category` into the cohort for later
stratification. *Outputs:* `cohort_v2.csv` (~8,172 isolates), exclusion ledger,
`cohort_audit.txt` where the arithmetic closes. *Validation:* retained + excluded = input,
with named reasons; R/S ≈ 40/60 %; label-conflict count reported, not hidden.
*Failure modes:* phenotype table has no genotype columns (expected — that is the point);
some isolates will lack assemblies and must be excluded explicitly.

### M2 — Accession verification and pilot download (2–3 days)

*Purpose:* establish that genomes are actually retrievable before planning at scale.
*Method:* `tools/datasets.exe summary genome accession` in batches to confirm existence, then
download a **stratified pilot of 100 genomes** (balanced R/S, spanning source databases)
into `data/raw/genomes/`, gzipped, with a download ledger recording accession, bytes,
checksum and status. *Validation:* ≥ 95 % retrievable; every FASTA parses with Biopython;
one assembly per accession. *Failure modes:* suppressed/replaced accessions; rate limiting —
batch and retry; version mismatches (`.1` vs `.2`) must be recorded, not silently resolved.

### M3 — QC and independent feature extraction (3–5 days)

*Purpose:* derive features under one pipeline version, replacing the portal's mixed
annotations. *Method:* in **WSL2 Ubuntu**, bioconda-install AMRFinderPlus (pin tool and
database version in the config) and run it over the pilot; compute assembly QC (contig
count, N50, total length, GC) and set explicit inclusion thresholds. Build an isolate-level
matrix with **separate feature blocks**: (A) acquired AMR genes, (B) point mutations,
(C) QC covariates. *Outputs:* `data/processed/features_pilot.parquet`, QC table, version
manifest. *Validation:* agreement with the portal's annotations on the same assemblies —
investigate every disagreement; `marR_S3N` prevalence reproduces §3.5.
*Failure modes:* bioconda/WSL friction; database version drift changing gene names;
fragmented assemblies causing partial hits — report coverage/identity, do not threshold blindly.

### M4 — Rule-based baseline, stated before any ML (1 day)

*Purpose:* define the bar honestly. *Method:* implement the §3.3 rule on independently
derived features; report sensitivity, specificity, balanced accuracy, confusion matrix, and
**characterise the discordant isolates** (which genes, which sources, which lineages).
*Validation:* ≈ 0.98 balanced accuracy on the pilot, else investigate feature extraction.
*Failure modes:* if the rule performs *better* on independent features than on portal
annotations, the portal's mixed pipeline was the noise source — worth reporting.

### M5 — Lineage assignment (3–4 days)

*Purpose:* define the groups that make lineage-aware splitting meaningful.
*Method:* Mash sketches + pairwise distances in WSL2; cluster with PopPUNK and/or distance
thresholds; cross-check against *E. coli* phylogroups (ClermonTyping) and MLST for
biological interpretability. Run a **sensitivity analysis across thresholds** rather than
asserting one — the brief is right that no threshold is universally correct.
*Outputs:* `lineage_assignments.csv`, cluster-size distribution, threshold sensitivity table.
*Validation:* clusters are stable across thresholds and concordant with phylogroups;
report how resistance prevalence varies by cluster (the Yu et al. confounding check).
*Failure modes:* one giant cluster or all singletons (threshold wrong); lineage confounded
with source database (§3.4) — must be measured and reported, not assumed away.

### M6 — Scale-up to the full cohort (2–4 days, mostly unattended)

Download and process all ~8,172 genomes; re-run M3–M5 at full scale. *Validation:* the
pilot's conclusions hold. *Failure mode:* long runtimes — run in background, checkpoint,
log failures per accession.

### M7 — Baseline models under both split regimes (4–6 days) → **V0.2**

*Purpose:* the project's central experiment. *Method:* logistic regression, random forest and
gradient boosting; **nested CV** with all preprocessing and tuning inside the training fold;
two regimes — stratified random CV, and grouped CV where whole lineages are held out; fixed
seeds, repeated runs, metrics with confidence intervals (balanced accuracy, AUROC, AUPRC,
precision, recall, F1, confusion matrix) **plus the M4 rule as a row in every table**.
*Validation:* a deliberate leak test — unit tests asserting no group appears in both sides of
a grouped split, and that scores drop when a leak is injected. *Failure modes:* leakage via
preprocessing (the one error that would invalidate everything); unstable estimates from small
held-out groups; source/lineage confounding.

### M8 — Calibration, uncertainty and abstention (4–6 days) → completes V0.2

*Purpose:* test the reliability hypothesis. *Method:* reliability curves, Brier score,
calibration slope/intercept, ECE with binning caveats; Platt scaling and isotonic regression
fitted **only on training-fold data**; coverage–risk curves for confidence-based abstention;
check whether abstained predictions are enriched for the discordant isolates of §3.3.
Consider conformal prediction for distribution-free coverage guarantees — the Inda-Díaz and
Corvelo Benz papers make this the current standard, and it is a strong V1.0 differentiator.
*Validation:* calibration compared like-for-like between regimes; abstention evaluated as
enrichment over the base discordance rate, not in the abstract.
*Failure modes:* too few errors to calibrate against (0.98 accuracy means ~150 errors — this
is the real statistical constraint, and it must be stated); ECE instability with few
positives in bins; over-claiming from a single split.

**Defer to V1.0+ (not now):** k-mer features, additional antibiotics or species, the
prediction interface, the dashboard, HPC migration.

---

## 7. The exact first technical task

**Rebuild the cohort from `phenotype.parquet` instead of `phenotype_genotype_merged.parquet`
(M1), after a first git commit (M0).**

Rationale: every later milestone depends on who is in the cohort. Downloading genomes for
the current 3,917-isolate cohort would spend days of work and tens of GB on a sample that is
conditioned on the outcome variable, discards 86 % of susceptible isolates, and bakes in an
imbalance that does not exist in the data. Fixing it first roughly doubles the cohort, nearly
balances the classes, removes the need for most imbalance machinery, and closes the 3,918 vs
3,917 question with a logged, auditable exclusion ledger.

Concretely, in order:

1. `git add -A && git commit` — get the existing work under version control.
2. Write `configs/cohort.yaml` (release URL, organism, antibiotic, inclusion rules, seed).
3. Write `scripts/01_build_cohort.py` v2 against `phenotype.parquet`, with a full exclusion
   ledger and metadata carry-through.
4. Re-run `02_validate_assemblies.py` on the new manifest.
5. Confirm the audit arithmetic closes, then proceed to M2.

Two things to decide before M2, which I cannot settle from the repository alone:

- **Cohort size for the pilot** — I recommend 100 genomes stratified by phenotype and source
  database, which is enough to validate the toolchain and still fast.
- **Whether to recover the 2,002 isolates that have MIC values but no SIR label** by applying
  CLSI/EUCAST breakpoints. This would grow the cohort further and is methodologically
  defensible (CABBAGE itself does this with the AMR R package), but it is a labelling
  decision with scientific consequences and should be a deliberate, documented choice —
  not something I make silently.
