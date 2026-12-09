# AMR-TRACE — Development Roadmap: current state → V0.2

**Date:** 2026-12-09
**Companion documents:** [`00_project_assessment.md`](00_project_assessment.md) (findings and
rationale), [`01_literature_review.md`](01_literature_review.md) (prior art and gap).

This roadmap is milestone-based and dependency-ordered. Do not run milestones out of order:
M1 changes who is in the cohort, and everything downstream depends on that.

---

## Status board

| Milestone | Deliverable | Effort | State |
|---|---|---|---|
| **M0** | Version control, config, pinned requirements | < 1 h | **done** (commit `9f86d87`) |
| **M1** | Cohort rebuilt from unconditioned phenotype source | 1–2 d | **done** — 8,172 isolates, 40.3 % R |
| **M2** | Accession verification + 100-genome pilot download | 2–3 d | **done** — 8,170/8,172 usable, 100 downloaded |
| **M3** | QC + independent AMRFinderPlus features (WSL2) | 3–5 d | **next** |
| **M4** | Rule-based baseline, stated before any ML | 1 d | blocked by M3 |
| **M5** | Lineage assignment (Mash/PopPUNK) + threshold sensitivity | 3–4 d | blocked by M3 |
| **M6** | Scale-up to full cohort (~8,172 genomes) | 2–4 d | blocked by M4, M5 |
| **M7** | Baseline models, random vs lineage-aware CV | 4–6 d | **= V0.2 core** |
| **M8** | Calibration, uncertainty, abstention | 4–6 d | **completes V0.2** |

Total: roughly 4–6 weeks of part-time undergraduate work. All of it fits on the existing
laptop (see assessment §4) — no HPC dependency anywhere in V0.1–V0.2.

---

## M0 — Repository hygiene

**Why now.** Nothing is committed; `git log` reports no commits. All existing work is one
mistake away from gone.

**Steps**
1. `git add -A && git commit` (the audit scripts, cohort metadata and these docs).
2. `configs/cohort.yaml` — release URL, release tag `2026-07`, organism, antibiotic,
   inclusion rules, `random_seed: 42`.
3. `requirements.txt` from `pip freeze` (pin every version; `pandas 3.1.0`,
   `scikit-learn 1.9.1`, `duckdb 2.0.0`, `biopython 1.88`).
4. `README.md` stating plainly what is done and what is not.

**Validation** — fresh clone + `pip install -r requirements.txt` reproduces the environment;
`git log` shows the commit.

---

## M1 — Cohort rebuild (THE FIRST REAL TASK)

**Scientific purpose.** Remove the selection bias documented in assessment §3.2. The current
cohort is drawn from `phenotype_genotype_merged.parquet`, which exists only where an AMR
annotation was found — so cohort membership is conditioned on the predictor. It retains
97.1 % of resistant isolates but only 14.3 % of susceptible ones.

**Inputs** — `https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2026-07/phenotype.parquet`

**Method** — rewrite `scripts/01_build_cohort.py`:
- read `phenotype.parquet`, filter *E. coli* + tetracycline;
- aggregate to one row per (BioSample, assembly);
- resolve conflicting R+S labels **explicitly and loudly** (3 such isolates exist in the
  full table; the current script drops them silently — the direct cause of the 3,918 vs
  3,917 confusion);
- carry metadata through for later stratification: `database`, `ast_standard`,
  `laboratory_typing_method`, `measurement`, `measurement_sign`, `measurement_units`,
  `collection_year`, `country`, `isolation_source_category`;
- write an **exclusion ledger**: one row per excluded isolate with a reason code.

**Outputs (produced — the v1 files are preserved in git at `9f86d87`)**

| File | Content |
|---|---|
| `data/metadata/cohort.csv` | **8,172 isolates, 40.3 % R / 59.7 % S**, with provenance metadata |
| `data/metadata/cohort_exclusions.csv` | all 2,631 excluded isolates + reason code |
| `data/metadata/assembly_manifest.tsv` | 8,172 accessions to download |
| `data/metadata/cohort_audit.txt` | accounting that closes, with source-choice rationale |
| `configs/cohort.yaml` | the cohort definition, no longer hard-coded |
| `tests/test_cohort.py` | 17 integrity tests, all passing |

**Result**

```
Input phenotype rows                 : 10,844
Distinct (biosample, assembly) groups: 10,803
  included                           :  8,172   (resistant 3,291 / susceptible 4,881)
  excluded                           :  2,631
    no_sir_label                            : 2,002
    no_assembly_id                          :   581
    intermediate_only                       :    45
    conflicting_resistant_and_susceptible   :     3
```

Arithmetic closes at both levels (grouped rows == input rows; included + excluded ==
groups), asserted in the script rather than checked by eye.

**Validation performed**
- ✅ arithmetic closes exactly, enforced by assertions;
- ✅ R/S = 40.3/59.7 %, not 82/18 %;
- ✅ all 3 conflicting-label isolates named in the ledger, including
  `SAMEA4652178` — the isolate that caused the 3,918 vs 3,917 confusion;
- ✅ no duplicate isolates; 0 samples with multiple assemblies, 0 assemblies with
  multiple samples;
- ✅ all 8,172 accessions format-valid GCA (script 02 re-run);
- ✅ tests verified to have teeth: the balance and size tests both *fail* when pointed at
  the old merged-derived cohort.

**Discovered during validation** — 23 assemblies in the old cohort are absent from the
new one. Not a defect: the phenotype table calls them *Shigella*, the merged table calls
them *E. coli* (assessment §3.6). Raises Decision 3 below.

---

## M2 — Accession verification and pilot download

**Scientific purpose.** Confirm genomes are actually retrievable, and measure real storage
and runtime costs, before committing to the full cohort.

**Method** (PowerShell, `tools/datasets.exe` v18.40.0 is already present)
1. Batch-query accession existence (`datasets summary genome accession`) — format validity
   proves nothing about retrievability.
2. Select a **stratified pilot of 100**: balanced R/S, spanning source databases and
   collection years, fixed seed. *(This replaces the absent `03_prepare_pilot.py`, whose
   10 R + 10 S design is too small to characterise anything and is unbalanced with respect
   to source.)*
3. Download to `data/raw/genomes/`, **keep gzipped** (~1.5 MB each ⇒ ~150 MB pilot,
   ~12 GB full cohort).
4. Write a download ledger: accession, bytes, checksum, status, timestamp.

**Result — completed 2026-12-09**

Scripts: `03_verify_accessions.py`, `04_prepare_pilot.py`, `05_download_genomes.py`.

*Verification of all 8,172 accessions against NCBI:*

| Verdict | Count |
|---|---:|
| ok | **8,170** (99.98 %) |
| biosample_mismatch | 1 |
| organism_mismatch | 1 |

All 8,172 exist at NCBI and all are status `current` — no suppressed or replaced
assemblies. Assembly levels: 7,826 Contig, 273 Scaffold, 65 Complete Genome, 8 Chromosome.
Genome lengths 4.40–6.49 Mb (none outside 4.0–6.5), GC 49.5–51.0 %, so no contamination
signal. 26 assemblies exceed 500 contigs and are the QC-threshold candidates for M3.

The two rejections both matter more than their count suggests:

- **`GCA_002284675.1`** — the cohort maps it to BioSample `SAMEA103923480`, NCBI maps it to
  `SAMN07198922`. A different sample entirely. Had this gone unchecked the tetracycline
  phenotype of one isolate would have been attached to another isolate's genome, and
  nothing downstream would have revealed it. This single finding justifies the verification
  step on its own, and it means **the AMR Portal's phenotype-to-assembly linkage is not
  error-free** — a limitation worth stating in any write-up.
- **`GCA_047859745.1`** — the phenotype table calls it *E. coli*, NCBI calls it
  *Shigella flexneri*. The mirror image of §3.6, and consistent with Decision 3, so
  excluding it is correct.

*Pilot:* 100 genomes, 46 R / 54 S, spanning 14 source-database combinations, including
both fragmentation extremes. Seeded and reproducible.

*Download:* 100/100 succeeded, **154 MB gzipped, 1.58 MB per genome**, which projects to
**~13 GB for all 8,172** — comfortable against 218 GB free. Every genome's total sequence
length matches NCBI's declared value exactly; SHA-256 recorded per file.

**Validation performed**
- ✅ ledger accounts for all 100, one entry per accession, zero failures;
- ✅ length verified against NCBI's declared value for every genome;
- ✅ checksums and FASTA parsing re-checked independently of the writing script;
- ✅ 16 new tests (37 total, all passing), with the biosample-linkage and truncation tests
  confirmed to catch injected faults rather than passing vacuously.

**Bug found and fixed during validation** — the first run quarantined 4 genomes for
"contig mismatch". The check was wrong, not the data: at Scaffold and Chromosome level a
FASTA holds scaffolds or replicons while NCBI's `number_of_contigs` counts the contigs
beneath them (115 scaffolds over 116 contigs; 5 replicons over 12 contigs). Total length
matched exactly in all four cases. The record-count check now applies only to Contig-level
assemblies, while the length check — the one that actually catches truncation — stays
strict for all.

**Carry forward to M3** — `cohort.csv` still contains the 2 rejected isolates by design;
it is the phenotype-derived cohort, and verification is a separate, documented gate.
Downstream steps must join on `verification == 'ok'`, which gives an effective modelling
cohort of **8,170**.

---

## M3 — QC and independent feature extraction

**Scientific purpose.** The brief's own commitment: derive features independently rather than
trusting the portal's annotations. This also fixes a real defect — the portal's E. coli
annotations mix **mettannotator 1.5.0 "Fast" (13,497 assemblies)** with **1.6.0 "Full"
(10,047)**, i.e. two different pipelines in one feature space.

**Method** — in **WSL2 Ubuntu 24.04** (already installed; AMRFinderPlus, Mash and PopPUNK are
Linux/bioconda tools):
1. Install AMRFinderPlus via bioconda; **pin tool version and database version in
   `configs/`** and record both in the output manifest.
2. Run over the pilot; parse to isolate-level features.
3. Compute assembly QC: contig count, N50, total length, GC%. Set explicit inclusion
   thresholds and justify them.
4. Build the matrix with **three separate, clearly labelled feature blocks**:
   - **(A)** acquired AMR genes (`element_subtype == AMR`) — `tet(A)`, `tet(B)`, `tet(M)`, …
   - **(B)** point mutations (`element_subtype == POINT`) — `marR_S3N`, `soxS_A12S`, …
   - **(C)** QC covariates.

**Why blocks matter.** `marR_S3N` is annotated as tetracycline-linked but is carried by 615
susceptible vs 161 resistant isolates (assessment §3.5). Mixing it into one undifferentiated
feature set will degrade performance and look like a modelling failure when it is a
feature-definition failure.

**Validation** — compare against the portal's annotations on the same assemblies and
**investigate every disagreement**; `marR_S3N` prevalence should reproduce the audit.

**Failure points** — bioconda/WSL friction (budget a day); AMRFinderPlus database updates
renaming genes (hence pinning); fragmented draft assemblies producing partial hits — report
coverage and identity rather than thresholding blindly.

---

## M4 — Rule-based baseline

**Scientific purpose.** Establish the honest bar *before* any ML, so no model result can be
presented without its comparator.

**Method** — implement *"acquired tetracycline-class gene present → resistant"* on the
independently derived features. Report sensitivity, specificity, balanced accuracy, AUROC
where applicable, confusion matrix. Then **characterise the discordant isolates**: which
genes, which sources, which lineages, which MIC values.

**Reference figures from the portal's annotations** (assessment §3.3, full cohort):

```
TP=3190  FN=85  TN=4796  FP=66
sensitivity 0.974 | specificity 0.986 | balanced accuracy 0.980
discordant: 151 / 8,137 (1.86 %)
```

**Validation** — ≈ 0.98 balanced accuracy on the pilot; a large deviation means the feature
extraction is wrong, and that is what this milestone is for.

**Consequence to internalise:** with ~0.98 achievable from one rule, **accuracy is not the
contribution.** Reliability under lineage shift is. Plan the narrative accordingly.

---

## M5 — Lineage assignment

**Scientific purpose.** Define the groups that make lineage-aware splitting meaningful, and
measure how much resistance is confounded with population structure (the Yu et al. 2025
effect).

**Method** (WSL2)
1. `mash sketch` all genomes; `mash dist` for pairwise distances.
2. Cluster with **PopPUNK** and/or distance thresholds.
3. Cross-check against *E. coli* **phylogroups (ClermonTyping)** and **MLST** for biological
   interpretability.
4. **Threshold sensitivity analysis** — report cluster counts and downstream split behaviour
   across a range of thresholds. Do not assert a single "correct" identity cutoff; the brief
   is right that none is universal.

**Outputs** — `data/processed/lineage_assignments.csv`, cluster-size distribution, threshold
sensitivity table, resistance prevalence per cluster.

**Validation** — clusters stable across nearby thresholds and concordant with phylogroups;
prevalence-by-cluster reported.

**Failure points** — one giant cluster or all singletons (threshold wrong); **lineage
confounded with source database** (assessment §3.4) — this must be measured and reported,
not assumed away, because a lineage-aware split will partly act as a source split.

---

## M6 — Scale-up

Download and process all ~8,172 genomes; re-run M3–M5 at full scale. Budget ~2–6 h for
AMRFinderPlus across 12 cores, plus download time. Run in the background, checkpoint, log
per-accession failures. **Validation:** the pilot's conclusions still hold.

---

## M7 — Baseline models under both split regimes → V0.2 core

**Scientific purpose.** The project's central experiment.

**Method**
- Models: logistic regression, random forest, gradient boosting (class weighting where
  needed — though M1 largely removes the imbalance problem).
- **Nested cross-validation**, with all preprocessing, feature selection and hyperparameter
  tuning **inside the training fold**.
- Two regimes, same data, same models:
  - **(A)** stratified random CV;
  - **(B)** grouped CV holding out whole lineages (`GroupKFold` / `StratifiedGroupKFold` on
    M5 assignments).
- Fixed seeds, repeated runs, metrics with confidence intervals.
- Report balanced accuracy, AUROC, AUPRC, precision, recall, F1, confusion matrix —
  **with the M4 rule as a row in every table.**
- Stratify results by source database and AST standard.

**Validation — this is the milestone that can silently invalidate the whole project**
- Unit tests in `tests/` asserting **no group appears on both sides of a grouped split**.
- A deliberate **leak-injection test**: scores must drop when a leak is introduced. If they
  do not, the test is not testing anything.
- Verify preprocessing is fitted on training folds only.

**Failure points** — leakage through preprocessing (the fatal one); unstable estimates when
held-out lineages are small; source/lineage confounding.

---

## M8 — Calibration, uncertainty and abstention → completes V0.2

**Scientific purpose.** Test the reliability hypothesis — the actual research claim.

**Method**
- Reliability curves, **Brier score**, **calibration slope and intercept** (preferred over
  ECE alone — Van Calster et al. 2019), ECE with explicit binning caveats.
- Platt scaling and isotonic regression, **fitted only on training-fold data**.
- **Coverage–risk curves** for confidence-based abstention.
- **The key pre-specified test:** are abstained predictions enriched for the ~1.9 %
  discordant isolates, relative to the base rate?
- Compare calibration like-for-like between regime A and regime B.
- Consider **conformal prediction** for distribution-free coverage guarantees (Inda-Díaz
  2026; Corvelo Benz 2026) — this is where the field now is, and a strong V1.0 differentiator.

**Validation** — calibration compared under both regimes; abstention evaluated as
*enrichment over base discordance rate*, not in the abstract; all claims accompanied by
uncertainty intervals.

**Failure points**
- **The binding statistical constraint:** ~0.98 accuracy over ~8,100 isolates leaves only
  ~150 errors. Calibration and abstention analyses are powered by *errors*, not by samples.
  State this limitation explicitly rather than over-claiming from a handful of cases.
- ECE instability with few positives per bin.
- Over-claiming from a single split — use repeated runs.

---

## Explicitly deferred to V1.0+

k-mer / unitig feature representations; additional antibiotics or species; the prediction
interface; the visualisation dashboard; HPC migration. None of these should start before M8
is complete and its results are honestly characterised.

---

## Three decisions needed from the team

**Decision 1 — pilot size.** Recommendation: **100 genomes** stratified by phenotype and
source database. The brief's 20 (10 R + 10 S) is too small to characterise QC or runtime and
ignores source stratification.

**Decision 2 — the 2,002 MIC-only isolates.** There are 2,002 isolates that have an assembly
and a tetracycline MIC but **no SIR label**. Applying CLSI/EUCAST breakpoints would recover
them and grow the cohort by ~25 %. This is methodologically defensible — CABBAGE itself does
this with the AMR R package v3.0.0, and Aselstyne et al. 2026 report up to 19 % label swaps
and 56 % data enlargement from breakpoint relabelling. But it is a **labelling decision with
scientific consequences** (which breakpoint version, which standard, how to treat
intermediate) and must be a deliberate, documented choice by the team — not a silent default.

Recommendation: **defer to after M7**, then test it as a sensitivity analysis. It is a strong
V0.3 result ("does relabelling by current breakpoints change the reliability conclusions?")
and a distraction before V0.2.

**Decision 3 — *Shigella*.** The phenotype table holds **1,386 *Shigella* isolates with
tetracycline AST and an assembly** (989 R / 394 S), currently excluded because the cohort
is defined as *E. coli* by the phenotype table's own species field. But *Shigella* is
phylogenetically *inside* the *E. coli* species complex, and genome-based taxonomy in the
genotype table reassigns 34 of these assemblies to *E. coli* outright (assessment §3.6).

Three options:

| Option | Effect |
|---|---|
| **A. Exclude** (current) | Clean, consistent, matches the brief's stated scope. Cohort 8,172 |
| **B. Include as *E. coli*** | Cohort ~9,558; adds deep, strongly differentiated lineages — arguably the *best available* natural test of lineage-aware evaluation, since they are genuinely "previously unseen lineages". Changes the organism scope and the clinical framing |
| **C. Hold out as an external validation set** | Keeps the primary cohort as-is *and* gains a biologically motivated out-of-lineage test set. Strongest option scientifically |

Recommendation was option C. **DECIDED 2026-12-09: option A — keep *Shigella* excluded.**
Recorded in `configs/cohort.yaml`. The cohort stays at 8,172 isolates and M2 downloads
8,172 accessions.

Consequence to state in any write-up, so the scope is not overclaimed: the cohort is
*E. coli* **as declared by submitters**, not as defined by genome-based taxonomy. Claims
about generalising to "previously unseen lineages" therefore exclude the *Shigella*
clades, which are among the most divergent lineages within the complex. If a reviewer asks
why, the answer is scope consistency with the project brief — not that the isolates were
unavailable.
