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
| **M3** | QC + independent AMRFinderPlus features (WSL2) | 3–5 d | **done** — 100/100 annotated, 95 × 83 matrix |
| **M4** | Rule-based baseline, stated before any ML | 1 d | **done** — BA 0.9787 [0.9454, 1.0000], 2/95 discordant |
| **M5** | Lineage assignment (Mash/PopPUNK) + threshold sensitivity | 3–4 d | **pilot validated** — 35 lineages, 0 STs split; full cohort gated |
| **M6** | Scale-up to full cohort (~8,172 genomes) | ~21 h compute | M5 run 2026-12-14; blocked by M5 review |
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

### M3 outcome (2026-12-09) — done

**Installation.** AMRFinderPlus **4.0.23** with database **4.0 / 2025-07-16.1**, BLAST 2.17.0+,
HMMER 3.4, installed via micromamba 2.10.0-0 (a 19 MB static binary, not a full conda
distribution) under `~/amrtrace` in WSL2. The installer itself is pinned by version **and**
verified against a recorded SHA-256 before it is made executable — an install step that fetches
`latest` is not pinned, and a milestone built on one is not reproducible.
`configs/amrfinder.yaml` declares the versions;
`configs/amrfinder_versions.lock.json` records what is actually installed, including package
checksums, and `scripts/06_setup_amrfinder.py` refuses to proceed unless the two agree.

The pin holds for a mechanical reason worth knowing: `amrfinder_update` fetches the newest
database *compatible with the installed tool*, and with 4.0.23 it reports that 2026-10-29.1
exists but requires software 4.2, then installs 2025-07-16.1.

**Annotation.** 100/100 pilot genomes annotated, 3,316 element rows, zero failures, zero
genomes with no output. Measured throughput **9.41 s/genome** wall at 3 jobs × 4 threads.

**QC.** Our own measurements of the FASTA files reproduce NCBI's declared **total length,
contig count and contig N50 exactly for 100/100** genomes — which also confirms that splitting
records at runs of ≥ 10 N reproduces NCBI's contig boundaries. GC% agrees for 100/100 once
compared on NCBI's published 0.5 pp grid (NCBI quantises it; only 50.0, 50.5 and 51.0 occur).
5 genomes fail QC, all on contig count and/or N50.

**Feature matrix.** 95 isolates × 83 columns: **52** acquired genes (block A), **14** point
mutations (block B), **11** QC covariates (block C), 3 metadata columns carried for
stratification only. `tet(A)` 25/95, `tet(B)` 21/95, `tet(M)` 2/95. `marR_S3N` 6/95.

**Portal comparison — the main scientific result of M3.** Against the portal's own
annotations for the same assemblies:

| | acquired genes | point mutations |
|---|---|---|
| assemblies compared | 98 (2 have no portal rows) | 98 |
| identical gene sets | 27 (27.6 %) | 70 (71.4 %) |
| median Jaccard | 0.833 | 0.833 |
| calls only the portal made | **5** | **0** |
| calls only we made | **110** | **40** |

The asymmetry is almost entirely explained by the portal's annotation **mode**, not by
assembly quality:

- mettannotator **Full**: median Jaccard **1.000**, 0 portal-only, 16 ours-only
- mettannotator **Fast**: median Jaccard 0.800, 5 portal-only, **94** ours-only
- Spearman ρ(contig count, calls only we made) = **+0.024** — i.e. fragmentation explains
  nothing. The prediction that nucleotide mode would gain most on fragmented assemblies was
  **not supported**, and the audit says so.

**And the mode is determined by provenance.** Every "Full" assembly in the pilot carries NDARO
in its source set; no "Fast" assembly does. Since source database already correlates with
resistance prevalence (16.8 % NARMS to 64.2 % PATRIC, assessment §3.4), the portal's
annotation pipeline is confounded with isolate provenance, which is confounded with the label.
Mode against phenotype directly is not significant in the pilot (42.5 % vs 52.0 % resistant,
Fisher p = 0.49, underpowered at n = 98) — but the structural confound through source is
unmistakable.

**This retrospectively justifies the brief's instruction to derive features independently.**
Using portal annotations as features would have injected a batch effect aligned with
provenance and therefore partly with the label.

**Investigated disagreements** (the brief requires every one to be examined):

- **`emrD` — ours 56, portal 0**, the single largest discrepancy. `plus` scope, 100 % coverage,
  99.5 % identity. Not explained by `--plus` (the portal does call other `plus`-scope genes:
  `acrF` 95, `blaEC` 89) and not explained by organism suppression (its reference accession
  `EFF04178.1` is absent from the database's 18-row `AMRProt-suppress.tsv`). The remaining
  explanation is the protein-versus-nucleotide reference path, which the portal's table does
  not record enough detail to confirm. **Watch it in M7 feature importance.**
- **Portal-only `ampC`, `erm`, `gar`** (1 assembly each) — family-level symbols without allele
  suffixes, i.e. a reference-catalogue naming difference, not biology.
- **Partial and disrupted calls**: 52 of 1,214 AMR rows (4.3 %). `catB3` (8/8 isolates),
  `blaTEM` (4/4), `blaCTX-M` (1/1), `blaCMY` (1/1) and `aph(6)-Ic` (1/1) rest **entirely** on
  partial evidence at 60–71 % coverage. **Checked for the target genes: of 42 isolates with a
  tetracycline call, 0 depend solely on a partial hit**, so M4 is unaffected either way.

**Does fragmentation cost features?** Spearman ρ(distinct AMR symbols, contig count) =
**−0.178**, and QC-failed and QC-passed genomes have the **same** median distinct feature count
(8.0). Element *row* counts do rise with fragmentation, but duplicated rows do not correlate
with contig count (ρ = +0.015), so the row effect is not gene-splitting. See Decision 5.

**Verification.** 67 tests pass (30 new). 8 of 8 deliberately injected faults were caught —
corrupted contig counts, shifted GC%, a flipped QC verdict, a flipped feature cell, an inflated
dictionary prevalence, an undocumented column, broken set arithmetic, and a point mutation
relabelled into block A. Re-running scripts 08 and 09 reproduces every output byte-for-byte.

One real bug was found and fixed by its own test: feature prevalence in the dictionary was
being counted over all annotated genomes while the matrix contained only the QC-passing subset,
overstating every gene's prevalence.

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

### M4 outcome (2026-12-09) — done

**Pre-specified first, in a commit of its own.** The rule and all three sensitivity analyses
went into `configs/amrfinder.yaml` in `53ae039`, which contains no results and no evaluation
code. `scripts/11_rule_baseline.py` came afterwards. The gene list was fixed earlier still,
in M3 (`4bbfc46`). Pre-specification is therefore checkable from `git log`, not asserted in
prose.

**Primary result** — 95 isolates (42 R, 53 S), features from our own AMRFinderPlus run:

```
TP 41   FN  1
FP  1   TN 52

sensitivity       0.9762  [0.8768, 0.9958]
specificity       0.9811  [0.9006, 0.9967]
balanced accuracy 0.9787  [0.9454, 1.0000]
PPV               0.9762  |  NPV 0.9811
discordant        2 / 95  (2.11 %)
```

Intervals are 95 % Wilson, except balanced accuracy (stratified bootstrap, 10,000 resamples,
seed 42). **No AUROC is reported**: the rule is deterministic, and for a binary predictor the
area under the ROC curve is exactly (sensitivity + specificity) / 2, which is the balanced
accuracy already given. The roadmap's "AUROC where applicable" is answered: it is not
applicable.

**Against the reference.** The full-cohort figure from the portal's annotations is 0.980; the
pilot gives 0.9787, well inside the interval. This is a sanity check on M3's feature
extraction, not an equivalence test — the pilot was deliberately stratified and
over-represents fragmentation extremes, so it is not a random sample of the cohort and its
balanced accuracy is not an unbiased estimate of the cohort's. The check it was meant to
provide, that M3 did not produce the wrong features, passes.

**The rule reads the long table, not the matrix.** The rare-feature filter
(`min_isolate_count: 2`) is a modelling convenience, not part of the rule: a tetracycline gene
carried by one isolate would be dropped from the matrix and that isolate would become a false
negative for an administrative reason. Verified that both routes agree on all 95 isolates and
that no tetracycline gene was dropped, so the baseline and an M7 model reading the matrix see
the same evidence. Re-check this after M6, where a rare tet gene across 8,170 genomes is more
likely.

#### Sensitivity analyses, with the expectations recorded beforehand

| Variant | Balanced accuracy | vs primary | Pre-registered expectation |
|---|---|---|---|
| `exclude_partial_calls` | 0.9787 | +0.0000 | "change nothing" — **held** |
| `include_marR_S3N` | 0.9409 | −0.0377 | "reduce specificity" — **held** |
| `portal_features` | 0.9668 | −0.0119 | (no direction stated) |

`marR_S3N` is carried by 6 of the 95 isolates: 2 resistant, 4 susceptible. Both resistant
carriers already had a tetracycline gene, so they were true positives already; all four
susceptible carriers had none, so each becomes a new false positive (FP 1 → 5). Adding the
mutation therefore contributes **4 false positives and 0 true positives** — it cannot help
and can only hurt, confirming assessment §3.5's anti-predictive finding on the pilot. It
stays out of the rule.

#### The portal-features variant is a negative result, and that is the honest reading

The headline −0.0119 is **entirely one assembly**, `GCA_032332215.2`, which the portal's
genotype table does not cover at all and which the rule therefore defaults to susceptible.
Restricted to the 94 isolates the portal does annotate — the only fair comparison:

```
our features   : TP 40 FN 1 FP 1 TN 52   BA 0.9784
portal features: TP 40 FN 1 FP 1 TN 52   BA 0.9784
```

The two sources nominate **exactly the same isolates** as tetracycline-positive. M3 found we
call 110 acquired determinants the portal does not, but **none of them is a tetracycline
determinant**, so none reaches this baseline. Deriving features independently bought
independence from the portal's pipeline and coverage of the assemblies it omits — **not a
better tetracycline baseline.** Any claim that M3 improved the baseline would be unsupported,
and the write-up must not make one.

#### Both discordant isolates, characterised

**False negative — `GCA_049354845.1`** (resistant, `< 6 mm` disk diffusion, SFM; NCBI
antibiogram). No tetracycline determinant. Carries `acrF`, `blaEC`, `mdtM` — but these are
carried by 93/95, 89/95 and 75/95 isolates respectively, **including the correctly classified
susceptible ones**, so their presence explains nothing about this isolate. Efflux
*upregulation* is a plausible mechanism and this feature set cannot see it: expression is not
represented at all. That is a limitation to record, not a mechanism to claim. The assembly is
a **single contig**, so a gene lost to fragmentation or an assembly gap is ruled out — the
determinant is genuinely absent from the sequence.

**False positive — `GCA_051175635.1`** (susceptible, `<= 4 mg/L` broth dilution, CLSI).
Carries `tet(B)` at 100 % coverage by exact match, so the gene is unambiguously present and
intact. The measurement is a censored value at the CLSI susceptible breakpoint, i.e. the
highest value still called susceptible. Gene presence does not entail expression, and an
isolate measured at the breakpoint can be called susceptible while carrying a functional
determinant. **Not evidence of a labelling error.**

Measurement values mix units across the cohort — `mg/L` from broth dilution, `mm` of zone
diameter from disk diffusion, where a *small* zone means resistant. They are not comparable,
and the audit reports each isolate's method alongside its value for that reason.

**Lineage is the one axis not characterised**, because lineages are not assigned until M5.
Re-read the discordant section after M5: if discordant isolates cluster by lineage, that is
the project's research question rather than a nuisance.

#### What M7 must do with this

Report every model against **0.9787** on this population, and against **0.980** on the full
cohort after M6. A model that does not beat one if-statement by more than
[0.9454, 1.0000] has not been shown to add anything — and saying so plainly is a result.

With ~0.98 from a single rule, **accuracy is not the contribution.** Calibration, uncertainty
and abstention under lineage shift are. This milestone is what keeps that claim honest: it
shows how little headroom exists on accuracy, which is exactly why the interesting question is
whether a model knows when it is wrong.

**Outputs** — `results/tables/rule_baseline_pilot.csv` (per-isolate predictions with
determinants, measurement, source and QC), `rule_baseline_discordant_pilot.csv`,
`rule_baseline_pilot_audit.txt`. 86 tests pass; all three outputs are byte-identical across
repeat runs.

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

### M5 outcome (2026-12-10) — pilot validated, full cohort deliberately not started

**Method selected: average-linkage clustering of mash distances at 0.011500**
(mash 2.3, s=10000, k=21), with MLST (Achtman scheme) as the independent
cross-check. PopPUNK 2.7.8 was evaluated and rejected on evidence, not on effort.

**Specified before measuring, in `656e71e`.** That commit contains the three
candidate methods, each with the concern that might rule it out, and six
criteria — and no clustering and no selection. The two-stage split differs from
M4's on purpose: there the rule could honestly be pre-specified in full, whereas
here the choice genuinely depended on measurements, so pre-specifying a winner
would have been false. What was fixed in advance is *how* the winner would be chosen.

#### C1 — label leakage (the criterion with veto power): PASS, and my concern was wrong

The registered worry: mash distance counts accessory content, tetracycline
determinants are largely plasmid-borne, so isolates sharing a resistance plasmid
might be drawn together *by the resistance itself* — and a lineage-aware split
built on that would leak the label it exists to hold out.

| comparison | sharing pairs | other | median distance | P(sharing closer) | p |
|---|---|---|---|---|---|
| all pairs | 861 | 3,604 | 0.027155 vs 0.028488 | 0.5572 | 1.8 × 10⁻⁷ |
| within the same ST | 24 | 93 | 0.002989 vs 0.002252 | **0.3573** | 0.032 |

The within-ST comparison is the informative one: resistant isolates genuinely do
cluster phylogenetically — that is the effect this project studies — so finding
sharing pairs closer *overall* proves nothing. Holding ancestry approximately
constant is what separates shared descent from shared accessory content. Within a
sequence type the association does not merely vanish, it **reverses**.

**The pre-registered concern was not supported.** Recorded as refuted rather than
quietly dropped. Two real limits travel with it: the reversal rests almost
entirely on ST131 (66 of 117 within-ST pairs, 15 of 24 sharing pairs; ST167 shows
nothing), so only the *absence of the dangerous direction* is established, not the
reversal itself — and 117 pairs is little power. **Both C1 and C6 must be re-tested
on the full cohort before the M7 splits are relied upon.**

#### C2–C6 at the operating point

| criterion | result |
|---|---|
| C2 structure | 35 lineages, largest 14 (14.7%), 20 singletons, 5 clusters ≥ 5 — **pass** |
| C3 reproducibility | byte-identical across separate processes — **pass** |
| C4 plausibility | AMI 0.643 / ARI 0.601 vs MLST; **0 of 62 STs split** — **pass** |
| C5 confounding | AMI 0.074 vs source database, 0.072 vs phenotype — **low** |
| C6 fragmentation | OR 2.46, p = 0.145 — **not demonstrated, underpowered** |

**C4 is stronger than AMI 0.643 suggests, and the two directions must be read
separately.** Not one of the 62 sequence types is split across lineages; every
disagreement is a lineage *containing* several STs, which is what a lineage is. AMI
penalises correct coarsening. The merges are recognisable: **L020 = ST167 + ST10 +
ST226** (the ST10 clonal complex), **L007 = ST12 + ST73** (both phylogroup B2
extraintestinal lineages). The pilot's dominant types — ST131 ×12, ST11 ×8, ST167
×5, ST69 ×3, ST1193 ×3 — are the globally dominant AMR-associated *E. coli*
lineages, which is what a cohort drawn from AMR surveillance should contain.

**C5 holds across the whole sweep,** not just the chosen cutoff: across all 180
settings (3 linkages × 60 thresholds) AMI against phenotype never exceeds **0.091**
and against source database never exceeds **0.169**, so it is a property of the
data rather than of the cutoff.
This does **not** mean the cohort is unconfounded — source and phenotype are
severely associated (`NCBI_antibiogram;NDARO;PATRIC` is 81 R / 7 S; the same set
plus `CABBAGE_PubMed_data` is 1 R / 39 S). What C5 establishes is that lineage does
not *add* to that confounding. The source–phenotype association remains an M7 problem.

#### Why PopPUNK was rejected

| | mash lineages | PopPUNK | MLST |
|---|---|---|---|
| clusters | 35 | 64 | 62 |
| singletons | 20 | **53** | 50 |
| STs split | **0** | 4 | — |
| AMI vs MLST | 0.643 | **0.912** | — |

PopPUNK reproduces sequence types rather than lineages (AMI 0.912, ARI 0.917), and
at that granularity holding out a cluster approaches holding out a single isolate,
so a lineage-aware split stops differing from a random one. It also leaves 53 of 95
isolates as singletons and is the *less* clean partition by the measure C4 cares
about — it splits 4 STs, the mash route splits none. C1 had already removed the
reason to prefer its core/accessory decomposition.

#### Three findings worth keeping

1. **The MLST scheme names are a trap.** PubMLST ships `ecoli` (**Pasteur**:
   dinB, icdA, pabB, polB, putP, trpA, trpB, uidA) and `ecoli_achtman_4`
   (**Achtman**: adk, fumC, gyrB, icd, mdh, purA, recA). The obvious-looking name is
   the wrong one. Under Pasteur the pilot typed **66/100** with unrecognisable
   labels (ST43, ST628, ST2); under Achtman, **99/100** with ST131, ST11, ST167.
   Since the whole point of the cross-check is comparability with published
   population structure, this would have silently destroyed C4.
2. **PopPUNK 2.7.8 needs two version constraints**, both found by failure:
   `setuptools<81` (it imports `pkg_resources`, removed in 81) and `graph-tool<3`
   (it calls `graph_tool.all.max_cliques`, which 4.x dropped). Both now pinned and
   asserted. The second fails *after* `--create-db` has done the expensive work.
3. **A version check is not a smoke test.** `mlst --version` and `import PopPUNK`
   both succeeded while every real command failed. `mlst` resolves Perl through
   `#!/usr/bin/env perl`, so calling it by absolute path without the environment's
   bin on `PATH` finds a system Perl whose `@INC` lacks the installed modules. The
   setup script now runs `mlst --list` and imports `PopPUNK.models` — the ends of
   the chains that actually break. M3 taught this lesson; I applied it unevenly.

#### Gate status

All six criteria are satisfied, so the gate in `configs/lineage.yaml` is met and
full-cohort processing is **technically unblocked but has not been started** — the
8,170-genome run is ~13 GB of input and is a separate decision. C1 and C6 pass only
as *not demonstrated*; that qualification must travel with any result built on
these lineages.

**Not done, deliberately:** ClermonTyping phylogroups. The roadmap lists them
beside MLST as a biological cross-check. It is a GitHub tool rather than a pinnable
conda package, and adding an unpinned dependency to duplicate a cross-check that
MLST already provides at 95/95 typed would trade reproducibility for redundancy.
Recorded as a choice, not an oversight.

**Pilot lineage labels do not carry over to the full cohort.** Adding 8,075 genomes
will merge and split these groups, so `L001` here and `L001` there are not the same
lineage. The full-cohort run must assign labels afresh.

**Outputs** — `data/processed/lineage_assignments_pilot.csv`,
`results/tables/lineage_threshold_sensitivity_pilot.csv` (3 linkages × 60
thresholds), `results/tables/lineage_validation_pilot.txt`. 111 tests pass; all
outputs byte-identical across separate processes. M4's results are untouched and
still reproduce at balanced accuracy 0.9787.

### M5 outcome (2026-12-14) — full cohort run, awaiting review

The pilot section above is left as written. Its threshold of 0.011500 and its
statement that the full cohort had deliberately not been started were both true
when recorded, and the acceptance list for this milestone requires the pilot
results preserved rather than revised.

**The cohort selects a different operating point: average linkage at 0.007500**,
not the pilot's 0.011500. Same procedure, same registered C2 filter, same
objective — 135 of 180 settings satisfied C2 and the best MLST agreement among
them sat at 0.007500. The pilot's threshold is retained as a labelled
sensitivity analysis (193 clusters, AMI 0.7338) and did not influence selection.

| | pilot (95) | full cohort (8,144) |
|---|---|---|
| threshold | 0.011500 | **0.007500** |
| lineages | 35 | 570 |
| largest cluster | 14 (14.7%) | 736 (9.0%) |
| singletons | 20 (21.1%) | 195 (2.4%) |
| AMI vs ST | 0.6430 | **0.8699** |
| ARI vs ST | 0.6013 | 0.8296 |

Agreement with MLST is substantially better at scale, and the partition is less
dominated by any single cluster.

**Population.** 8,172 declared → 2 excluded on verification (one biosample
mismatch, one organism mismatch; both passed QC, so verification is the sole
reason) → 8,170 verified → 26 QC failures → **8,144 clustered, 0 unassigned**.
The counts balance and are itemised in the audit.

#### The six registered criteria

| | verdict |
|---|---|
| C1 label leakage | pass — the pre-registered concern is still not supported |
| C2 structure | pass |
| C3 reproducibility | pass — byte-identical across independent processes |
| **C4 biological plausibility** | **qualified** |
| C5 confounding | pass, measured and reported |
| **C6 fragmentation robustness** | **pass (not demonstrated)** |

No criterion failed, so the gate is met — but it is met on **four outright
passes out of six**, and the gate counts only an outright failure as blocking.
Whether that is sufficient is the review's call.

**C4 is qualified because containment does not hold.** 49 of 1,063 sequence
types are split across lineages — 4.6% of STs, but covering 1,880 of 8,144
isolates (23.1%), a median of 2 lineages each and one spanning 32. On the pilot
not one of 62 STs was split. The other direction is unchanged in character: 204
of 570 lineages merge STs, with one ST accounting for a median 67% of each
(quartiles 50–83%), which is the shape of coarsening rather than fusion.

*(Figures corrected 2026-12-14. The first cohort audit counted MLST's untyped
group as a sequence type, which inflated the counts and reported its 45-lineage
scatter as the worst split ST. The correction is described in
[`04_m5_review.md`](04_m5_review.md); the verdict was not affected, and the
pilot's audit is byte-identical because the pilot had no untyped isolates.)*
Whether each split is a real violation or an artefact of cutting a continuous
distance is not settled, and the audit does not claim either way.

#### Two findings that bear on M7 more than the verdicts do

**The QC gate is phenotype-biased.** Resistant isolates fail QC at 0.52%,
susceptible at 0.18% — OR **2.81**, 95% CI [1.25, 6.31], p = 0.0145 over 8,172
isolates. The pilot could not resolve this (its interval reached 46.9); the
cohort does, and the answer is yes. This confounds the evaluated population with
the outcome to be predicted and must be carried into every downstream claim.

**C6 reverses sign under stratification.** The registered crude test gives
OR 0.84, 95% CI [0.59, 1.18], p = 0.3582 — nothing demonstrated, and the
interval still admits a 1.7-fold association in the protective direction.
Stratified by sequence type, Mantel–Haenszel gives OR **2.13**, 95% CI
[1.05, 4.30], p = 0.0430 over 491 strata and 7,510 isolates: an association in
the *opposite* direction whose interval excludes 1. Within sequence types,
fragmented assemblies are more likely to be singletons; across the cohort they
appear less likely, because a rare ST supplies singletons whatever their
assembly quality.

**The registered criterion was not rewritten.** It tests the crude table by
Fisher's exact test and still does. Changing it after seeing which version
returns a significant answer is how a preregistration stops meaning anything.
The consequence, stated in the audit, is that C6's recorded verdict understates
the evidence for an association rather than overstating it.

#### What the review should weigh

- The threshold-selection procedure is **not** part of the registration. It was
  written alongside the pilot analysis and is documented retrospectively in
  `configs/lineage.yaml` under `stage_2_record`. Deterministic and fully
  specified, but not pre-specified.
- The objective maximises agreement with MLST, so the lineages are partly a
  restatement of sequence types rather than independent population structure.
- C1's determinant labels come from the AMR Portal cache, not this project's own
  AMRFinderPlus run, which covers the pilot only. A known and quantified
  substitution (M4: median Jaccard 0.83), not an unexamined one.
- Phylogroup assignment is deliberately omitted, so MLST is the only biological
  cross-check.
- 195 singletons cannot serve as held-out lineages, and M7's fold construction
  has no stated rule for them yet.

**Outputs** — `data/processed/lineage_assignments_full.csv` (SHA-256
`8903adf4722f30a9…`), `results/tables/lineage_threshold_sensitivity_full.csv`,
`results/tables/lineage_validation_full.txt`. 174 tests pass. The pilot's
assignments remain byte-identical at `2c2d355e6f98afb4…`.

**Not tracked by git.** `data/processed/`, `data/interim/` and `results/tables/`
are all gitignored, so none of the above is in version control. The audit is
reproducible from the recorded commands, but the artefact a reviewer reads is
not under revision control.

**M6 is not started.** The six-criterion report is the decision gate.

---

## M6 — Scale-up

Download and process all 8,170 usable genomes; re-run M3–M5 at full scale.

**Compute budget, corrected by measurement.** The earlier estimate of 2–6 h was wrong. M3
measured **9.41 s/genome** wall at 3 jobs × 4 threads on 12 cores, which projects to
**≈ 21 h** for 8,170 genomes, plus ~13 GB of downloads. A single genome with 8 threads took
5.9 s, so the parallel layout is contended and some tuning is available (try 4 × 3 and 6 × 2),
but the honest planning figure is **overnight, not an afternoon** — or the first real argument
for the HPC allocation. `scripts/wsl/11_run_amrfinder.sh` is resumable by design, so an
interrupted run continues rather than restarting.

Run in the background, checkpoint, log per-accession failures.

**Questions this milestone must settle** (all three are underpowered on 100 genomes):
1. **Decision 5**, the QC gate — is QC failure associated with phenotype at n = 8,170?
2. Does the portal's Fast/Full annotation mode associate with phenotype at full scale?
3. Does fragmentation cost distinct features once there are enough fragmented assemblies?

**Validation:** the pilot's conclusions still hold.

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

---

**Decision 4 — which AMRFinderPlus version to pin.** *(raised and provisionally taken in M3,
2026-12-09; needs team confirmation)*

Bioconda still carries **4.0.23** and NCBI still publishes database **4.0 / 2025-07-16.1** —
the pair the AMR Portal 2026-07 release documents. The newest available is 4.2.7 with database
4.2 / 2026-10-29.1.

| Option | Effect |
|---|---|
| **A. Pin 4.0.23 + 2025-07-16.1** (implemented) | Matches the portal's documented release, so the comparison is about pipeline rather than version. Uses a tool a year behind |
| **B. Pin 4.2.7 + 2026-10-29.1** | Better current gene detection, but every portal disagreement becomes attributable to version drift and the comparison loses its diagnostic value |

**Implemented: option A**, in `configs/amrfinder.yaml`.

**One honest limit on the reasoning, found while building the comparison.** The portal's
genotype table does **not** record an AMRFinderPlus version per row — its
`annotation_tool_version` column holds the *mettannotator* version (1.5.0 or 1.6.0). So 4.0.23
is what the release documentation states and **cannot be verified per assembly from the data**.
The M3 comparison therefore measures pipeline mode, possible version differences and parameters
*combined*, and must not be described as isolating one from the others. The audit in
`results/tables/portal_vs_ours_pilot_audit.txt` states this.

Planned regardless of the decision: a **version-sensitivity analysis in M6** — re-run the full
cohort under 4.2.7 + database 4.2 and report how many isolate-level features change. Feature
instability across tool versions is itself a transferability finding.

---

**Decision 5 — the assembly QC gate.** *(raised by M3; recommend deferring to M6)*

`configs/amrfinder.yaml` currently sets `exclude_failures: true`, which drops 5 of 100 pilot
genomes on contig count and/or N50. The pilot evidence does not support that default as
confidently as expected:

- **Cost is measurable.** QC failure is far more common in resistant isolates: **4/46 (8.7 %)
  resistant vs 1/54 (1.9 %) susceptible**, odds ratio 5.05 (Fisher p = 0.18). Applying the gate
  shifts resistance prevalence from 46.0 % to 44.2 %. A filter that removes mostly one class is
  not a neutral preprocessing step.
- **Benefit is not measurable.** QC-failed and QC-passed genomes have the **same median number
  of distinct AMR features (8.0)**, and ρ(distinct features, contig count) is only −0.178. The
  gate's justification is that fragmentation costs detections; on this pilot it does not
  visibly do so.

| Option | Effect |
|---|---|
| **A. Keep the gate** (current) | Conventional, defensible, and the n = 5 evidence against it is far too thin to act on |
| **B. Drop the gate, keep block C** | Retains all isolates and lets the model's dependence on assembly quality be measured directly rather than pre-empted |
| **C. Report both** | Primary analysis gated, sensitivity analysis ungated |

**Recommendation: A for now, settle in M6, and plan for C in M7.** With 5 failures the test is
underpowered; the full cohort has at least 26 assemblies over 500 contigs and will give a real
answer. Do **not** quietly keep the gate without re-testing — if the association with phenotype
survives at n = 8,170, the gate is a confounder and the result must be reported both ways.

---

**Decision 6 — do partial and disrupted gene calls count as presence?** *(raised by M3)*

4.3 % of AMR calls use methods meaning the determinant was found but is **not intact**:
`PARTIALX`, `PARTIAL_CONTIG_ENDX` (gene runs off a contig end) or `INTERNAL_STOP`. Currently
they count as presence, matching AMRFinderPlus's own reporting
(`count_partial_as_present: true`).

Five features rest **entirely** on such evidence: `catB3` (8/8 isolates, 70 % median coverage),
`blaTEM` (4/4, 59.6 %), `blaCTX-M` (1/1, 65.3 %), `blaCMY` (1/1, 60.5 %), `aph(6)-Ic` (1/1,
71.1 %). Calling a β-lactamase "present" from a 60 %-coverage fragment with an internal stop is
a claim about a gene that may not be functional.

**The target genes are unaffected.** Of 42 matrix isolates with a tetracycline-subclass call,
**0** depend solely on a partial hit, so M4's rule-based baseline gives the same answer either
way. That is why this is recorded rather than acted on now.

**Recommendation:** keep `count_partial_as_present: true` as the primary setting, and report a
sensitivity analysis in M7 for any feature the model leans on that appears in the
partial-only list. Every feature's partial-call share is already in
`data/processed/features_pilot_dictionary.csv`.
