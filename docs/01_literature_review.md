# AMR-TRACE — Targeted Literature Review

**Date:** 2026-12-09
**Purpose:** establish what is already known, so AMR-TRACE's contribution can be stated
precisely and defensibly.

**Verification note.** Every entry below was retrieved from Europe PMC during this review
(title, authors, year, journal and DOI taken from the API response, not from memory).
Abstract-level claims are marked as such. Where only a preprint exists, it is labelled
**[preprint]** and should be treated as provisional. No citation in this file was
reconstructed or inferred — if a claim is not in the retrieved abstract, it is not asserted.

---

## 1. Comparison table

### 1.1 Genomic AMR prediction in *E. coli* — the established baseline

| Paper | Organism / antibiotic | Dataset | Features | Validation | Uncertainty | Limitations | Relevance to AMR-TRACE |
|---|---|---|---|---|---|---|---|
| Moradigaravand et al. 2018, *PLoS Comput Biol*, [10.1371/journal.pcbi.1006258](https://doi.org/10.1371/journal.pcbi.1006258) | *E. coli*, 11 compounds / 4 classes | 1,936 genomes | Pan-genome gene content, SNPs, population structure, isolation year | Held-out data | None | Accuracy only; population structure used as a *predictor*, not controlled for | Benchmark to beat: mean accuracy 0.91 (0.81–0.97). Notably, **0.79 from population structure alone** — direct evidence that lineage leaks label information |
| Tyson et al. 2015, *J Antimicrob Chemother*, [10.1093/jac/dkv186](https://doi.org/10.1093/jac/dkv186) | *E. coli*, 15 antimicrobials | 76 cattle isolates | Known genes/mutations via BLAST | Genotype–phenotype correlation | None | Small, single-source | **Reports "perfect genotype-phenotype correlation" for tetracyclines** (overall 99.6 % sens / 97.8 % spec). Primary evidence that the tetracycline task is near-saturated |
| Ren et al. 2022, *Bioinformatics*, [10.1093/bioinformatics/btab681](https://doi.org/10.1093/bioinformatics/btab681) | *E. coli*; CIP, CTX, CAZ, GEN | Large AMR dataset + independent public set | Label / one-hot / FCGR encodings of WGS | **Trained on one set, evaluated on an independent public dataset** | None | No calibration; tetracycline not covered | Good model of external validation practice; shows RF/CNN reach AUC ≈ 0.96 |
| Wan et al. 2026, *Front Microbiol*, [10.3389/fmicb.2026.1842717](https://doi.org/10.3389/fmicb.2026.1842717) | *E. coli*, 10 antibiotics | 1,952 isolates | Genes, SNPs, k-mers, integrated | Standard CV | None | No lineage-aware split; no calibration | Recent SOTA comparator. Gene-based features best (AUC 0.894–0.979); identifies `tetR(A)`/`tet(A)` for tetracyclines |
| Nsubuga et al. 2024, *BMC Genomics*, [10.1186/s12864-024-10214-4](https://doi.org/10.1186/s12864-024-10214-4) | *E. coli*; CIP, AMP, CTX | England (train) → Uganda, Nigeria, Tanzania (test) | WGS-derived | **Cross-country external validation** | None | Severe performance drop unexplained; no calibration | Demonstrates the generalisation failure AMR-TRACE hypothesises: CIP accuracy 87 % → 50 %, CTX 92 % → 45 % |
| Arora & Natarajan 2026 **[preprint]**, *bioRxiv*, [10.64898/2026.11.16.767019](https://doi.org/10.64898/2026.11.16.767019) | *E. coli*, 9 antibiotics | 446 genomes, 252 binary features | Resistance-associated genomic features | Held-out + **removal of isolates with identical feature profiles** | None | Small; preprint | Closest methodological relative. AUROC fell 0.912 → 0.848 once isolates sharing training feature profiles were excluded — quantifies the leak AMR-TRACE targets |

### 1.2 Rule-based prediction and the tools that define the baseline

| Paper | Contribution | Relevance |
|---|---|---|
| Feldgarden et al. 2019, *Antimicrob Agents Chemother*, [10.1128/aac.00483-19](https://doi.org/10.1128/aac.00483-19) (erratum [10.1128/aac.00361-20](https://doi.org/10.1128/aac.00361-20)) | AMRFinder validation: 6,242 NARMS isolates, 87,679 susceptibility tests, **98.4 % consistent** with predictions | The rule-based bar. A model not compared against this is not evaluated |
| Feldgarden et al. 2021, *Sci Rep*, [10.1038/s41598-021-91456-0](https://doi.org/10.1038/s41598-021-91456-0) | AMRFinderPlus + Reference Gene Catalog | The tool AMR-TRACE will run (M3). Cite for the feature-extraction method |
| Davis et al. 2016, *Sci Rep*, [10.1038/srep27930](https://doi.org/10.1038/srep27930) | AMR prediction in PATRIC/RAST; AdaBoost classifiers, 88–99 % | Historical anchor; PATRIC is one of the cohort's label sources |
| Aytan-Aktug et al. 2020, *mSystems*, [10.1128/msystems.00774-19](https://doi.org/10.1128/msystems.00774-19) | Neural networks on ResFinder/PointFinder features; species-independent models | Precedent for separating acquired genes from point mutations as feature blocks (cf. assessment §3.5) |
| Chopra & Roberts 2001, *Microbiol Mol Biol Rev*, [10.1128/mmbr.65.2.232-260.2001](https://doi.org/10.1128/mmbr.65.2.232-260.2001) | Tetracycline mode of action, resistance mechanisms, epidemiology | Mechanistic grounding: efflux, ribosomal protection, enzymatic inactivation |
| Nguyen et al. 2014, *Biol Chem*, [10.1515/hsz-2013-0292](https://doi.org/10.1515/hsz-2013-0292) | Tetracycline resistance mechanisms review | Supports the argument that acquired genes are not the whole story |

### 1.3 Lineage-aware validation and population structure — **the project's core claim is NOT novel here**

| Paper | Contribution | Relevance to AMR-TRACE |
|---|---|---|
| **Yu, Wheeler & Barquist 2025**, *PLoS Biol*, [10.1371/journal.pbio.3003539](https://doi.org/10.1371/journal.pbio.3003539) | 24,000+ genomes, 5 pathogens, 6,740 models. Shows population-structure-driven **biased sampling confounds ML AMR prediction**; increasing training size **fails to rescue** performance; calls for "population structure-aware methods" | **The single most important paper for this project.** It largely establishes the premise AMR-TRACE proposes to test. Must be cited as prior work, not as a gap |
| **Lüftinger et al. 2021**, *Front Cell Infect Microbiol*, [10.3389/fcimb.2021.610348](https://doi.org/10.3389/fcimb.2021.610348) | 8,704 assemblies, 5 pathogens, 77 species-compound combinations. Demonstrates **random k-fold CV is ill-suited to small bacterial datasets**; introduces **genomic-distance-aware CV**; stacked generalisation improves sensitivity 1.77 %, specificity 3.20 % | Prior art for lineage-aware splitting *by name*. AMR-TRACE's split methodology should follow this, citing it |
| **Hu et al. 2024**, *Brief Bioinform*, [10.1093/bib/bbae206](https://doi.org/10.1093/bib/bbae206) | Benchmarks Kover, PhenotypeSeeker, Seq2Geno2Pheno, Aytan-Aktug + ResFinder across **78 species-antibiotic datasets × 3 evaluation approaches × 3 splitting methods**. ML excels for closely related strains; **rule-based ResFinder excels for divergent genomes**; tetracyclines show "more variable performance" | Direct precedent for the random-vs-lineage comparison, *and* the key insight: under lineage shift the rule-based method wins. AMR-TRACE's baseline comparison is therefore essential, not optional |
| Hicks et al. 2019, *PLoS Comput Biol*, [10.1371/journal.pcbi.1007349](https://doi.org/10.1371/journal.pcbi.1007349) | Meta-analysis across 7 *N. gonorrhoeae* + *K. pneumoniae* + *A. baumannii* datasets; performance varies by drug, dataset, metric, species | Establishes that reliability is drug- and dataset-specific; supports restricting scope to one organism/drug |
| **Aselstyne et al. 2026 [preprint]**, *bioRxiv*, [10.64898/2026.06.28.734076](https://doi.org/10.64898/2026.06.28.734076) | 9 species-antibiotic combinations from NCBI AST. Finds **random CV splits were a *closer* proxy for downstream clinical performance than phylogeny-aware splits in all cases**; also relabels isolates by current CLSI MIC breakpoints (up to 19 % label swap, 56 % data enlargement) | **Contradicts the project's hypothesis.** Makes the experiment genuinely open rather than confirmatory — this is good for the science and must be addressed head-on. Also validates the breakpoint-relabelling option in assessment §7 |
| Elseifi et al. 2026, *mSphere*, [10.1128/msphere.00647-26](https://doi.org/10.1128/msphere.00647-26) | Review: generalisability vs reproducibility in ML-based AMR prediction; dataset, phenotype-definition, preprocessing and validation differences obscure whether models transfer | Framing reference for the project's motivation section |
| Earle et al. 2016, *Nat Microbiol*, [10.1038/nmicrobiol.2016.41](https://doi.org/10.1038/nmicrobiol.2016.41) | Lineage effects vs locus effects when controlling for population structure in bacterial GWAS | Methodological grounding for why lineage must be handled explicitly |
| Lees et al. 2019, *Genome Res*, [10.1101/gr.241455.118](https://doi.org/10.1101/gr.241455.118) | **PopPUNK** — bacterial population clustering | The planned lineage-assignment tool (M5) |
| Ondov et al. 2016, *Genome Biol*, [10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x) | **Mash** — MinHash genome distances | The planned distance method (M5) |
| Beghain et al. 2018, *Microb Genom*, [10.1099/mgen.0.000192](https://doi.org/10.1099/mgen.0.000192) | **ClermonTyping** — *E. coli* phylogroup assignment | Biological cross-check on clusters (M5) |

### 1.4 Calibration, uncertainty and abstention — **also not novel, and already applied to E. coli**

| Paper | Contribution | Relevance to AMR-TRACE |
|---|---|---|
| **Neupane et al. 2026 [preprint]**, *Access Microbiology*, [10.1099/acmi.0.001345.v1](https://doi.org/10.1099/acmi.0.001345.v1) | 7,274 QC'd *E. coli* genomes, **ciprofloxacin**. Elastic-net model trained on UK (n=2,574), applied without refitting to Norway (n=3,153) and pooled South Asia (n=238). **Discrimination preserved (AUROC 0.992 → 0.968 / 0.970) while calibration broke (Norwegian slope 0.726)**. Calibration error concentrated among resistant genomes lacking the dominant feature (chromosomal *parC*). Tests local recalibration vs target sample size | **The nearest neighbour to AMR-TRACE's entire research question.** Same organism, same discrimination-vs-calibration framing, same post-hoc recalibration. Differs in: shift axis (geography vs lineage), drug (CIP vs TET), and no abstention analysis. Read in full before finalising the design — the gap statement must be written *around* this paper |
| **Inda-Díaz et al. 2026**, *mBio*, [10.1128/mbio.03431-25](https://doi.org/10.1128/mbio.03431-25) | Deep learning on 3M AST results, 30 countries; 93 % mean accuracy; **combined with conformal prediction for patient-level predictive uncertainty** | Current standard for uncertainty in AMR. Phenotype-based rather than genomic — a real distinction AMR-TRACE can claim |
| **Hessel et al. 2026 [preprint]**, *medRxiv*, [10.64898/2026.08.27.26361401](https://doi.org/10.64898/2026.08.27.26361401) | Prospective clinical evaluation, 99 *E. coli* urine isolates. **Conformal prediction with abstention: 9.6 % / 14 % / 22 % abstention at 90 % / 95 % / 97.5 % confidence**; errors associated with specific phenotypic and genotypic patterns | Direct precedent for coverage–risk/abstention analysis in *E. coli*. Gives realistic abstention rates to compare against |
| Corvelo Benz et al. 2026, *J Comput Biol*, [10.1177/15578666251396558](https://doi.org/10.1177/15578666251396558) | Knowledge-graph-enhanced conformal prediction on MALDI-TOF (DRIAMS), *E. coli* + *K. pneumoniae*; achieves expected coverage, reduces false discovery vs standard conformal | Shows conformal prediction with guarantees is the current bar for "uncertainty-aware AMR". A probability-calibration-only approach will look dated — consider conformal for V1.0 |
| **Gulyás-Oldal et al. 2026**, *Microorganisms*, [10.3390/microorganisms14102148](https://doi.org/10.3390/microorganisms14102148) | Appraisal of 80 AI-vs-AMR studies against PROBAST+AI / TRIPOD+AI: **45 % externally validated, 23 % assessed calibration, none of 18 deep-learning studies reported calibration, 8.8 % called a random split external validation**. Concludes "validation, calibration and transparency limit this field more than accuracy does" | **The strongest justification for AMR-TRACE's existence.** Quantifies the reporting gap the project fills, and supplies the exact sentence the proposal needs |
| Van Calster et al. 2019, *BMC Med*, [10.1186/s12916-019-1466-7](https://doi.org/10.1186/s12916-019-1466-7) | "Calibration: the Achilles heel of predictive analytics" — calibration hierarchy, slope/intercept, why discrimination alone misleads | Methodological authority for reporting calibration slope and intercept rather than ECE alone |
| Papangelou et al. 2025, *Front Bioinform*, [10.3389/fbinf.2025.1507448](https://doi.org/10.3389/fbinf.2025.1507448) | Conformal prediction for reliable ML in genomic medicine | General methods reference if conformal prediction is adopted |

### 1.5 Data resources, discordance and clinical context

| Paper | Contribution | Relevance |
|---|---|---|
| **Dickens et al. 2026**, *Nucleic Acids Res*, [10.1093/nar/gkag780](https://doi.org/10.1093/nar/gkag780) (preprint [10.1101/2025.11.12.688105](https://doi.org/10.1101/2025.11.12.688105)) | **CABBAGE**: 170,000+ isolates, ~1.7M genome-phenotype pairs, WHO priority pathogens, sourced from PATRIC, NCBI antibiograms, NARMS, NDARO, CDC, COMPARE, PathogenWatch, Microreact, PubMLST + literature; SIR inferences via CLSI/EUCAST breakpoints with the AMR R package v3.0.0 | **The dataset AMR-TRACE actually uses** (the EMBL-EBI AMR Portal is its interface). Must be the primary data citation. Also documents the pooled-source heterogeneity measured in assessment §3.4 |
| Hunt et al. 2024 **[preprint]**, *bioRxiv*, [10.1101/2024.03.08.584059](https://doi.org/10.1101/2024.03.08.584059) | **AllTheBacteria** — uniformly assembled public bacterial genomes | Provenance of the assemblies (Shovill). Cite when discussing assembly quality limits |
| Doyle et al. 2020, *Microb Genom*, [10.1099/mgen.0.000335](https://doi.org/10.1099/mgen.0.000335) | Inter-laboratory study: **discordant bioinformatic AMR predictions from the same WGS data** | Evidence that genotypic prediction is not deterministic even given identical input — supports uncertainty reporting |
| Ellington et al. 2017, *Clin Microbiol Infect*, [10.1016/j.cmi.2016.11.012](https://doi.org/10.1016/j.cmi.2016.11.012) | **EUCAST subcommittee report** on WGS in antimicrobial susceptibility testing | The authority for why this is a research prototype, not a diagnostic. Cite in every "not clinically validated" statement |
| Kim et al. 2022, *Clin Microbiol Rev*, [10.1128/cmr.00179-21](https://doi.org/10.1128/cmr.00179-21) | Review: ML for AMR prediction — current practice, limitations, clinical perspective | Standard review citation for the introduction |
| Holt et al. 2026 **[preprint]**, *bioRxiv*, [10.64898/2026.05.01.722195](https://doi.org/10.64898/2026.05.01.722195) | **AMRgen** R package for genotype-phenotype analysis; harmonises genotype tool output with AST data; UpSet plots of marker combinations vs phenotype distributions | Useful comparator tool and a source of visualisation ideas for the V1.0 dashboard |

---

## 2. What AMR-TRACE must NOT claim

Based on the above, the following claims are **not defensible** and should be removed from
any proposal, slide deck or video narration:

1. ❌ "Lineage-aware validation of genomic AMR models is novel." → Lüftinger 2021,
   Hu 2024, Yu 2025 established it.
2. ❌ "Uncertainty estimation for AMR prediction is novel." → Inda-Díaz 2026,
   Corvelo Benz 2026, Hessel 2026.
3. ❌ "Calibration + lineage shift in *E. coli* is unexplored." → Neupane et al. 2026 did
   essentially this for ciprofloxacin across geography.
4. ❌ "We will build an accurate tetracycline resistance predictor." → Tyson 2015 reports
   near-perfect genotype-phenotype correlation for tetracyclines; this project's own audit
   measures 0.980 balanced accuracy from a one-line rule.
5. ❌ "Models will definitely degrade under lineage-aware splits." → Aselstyne et al. 2026
   found the opposite in all nine combinations tested. State it as a hypothesis under test.
6. ❌ Any clinical, diagnostic or deployment claim. → Ellington 2017; Gulyás-Oldal 2026.

## 3. What AMR-TRACE CAN defensibly claim

1. ✅ A **reliability audit** of a near-saturated genomic AMR task (*E. coli* / tetracycline),
   reporting discrimination and calibration **separately** under random and lineage-aware
   evaluation — the axis Neupane et al. did not cover.
2. ✅ **Explicit comparison against a rule-based baseline in every result table**, which
   Gulyás-Oldal 2026 shows the field routinely omits and Hu 2024 shows matters most under
   lineage shift.
3. ✅ A **pre-specified target population for abstention**: the ~1.9 % of isolates where
   genotype and phenotype disagree. Testing whether uncertainty concentrates there is a
   sharp, falsifiable question with a publishable negative answer.
4. ✅ **Quantification of selection bias in a public AMR resource** — that building a cohort
   from the merged genotype-phenotype table retains 97.1 % of resistant but only 14.3 % of
   susceptible isolates (assessment §3.2). This is an original, verifiable, immediately
   useful finding about a widely used dataset, and arguably the project's most novel result
   so far.
5. ✅ A fully reproducible, version-pinned pipeline with an auditable exclusion ledger —
   responding directly to the reproducibility critique in Elseifi et al. 2026.

---

## 4. Reading priority for the team

1. **Neupane et al. 2026** — nearest prior work; read before finalising the design.
2. **Yu, Wheeler & Barquist 2025** (*PLoS Biol*) — establishes the premise.
3. **Hu et al. 2024** (*Brief Bioinform*) — the benchmarking design to follow.
4. **Gulyás-Oldal et al. 2026** — the justification narrative.
5. **Lüftinger et al. 2021** — the splitting methodology to adopt and cite.
6. **Aselstyne et al. 2026** — the counter-evidence to confront.
7. **Dickens et al. 2026** (CABBAGE) — the dataset being used.
