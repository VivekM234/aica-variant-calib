# Execution Plan: AICA-Net for ACM-BCB 2027 (full paper due Mar 26, 2027)

## Context
The uploaded spec describes a paper on ancestry bias in variant pathogenicity classifiers: AICA-Net (GroupDRO + class-conditional CORAL + MMCE + conformal), built on ClinVar plus gnomAD v4.1. The aim is an ACM-BCB 2027 full paper that is both novel and doable in about 15 weeks (starting Dec 14, 2026). Every number must come from real pipeline runs.

A close read of the spec found **four design flaws that could sink the paper at review**. It also found **four cheap additions that make the paper much more novel**. The plan keeps the spec's original design as a pre-registered arm and adds the fixes as a second, pre-registered arm. Nothing is changed after results are seen.

---

## 1. Spec flaws to fix before writing code

| # | Problem in spec | Why it matters | Fix (pre-registered before any test-set look) |
|---|---|---|---|
| F1 | **Environments are confounded with the label.** "Dominant ancestry of a variant" puts almost all pathogenic variants in ULTRA_RARE and almost all common benign variants in AFR/EAS/etc. | GroupDRO then mostly reweights classes. CC-CORAL cells (env × class) are empty or tiny. "Worst-ancestry AUPRC" is undefined where a group has about 0 positives. | Add **reference-panel environments** (Section 2, N1). Every variant appears in every environment, so all cells are filled. Keep the spec's environments as arm "AICA-Net-V" and add the new arm "AICA-Net-P". |
| F2 | **AF circularity.** Many ClinVar benign calls were *made using* BA1/BS1 on grpmax AF. A pooled model that sees `grpmax` may already score near 0 FPR on Cohort A, so H1 cannot be tested. | Reviewers will flag circularity (Grimm et al. 2015). The effect may also be absent. | (a) Stratify every result by AF regime: BA1-trivial (FAF>0.05), BS1 band (1e-4 to 0.05), rare (<1e-4). (b) Run a validation-only pilot (Phase 3b) to check that the failure mode exists. (c) N1 creates the realistic setting where the failure *does* occur. |
| F3 | **Too little data in the test cohort.** With 2★+ labels and a 15% gene test split, Cohort A may hold fewer than about 100 benign variants. Seed-level Wilcoxon on n=10 measures only seed noise, not data uncertainty. | Not enough statistical power, and reviewers will critique the statistics. | A count-only power gate (Phase 2). If Cohort A has fewer than 150 benign or fewer than 150 pathogenic variants, switch to a **5-fold gene-grouped outer cross-fit**, so every gene is tested once. This fallback is decided from counts only, before any model runs. Report the gene-cluster bootstrap CI of the *paired difference* alongside the spec's Wilcoxon test. |
| F4 | Smaller gaps in the spec | Each one risks leakage or makes the pipeline unrunnable | • Multi-gene ClinVar symbols (`A;B`): merge overlapping genes with union-find into one gene group before splitting. • Gate 1 must also check the **calibration** split. • Gate 3: require the mean AUROC across the 10 seeds to fall in [0.47, 0.53], and each seed inside the analytic 99% Mann-Whitney null band. A fixed band fails by chance on small test sets. • FPR@95: set the threshold on the **calibration split**, never on test. • SpliceAI precomputed scores need an Illumina login, which breaks the "no credentials" rule. Compute SpliceAI locally on splice-region variants and indels instead. • MyVariant.info does not serve gnomAD v4.1 joint AF. Pull AF from the gnomAD v4.1 joint VCFs by remote region queries. Use MyVariant only for dbNSFP scores. |

---

## 2. Novelty upgrades (all cheap and run on CPU)

**N1. Reference-panel shift: the main new contribution.** gnomAD v4.1 gives AC, AN and nhomalt for each ancestry. That lets us recompute every AF feature *as if a population were missing from, or under-sampled in, the reference database*. This is exactly the clinical failure mode: a patient whose ancestry is under-represented sees their population's common benign variants look "rare", so they get called pathogenic (cf. Manrai et al. 2016, NEJM, HCM misdiagnoses in African Americans).
- **Panel views** P ⊆ {afr, amr, asj, eas, fin, mid, nfe, sas}:
  - AF_P = ΣAC/ΣAN.
  - grpmax_P is taken over the non-bottlenecked groups in P.
  - FAF95_P uses the gnomAD/Whiffin 2017 Poisson method.
  - nhomalt_P = Σ nhomalt.
  - Dropped groups get AN=0, so log10(AN+1)=0 encodes absence. The feature count stays at 42.
- **Training environments (AICA-Net-P):** full panel, and the panel minus each of AFR, AMR, EAS, SAS and MID (6 environments). Each minibatch featurizes each variant under a randomly chosen view.
  - GroupDRO runs over views.
  - CC-CORAL aligns representations of the same class across views. Every cell is filled.
- **Stress test = Cohort D:**
  - Leave-one-ancestry-out panels.
  - A **dose-response curve**: FPR@95 on Cohort A as AFR (then EAS, SAS) samples are binomially thinned to fractions f ∈ {1, 0.3, 0.1, 0.03, 0}. AC is thinned with a hypergeometric draw and AN scaled.
- Validation gate: the recomputed full-panel FAF95 and grpmax must reproduce the released gnomAD values with Spearman ≥ 0.99.

**N2. Clinical evidence translation.** Map calibrated posteriors to ClinGen/ACMG evidence strength.
- Adjust posteriors to prior 0.0441 (Pejaver 2022).
- Compute OddsPath and use the Tavtigian 2018 thresholds: Supporting 2.08, Moderate 4.33, Strong 18.7.
- Report an **Evidence Misassignment Rate (EMR)** for each ancestry: benign variants receiving ≥ Moderate pathogenic evidence. This turns "ECE" into something clinicians understand.

**N3. Mondrian (group-conditional) conformal.** Run split conformal per ancestry environment, alongside the spec's marginal conformal. Report per-ancestry coverage and abstention ("VUS triage"). The fairness claim is coverage that holds within each ancestry group.

**N4. Retrospective reclassification cohort (part of Cohort C).**
- Download archived ClinVar releases (Dec 2023 and latest).
- Take test-gene variants that were **P/LP in 2023 and B/LB now**.
- Ask whether each model would have flagged them, and how this differs by ancestry.
- This directly replicates the Manrai 2016 failure mode at scale.

**Framing for robustness of acceptance.** The paper has 3 contributions:
1. The panel-shift benchmark and dose-response stress test.
2. AICA-Net.
3. Clinical evidence and conformal analysis.

Contributions 1 and 3 stand even if H1 fails, which is the spec's honest-failure rule. In that case the paper becomes a rigorous benchmark with a negative method result.

---

## 3. Phase-by-phase execution (repo `aica-variant-calib/`, layout as in spec §6)

### Phase 0: Setup and verification (Dec 14–20)
- Check the ACM-BCB 2027 CFP: dates, page limit, **whether review is double-blind**. If double-blind, use anonymous.4open.science for the code link.
- Confirm network access to these hosts: ftp.ncbi.nlm.nih.gov, storage.googleapis.com (gnomAD), myvariant.info.
- Create the GitHub repo, which needs a remote from the user. Pin `requirements.txt`, adding bcftools/pysam, spliceai and tensorflow-cpu.
- Literature novelty check with the `citation-management` and `literature-review` skills. Queries:
  - "ancestry bias variant pathogenicity predictor"
  - "population allele frequency reference panel underrepresentation classifier"
  - "GroupDRO genomics"
  - "conformal variant classification"

  Write `paper/novelty_audit.md`. Only verified citations go into `references.bib`. Seed list: Richards 2015, Karczewski 2020, Pejaver 2022, Tavtigian 2018, Whiffin 2017, Gudmundsson 2022, Manrai 2016, Popejoy & Fullerton 2016, Grimm 2015, Sagawa 2020, Sun & Saenko 2016, Kumar 2018, Angelopoulos & Bates 2021. Kore et al. 2025 must be verified before it is used.

### Phase 1: Data collection, `src/01_fetch_clinvar_gnomad.py` (Dec 21 – Jan 3)
1. **ClinVar:**
   - Sources: current `variant_summary.txt.gz`, the current `clinvar.vcf.gz` (for the molecular-consequence `MC` field and VCF-normalized alleles), and the archived Dec-2023 `variant_summary`.
   - Filters: Assembly=GRCh38, OriginSimple=germline, chr1–22 and X, ReviewStatus ∈ {multiple submitters no conflicts, expert panel, practice guideline}.
   - Labels: P, LP, P/LP → 1; B, LB, B/LB → 0. Drop everything else.
   - Deduplicate on (Chr, PositionVCF, RefVCF, AltVCF).
2. **gnomAD v4.1 joint:**
   - Write a BED file of ClinVar positions.
   - Run `bcftools view -R` against the remote per-chromosome joint VCFs over HTTPS, so the full VCFs never hit disk.
   - Extract AF, AN, nhomalt, faf95, grpmax, plus AC/AN/nhomalt for each ancestry.
   - Normalize with `bcftools norm` and match on the 4-tuple key.
   - ClinVar variants missing from gnomAD get `is_absent_gnomad=1`.
3. **dbNSFP scores** via a MyVariant.info batch POST (hg38, 1,000 per batch, with retry and backoff): CADD_phred, REVEL, AlphaMissense, PhyloP100way, PhastCons100way, GERP_RS.
4. **SpliceAI** run locally (max delta score, distance 50) only on variants within 50 bp of an exon boundary and on indels. All others get 0 plus a missingness flag.
5. **Constraint TSV:** keep the MANE Select row per gene.
6. Save to `data/processed/annotated_variants.parquet`. Log and SHA-256 every raw file in `data/raw/MANIFEST.json`.

### Phase 2: Features, splits and cohorts, `src/02_build_splits.py` + new `src/panel_views.py` (Jan 4–10)
- **42 features exactly as in spec §3.2.** `panel_views.featurize(df, view)` must give the released values when `view=FULL`; this is the Spearman ≥ 0.99 gate from N1.
- **Gene groups:** union-find on multi-gene symbols.
  - `StratifiedGroupKFold(n_splits=20)` stratified on (pathogenic-ratio bin × chromosome) gives 12/3/2/3 folds, which is 60/15/10/15 train/val/cal/test.
  - Run SHA-256 disjointness assertions across all 4 splits.
- **Cohorts:**
  - A, B, C as in the spec, with C adding the N4 reclassified set.
  - D = panel-shift views (N1).
  - Tag every row with its AF regime (F2).
- **Print and save:** counts per split, cohort and ancestry; class balance; the power gate (F3).
- **Pre-registration lock (Jan 10):**
  - Post to OSF: hypotheses, primary endpoints (Section 4), arms, power-gate outcome, seeds, grids.
  - Git-tag `prereg-v1`.
  - Test labels stay sealed behind a `--unblind` flag that `04` refuses to use until configs are frozen.

### Phase 3: Models, `src/03_models.py` (Jan 11–24)
- **ResNet-Tabular** exactly per spec §4.1.
- **GroupDRO:** per-group class-balanced BCE; update q_e ← q_e·exp(0.01·L_e), then normalize.
- **CC-CORAL:** for each class y and each pair of environments, ‖μ_{e,y} − μ_{e',y}‖² + ‖C_{e,y} − C_{e',y}‖²_F/(4d²). Skip any cell with fewer than 8 samples in the batch and log how often that happens.
- **MMCE:** Laplacian kernel with bandwidth 0.4, weighted.
- **Temperature scaling** (LBFGS on cal NLL), **split conformal** and **Mondrian conformal** (α = 0.05).
- **Tent-TTA** per spec.
- Unit tests in `tests/`:
  - a CORAL loss of 0 on identical distributions;
  - an MMCE of about 0 on perfectly calibrated synthetic probabilities;
  - temperature recovers a known T;
  - conformal coverage ≥ 0.95 on exchangeable synthetic data.

  These synthetic data are for code tests only and never reach results.

### Phase 3b: Validation-only pilot (by Jan 24)
- Train Pooled-LGBM and Pooled-ResMLP, then measure FPR@95 on a **validation-gene Cohort-A analog** under the full panel and under the −AFR panel.
- This tells us whether the failure mode exists (F2) without touching test data. The finding goes in the paper either way.

### Phase 4: Tuning and freeze (Jan 25 – Feb 7)
- **Compute-matched tuning:** every neural method gets the same 9-config budget on validation.
  - AICA: λ_coral × λ_cal grid.
  - Pooled and GroupDRO ResMLP: lr × dropout grid of the same size.
  - LGBM: 9-config random search.
- **Selection:** best validation worst-environment AUPRC.
- **Arms:** both AICA-Net-V (spec environments) and AICA-Net-P (panel environments).
- **Extra ablations:**
  - ABL-06 Panel-Aug ERM: view augmentation without DRO or CORAL, which separates the effect of augmentation from the losses.
  - ABL-07 No in-silico scores: AF and constraint only, which isolates the AF effect.
  - Off-the-shelf REVEL, AlphaMissense and CADD baselines, thresholded on the cal split.
- Freeze configs in `configs/frozen.yaml` and tag `frozen-v1`.

### Phase 5: Single unblinded run, `src/04_train_eval.py` (Feb 8–14)
- All methods, ablations and arms × 10 seeds × cohorts A–D, run once.
- All 3 gates (as amended in F4) abort the pipeline on failure.
- Save per-variant predictions to parquet, so all statistics can be recomputed without retraining.
- **CPU budget:** about 200 runs at roughly 5–10 min each, run in parallel; a GPU is optional.

### Phase 6: Statistics and figures, `src/05_stats_and_figures.py` (Feb 15–21)
- **Primary endpoints (4 tests, Holm-corrected):**
  - (FPR@95 on Cohort A, ECE on Cohort A∪C), each
  - for AICA-Net-P vs. Pooled-ResMLP and vs. Pooled-LGBM.
- **Inference:** the spec's paired Wilcoxon across seeds plus Cliff's δ, **and** a 2,000-resample gene-cluster bootstrap CI of the paired difference on seed-ensembled predictions. Claim a win only if both agree.
- **Secondary endpoints**, marked exploratory: everything else, including AICA-Net-V, EMR (N2), Mondrian coverage (N3), reclassification recall (N4) and the dose-response curves.
- **Figures** (≤ 5 total to fit 10 pages):
  - Fig 1: FPR@95 and worst-environment AUPRC with CIs.
  - Fig 2: reliability diagrams.
  - Fig 3: per-ancestry heatmap with an EMR column.
  - Fig 4: ablations plus conformal coverage vs. abstention.
  - **Fig 5: panel-thinning dose-response curve** (the headline novelty figure).
- Write `results/statistical_summary.json`, `table_main.tex` and `table_ablations.tex`. Use the `dataviz` skill for figure style.

### Phase 7: Manuscript, `src/06_build_paper.py` + `paper/main.tex` (Feb 22 – Mar 18)
- Use the ACM `acmart` sigconf template (`venue-templates` skill). Every number is a `{{PLACEHOLDER}}` filled from the JSON, and the build fails if any placeholder is left unfilled.
- Sections as in spec §7, updated for the 3 contributions above. Methods gets a "Reference-panel shift" subsection, and Results reports the pilot finding honestly.
- Review pass with the `peer-review` and `scientific-critical-thinking` skills, then `humanizer` on the prose. Fix all overfull boxes.
- Abstract due **Mar 19**; full paper due **Mar 26**. The fallback (workshop, Jun 4) reuses the same code and results.

---

## 4. Risks and fallbacks
| Risk | Fallback (pre-registered) |
|---|---|
| Cohort A too small | 5-fold gene-grouped cross-fit (F3) |
| Pooled models already near 0 FPR on the full panel | Headline becomes the panel-shift result (Cohort D), with full-panel near-zero FPR reported as a circularity finding |
| Remote gnomAD queries too slow or blocked | Download only the needed chromosomes in sequence and delete each after extraction; the session disk is limited |
| SpliceAI too slow on CPU | Use dbscSNV ada/rf from dbNSFP; document as a deviation |
| H1 not supported | Honest-failure rule: report exact p-values and effect sizes; the paper still stands on contributions 1 and 3 |

## 5. Verification (end-to-end)
1. `pytest tests/` passes: loss, temperature and conformal unit tests, plus the panel featurizer reproducing released gnomAD values.
2. Phase 1–2 printout: counts, ancestry sizes, SHA-256 disjointness for all 4 splits, power-gate result. Review this before any training.
3. `04_train_eval.py` finishes with all 3 gates passing. The permuted-label control gives mean AUROC in [0.47, 0.53].
4. Recomputing `05` from the saved predictions gives a byte-identical `statistical_summary.json`.
5. `06_build_paper.py` compiles the PDF with 0 unfilled placeholders and 0 overfull boxes, at ≤ 10 pages excluding references.
6. Spot audit: pick 5 numbers in the PDF at random and trace each back through the JSON to the prediction parquet.