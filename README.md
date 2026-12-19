# Reproducibility package

**Manuscript:** "Sequence-based lipid and bile-acid gene-family potential adds no specific predictive value over clinical variables for immune-checkpoint inhibitor response" (submitted to *Microbiology Spectrum*).

This repository contains the analysis code, frozen feature panel, result tables, figures and integrity hashes required to reproduce every claim in the manuscript. It accompanies the public datasets described below; no restricted or identifying individual-level data are included.

## Contents

- `analysis/` — analysis scripts and their result JSON/TSV outputs, grouped by stage:
  - `p0_probe/` — cohort/data acquisition checks.
  - `p1_probe/` — feature construction (taxonomy, KO, HMM), modeling, bootstrap CIs, calibration/DCA, permutation and negative controls. Key result files: `taxonomy_headtohead/tax_bootstrap_ci.json`, `gunjur_A/step4_bootstrap_ci.json`, `gunjur_B/stepB_bootstrap_ci.json`, `gunjur_KO/stepK1_results.json`, `gunjur_KO/stepK1_pathway_results.json`, `gunjur_KO/step_robustness.json`, `calibration_dca_predictions.json`.
  - `f1_probe/` — independent Zheng-cohort label checks.
- `hmm_panel/` — frozen 115-HMM lipid/bile-acid gene-family panel (v0.1), in HMMER3 format, with `manifest.txt`.
- `figures/` — the five manuscript figures (final version) and `figures_sources.json`, which records the SHA256 of the exact result JSON used to render each figure.
- `MANIFEST.sha256` — SHA256 of every file in this repository (run `sha256sum -c MANIFEST.sha256` to verify integrity).

## Data sources (public)

- **Gunjur cohort** (anti-PD-1, metastatic melanoma): trial CA209-538; shotgun metagenomes and clinical metadata as reported in the original publication.
- **Zheng cohort** (anti-PD-1, hepatocellular carcinoma): BioProject **PRJNA505228**; 49 deposited datasets / 50 public runs (see manuscript for the one-run discrepancy note).
- The frozen 115-HMM panel derives from two published community resources (Zenodo record 20795554; GitHub `Bile_acid_v2`), credited in the manuscript.

## Environment and key parameters

- Python 3.x with numpy 1.26.4, scipy 1.11.4, scikit-learn 1.4.2, openpyxl 3.1.2, pandas, matplotlib, statsmodels; DIAMOND 2.1.9, HMMER 3.4; UHGG uhgp-90 eggNOG catalogue.
- Primary cohort definition: SD excluded (n=77); sensitivity definition: SD into NR (n=106).
- Bootstrap: B = 1,000, random seed = 0, stratified by response.
- Label permutation: B = 5,000 (a 20-permutation pilot reached the p floor 1/21 = 0.048; the count was increased a posteriori to 5,000; seed 0).
- Two scoring routes: genome projection (route A) and read-level projection (route B).
- Model versions, exact parameters, random seeds and run identifiers are embedded in the scripts and result JSON.

## Reproduction

1. Verify integrity: `sha256sum -c MANIFEST.sha256`.
2. Place the public cohort tables/metagenomes as referenced by the scripts in `analysis/`.
3. Run scripts in `analysis/p1_probe/` in stage order (feature construction → modeling → bootstrap → calibration/DCA → permutation/negative controls).
4. Regenerate figures from the result JSON; compare against `figures/figures_sources.json` hashes.
5. If using the Zenodo archived copy (DOI 10.5281/zenodo.25382513) rather than this repository, note that it is deposited as 32 sequential parts (`REPO_ici_lipidHMM_upload.zip.partaa` … `REPO_ici_lipidHMM_upload.zip.partbf`). Rebuild the single ZIP with `cat REPO_ici_lipidHMM_upload.zip.part* > REPO_ici_lipidHMM_upload.zip` before carrying out steps 1–4.

## Citation and license

Please cite the accompanying manuscript. Analysis code is released under the MIT license (see `LICENSE`); the HMM panel is released under CC BY 4.0. Secondary analysis of public, de-identified data; no additional ethics approval was required.
