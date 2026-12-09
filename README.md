# Cardiovascular Safety, Eosinophilic Rebound, and Co-Medication Interaction Forensics of Anti-Type 2 Biologics in COPD

Not yet passed internal AI review.

[![Verified Reproducible](https://github.com/jmbailey-bio/Anti-T2-Biologics-COPD-Cardiovascular-Pharmacovigilance/actions/workflows/verify.yml/badge.svg)](https://github.com/jmbailey-bio/Anti-T2-Biologics-COPD-Cardiovascular-Pharmacovigilance/actions/workflows/verify.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24919051.svg)](https://doi.org/10.5281/zenodo.24919051)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Jacob M. Bailey (Independent Researcher, ORCID: [0009-0000-6433-5772](https://orcid.org/0009-0000-6433-5772))  
**Preprint:** [Markdown Manuscript](Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.md) | [Typeset PDF](Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.pdf) | **Zenodo DOI:** [10.5281/zenodo.24919051](https://doi.org/10.5281/zenodo.24919051)  
**Data/Code Repository:** [https://github.com/jmbailey-bio/Anti-T2-Biologics-COPD-Cardiovascular-Pharmacovigilance](https://github.com/jmbailey-bio/Anti-T2-Biologics-COPD-Cardiovascular-Pharmacovigilance) (MIT License)

> **Academic Research Scope:** Retrospective computational meta-analysis of ClinicalTrials.gov trial registries, OpenFDA FAERS spontaneous pharmacovigilance records, and FDA US Prescribing Information (USPI) structured product labeling. Strictly for peer-reviewed scientific discourse; not clinical or prescribing advice.

---

## Study Overview & Key Quantitative Findings

Extending the three-trial adjudicated 3P-MACE meta-analysis of Mari et al. (*Int J Cardiol* 2027, PMID:43085467; BOREAS, NOTUS, MATINEE; *N* = 2,676; 45 adjudicated events; 24% of RIS), this repository integrates four live-verified primary regulatory data streams retrieved on **December 7, 2026**:

1. **Pillar 1 — Live ClinicalTrials.gov API v2 Nine-Trial Meta-Analysis, Completeness/Dose Sensitivities & Calibrated TSA (*N* = 9,105 Primary; *N* = 9,461 Completeness):**
   - Pools all nine large (*N* ≥ 200) multicenter outpatient Phase 2a/3 randomized, placebo-controlled COPD exacerbation-prevention trials of FDA-marketed anti-T2 biologics (IL-4Rα, IL-5, IL-5Rα, TSLP) with posted ClinicalTrials.gov results (**BOREAS**, **NOTUS**, **MATINEE**, **METREX**, **METREO**, **GALATHEA**, **TERRANOVA**, **COURSE**, and **RESOLUTE** [results posted **November 20, 2026**]), plus a **12-trial completeness sensitivity** (*N* = 9,461) adding smaller/acute-care posted RCTs (`NCT01227278` [mortality preserved as `NA`], `NCT01463644`, and `NCT04075331` [`COPD-HELP`]). Investigational non-marketed anti-IL-33/ST2 trials (e.g., itepekimab `NCT04751487`, astegolimab `NCT05595642`) were outside scope because neither agent has US FDA approval, USPI labeling, or real-world FAERS comparators.
   - Reconciles the 3-trial overlap (37 zero-overlap PT sums [unique-patient lower bound 14] vs 45 adjudicated 3P-MACE events; Peto OR **0.61**, 95% CI 0.32–1.16 vs published 0.66, 0.37–1.19), while showing **no overall class-wide MACE-Proxy reduction across all 9 primary trials** (unique-subject bounds 39–105/5,494 vs 25–64/3,611; Peto OR **1.08**, 95% CI 0.78–1.49, *p* = 0.639; DL OR **1.06**, 0.76–1.49; Phase 3 eight-trial OR **1.01**, 0.73–1.40; 12-trial OR **1.11**, 0.81–1.52; **55.3%** of 30%-RRR equal-allocation RIS benchmark, calibrated sequential OBF *Z* = ±2.75) and **no overall mortality reduction** (exact unique subjects: 173/5,494 vs 126/3,611; Peto OR **0.94**, 0.74–1.19, *p* = 0.603; **110.5%** of equal-allocation 30%-RRR RIS benchmark, calibrated terminal OBF *Z* = ±2.13; 11-trial mortality sensitivity *N* = 9,361: OR **0.93**, 0.73–1.17).
   - **Exploratory, Post-Hoc, Un-Adjudicated Pathway Sensitivity:** On **Narrow MI + Non-Traumatic Stroke** (unique-subject bounds 36–80 vs 24–49; zero-overlap PT sums), nominal four-pathway heterogeneity (*Q*<sub>between</sub> = 11.65, df = 3, nominal *p*<sub>int</sub> = 0.0087; Non-Hemorrhagic MI + Stroke excl. hemorrhagic PTs *p*<sub>int</sub> = 0.0068 [70 vs 46]; Explicitly Ischemic MI + Stroke further excl. unspecified CVA *p*<sub>int</sub> = 0.0300 [59 vs 41]) did **not** survive Benjamini-Hochberg multiplicity adjustment (**BH-FDR *q* = 0.104** across 12 four-pathway tests; ***q* = 0.211** across all 60 contrasts; primary Strict MACE-Proxy *p*<sub>int</sub> = 0.092). Dupilumab DL random-effects 95% CI crossed unity (OR **0.36**, 0.12–1.06, *p* = 0.065 vs Peto 0.36, 0.15–0.88), and benralizumab exhibited a **non-monotonic dose pattern**: 100 mg only across GALATHEA, TERRANOVA, and RESOLUTE (*N* = 2,908, 1:1) was neutral on Strict MACE-Proxy (29/1,445 vs 29/1,463; OR **1.02**) and attenuated on Narrow MI + Non-Traumatic Stroke (OR **1.36**) relative to 30 mg (OR **2.13**).

2. **Pillar 2 — Indication-Stratified OpenFDA FAERS Surveillance (All-Date Through September 30, 2026; `meta.last_updated` October 28, 2026):**
   - Audits 21,054,159 global / 149,557 COPD reports across 5 biologics (all-date COPD reports: dupilumab *N* = 9,720 [post-US-approval `2024-09-27`–`2026-09-30`: **8,969**]; mepolizumab *N* = 1,270 [post-approval `2025-05-22`–`2026-09-30`: **706**]; benralizumab *N* = 241; tezepelumab *N* = 98; omalizumab *N* = 516) and 4 COPD comparators.
   - Quantifies query-capture omission of `openfda.generic_name` alone (**100.0%** Breztri, **27.1%** tezepelumab, **11.7%** roflumilast, **7.3%** tiotropium) and COPD reporting growth from full-year 2023 baselines (dupilumab 209 → **4,688**; mepolizumab 34 → **450** in Jan–Sep 2026 [9 months]; matched Jan–Sep 2025 vs Jan–Sep 2026 growth **+66.6%** and **+93.1%**).
   - Applies **`serious:1`-restricted sensitivity** across background, disjoint head-to-head, and same-drug cross-indication cohorts to mitigate dupilumab's 75.02% (COPD) / 81.83% (asthma) non-serious reporting shares: unmasking asthma eosinophilia/HES (ROR **1.45**, 1.95× over unadjusted 0.74, *q* = 7.32 × 10<sup>−10</sup>), confirming serious-COPD **eosinophilia/HES** (ROR **3.19**, *q* = 0.0011) and **arthritis/arthralgia** (ROR **2.65**, *q* = 5.59 × 10<sup>−18</sup>), showing low serious-COPD MACE-Proxy shares for dupilumab (**2.59%** vs 6.08%, ROR **0.41**) and mepolizumab (1.03% vs 6.01%, ROR **0.16**), and revealing that restricting disjoint dupilumab COPD-only vs AD-only to `serious:1` (2,389 vs 22,322) preserves cardiopulmonary/fatal elevation (cardiac arrest **2.46**, heart failure **2.08**, fatal **1.93**, AFib **1.63**; inverse ocular **0.10**) while eliminating unadjusted MACE-Proxy (1.62 → **0.60**), eosinophilia/HES (2.06 → **0.90**), and arthritis/arthralgia (1.64 → **0.96**) inflation.

3. **Pillar 3 — Exact Two-Sided Fisher Co-Medication Forensics (123 All-Reports + 123 `serious:1`-Restricted Tests = 246 Total):**
   - Conditioning on `serious:1` preserves asthma corticosteroid co-reporting for eosinophilia/HES, heart failure, and adrenal insufficiency across **dupilumab, mepolizumab, and omalizumab**—and for EGPA on **dupilumab** (OR **2.94**) and **mepolizumab** (OR **4.38**), whereas omalizumab serious-asthma OCS–EGPA was non-significant (OR **1.33**, *q* = 0.193)—pointing to class-wide protopathic/severity confounding alongside OCS tapering, while mepolizumab COPD PE–antithrombotic co-reporting persists (`serious:1` OR **61.00**, lacking temporal ordering; mepolizumab COPD MACE null OR **0.61–0.93**), and all three COPD azithromycin fatal associations attenuate to non-significance (**OR 1.74–2.67, all *q* ≥ 0.17; 0 cardiac arrests across all 3 COPD arms**).

4. **Pillar 4 — Dynamically Parsed Live OpenFDA USPI Regulatory Disclosure Audit (`openFDA drug/label.json` Snapshot 2026-12-04):**
   - 100% text-parsed with zero brand-specific constants: **Dupixent** (eff. `2026-04-22`, v60) tabulates adjudicated 3P-MACE for six non-COPD indications while omitting BOREAS/NOTUS; **Nucala** (eff. `2025-08-06`, v25) lists only hypotension/hypertension mentions without any COPD cardiovascular trial summary—contrasting with **Trelegy Ellipta** (IMPACT COPD MACE **2.2 per 100 patient-years**), **Xolair** (EXCELS), and **Tezspire** (DESTINATION).

---

## Repository Structure

| File | Description |
| :--- | :--- |
| `Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.md` | Full peer-reviewed-style academic manuscript |
| `Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.pdf` | Typeset publication PDF compiled via Chrome headless |
| `openfda_client.py` | Portable OpenFDA JSON client (strict validated `NOT_FOUND` vs error handling, exact Fisher underflow −log10*p*, Haldane–Anscombe OR) |
| `ctgov_copd_biologics_sae_analysis.py` | Pillar 1 script → `ctgov_trial_metadata.csv`, `ctgov_cardiovascular_sae_events.csv`, `ctgov_meta_analysis_summary.csv`, `ctgov_tsa_trajectory.csv` |
| `faers_anti_t2_copd_analysis.py` | Pillar 2 script → `faers_cohort_counts.csv`, `faers_disproportionality_results.csv`, `faers_temporal_velocity.csv` |
| `faers_copd_ddi_forensics.py` | Pillar 3 script → `faers_copd_ddi_results.csv` |
| `fda_label_audit_anti_t2.py` | Pillar 4 script → `fda_label_audit_anti_t2.csv` |
| `make_figures.py` | Reads tracked root CSVs exclusively (zero hardcoded numbers) → generates 4 300-DPI PNGs in `figures/` |
| `build_pdf.py` / `preprint_pdf_css.py` | Typeset PDF build pipeline and academic print stylesheet |

---

## Reproducing All Results & Figures

```bash
# 1. Re-run live primary API analyses (caches locally to .cache/)
python3 ctgov_copd_biologics_sae_analysis.py
python3 faers_anti_t2_copd_analysis.py
python3 faers_copd_ddi_forensics.py
python3 fda_label_audit_anti_t2.py

# 2. Regenerate all four 300-DPI figures directly from tracked CSVs (offline-capable)
python3 make_figures.py

# 3. Rebuild the typeset PDF
python3 build_pdf.py
```

Requires Python ≥ 3.10 with `scipy`, `numpy`, `pandas`, `matplotlib`, `markdown`, and Google Chrome or Chromium for PDF rendering.
