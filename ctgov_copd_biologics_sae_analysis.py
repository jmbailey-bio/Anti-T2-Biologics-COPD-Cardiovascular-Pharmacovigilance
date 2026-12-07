#!/usr/bin/env python3
"""Pillar 1: Live ClinicalTrials.gov API v2 COPD Anti-T2 Biologic SAE Meta-Analysis & TSA.

Primary Cohort (9 Trials, N = 9,105):
  All nine multicenter Phase 2a/3 randomized, placebo-controlled COPD exacerbation-prevention
  development trials with posted ClinicalTrials.gov results:
  BOREAS, NOTUS, MATINEE, METREX, METREO, GALATHEA, TERRANOVA, RESOLUTE, and COURSE.

12-Trial Completeness Sensitivity (+356 safety participants; total N = 9,461):
  Adds three smaller/older/acute-hospitalization posted COPD anti-T2 biologic RCTs:
  NCT01227278 (benralizumab Phase 2a, N=101; arm-level mortality not posted -> NA),
  NCT01463644 (mepolizumab IV small Phase 3, N=18), and
  NCT04075331 (COPD-HELP mepolizumab acute COPD hospitalization pragmatic Phase 2/3, N=237).

Statistical Methods:
  - Fixed-effect Yusuf-Peto, Mantel-Haenszel (no continuity correction; RBG SE), and
    DerSimonian-Laird random-effects (95% CI and p-value) meta-analyses
  - Zero-overlap PT-row sum upper bounds AND exact per-event-group maximum-overlap lower bounds
  - Dose-specific sensitivity cohorts (Benralizumab 100 mg only, Benralizumab 30 mg only,
    Mepolizumab 100 mg only) and pure Ischemic/Non-Hemorrhagic MI + Stroke sensitivity
  - Molecular target pathway subgroup interaction tests with BH-FDR multiplicity disclosure
    across the 12 four-pathway tests and all 60 prespecified interaction contrasts
  - Exact canonical two-sided Lan-DeMets O'Brien-Fleming sequential monitoring boundaries
    computed via recursive Gauss-Legendre numerical integration, sorted strictly by
    ClinicalTrials.gov resultsFirstPostDateStruct (COURSE 2025-02-18 before NOTUS 2025-03-17),
    with RIS explicitly labeled as an equal-allocation benchmark

Outputs (root directory):
  - ctgov_trial_metadata.csv
  - ctgov_cardiovascular_sae_events.csv
  - ctgov_meta_analysis_summary.csv
  - ctgov_tsa_trajectory.csv
"""

from __future__ import annotations

import csv
import json
import math
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
from scipy import optimize, stats

USER_AGENT = "jmbailey-bio-open-science/1.0"
ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "ctgov"

# Exact trial specification: active and placebo ClinicalTrials.gov eventGroup IDs
TRIAL_SPECS: list[dict[str, Any]] = [
    {
        "trial": "METREX",
        "nct": "NCT02105948",
        "drug": "Mepolizumab",
        "pathway": "IL-5",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG001", "EG003"],
        "placebo_groups": ["EG000", "EG002"],
        "extra_variants": [
            ("METREX_HIGH_EOS", ["EG001"], ["EG000"], "High-Eosinophil Stratum", "100 mg SC Q4W"),
        ],
        "dose_regimen": "100 mg SC Q4W",
        "followup_window": "52 wk tx (SAEs to wk 60)",
        "enrolled_eosinophil_criteria": "Stratified high (>=150 screen / >=300 prior yr) and low strata",
        "mari_2027_adjudicated_mace": "No",
        "year_primary_pub": 2017,
    },
    {
        "trial": "METREO",
        "nct": "NCT02105961",
        "drug": "Mepolizumab",
        "pathway": "IL-5",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG001", "EG002"],
        "placebo_groups": ["EG000"],
        "extra_variants": [
            ("METREO_100MG", ["EG001"], ["EG000"], "Dose Sensitivity: 100 mg SC Q4W", "100 mg SC Q4W"),
            ("METREO_300MG", ["EG002"], ["EG000"], "Dose Sensitivity: 300 mg SC Q4W", "300 mg SC Q4W"),
        ],
        "dose_regimen": "100 mg / 300 mg SC Q4W",
        "followup_window": "52 wk tx (SAEs to wk 60)",
        "enrolled_eosinophil_criteria": "Eosinophilic (>=150 screen or >=300 prior yr)",
        "mari_2027_adjudicated_mace": "No",
        "year_primary_pub": 2017,
    },
    {
        "trial": "GALATHEA",
        "nct": "NCT02138916",
        "drug": "Benralizumab",
        "pathway": "IL-5Ra",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG000", "EG001"],
        "placebo_groups": ["EG002"],
        "extra_variants": [
            ("GALATHEA_30MG", ["EG000"], ["EG002"], "Dose Sensitivity: 30 mg SC Q8W", "30 mg SC Q8W"),
            ("GALATHEA_100MG", ["EG001"], ["EG002"], "Dose Sensitivity: 100 mg SC Q8W", "100 mg SC Q8W"),
        ],
        "dose_regimen": "30 mg / 100 mg SC Q8W",
        "followup_window": "56 wk tx (SAEs to wk 60)",
        "enrolled_eosinophil_criteria": "All-comer safety set (stratified <220 and >=220/uL; primary >=220/uL)",
        "mari_2027_adjudicated_mace": "No",
        "year_primary_pub": 2019,
    },
    {
        "trial": "TERRANOVA",
        "nct": "NCT02155660",
        "drug": "Benralizumab",
        "pathway": "IL-5Ra",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG000", "EG001", "EG002"],
        "placebo_groups": ["EG003"],
        "extra_variants": [
            ("TERRANOVA_10MG", ["EG000"], ["EG003"], "Dose Sensitivity: 10 mg SC Q8W", "10 mg SC Q8W"),
            ("TERRANOVA_30MG", ["EG001"], ["EG003"], "Dose Sensitivity: 30 mg SC Q8W", "30 mg SC Q8W"),
            ("TERRANOVA_100MG", ["EG002"], ["EG003"], "Dose Sensitivity: 100 mg SC Q8W", "100 mg SC Q8W"),
        ],
        "dose_regimen": "10 mg / 30 mg / 100 mg SC Q8W",
        "followup_window": "56 wk tx (SAEs to wk 60)",
        "enrolled_eosinophil_criteria": "All-comer safety set (stratified <220 and >=220/uL; primary >=220/uL)",
        "mari_2027_adjudicated_mace": "No",
        "year_primary_pub": 2019,
    },
    {
        "trial": "BOREAS",
        "nct": "NCT03930732",
        "drug": "Dupilumab",
        "pathway": "IL-4Ra",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG001"],
        "placebo_groups": ["EG000"],
        "extra_variants": [],
        "dose_regimen": "300 mg SC Q2W",
        "followup_window": "52 wk tx (+98 d; <=491 d)",
        "enrolled_eosinophil_criteria": "Eosinophilic (>=300/uL) + chronic bronchitis",
        "mari_2027_adjudicated_mace": "Yes",
        "year_primary_pub": 2023,
    },
    {
        "trial": "COURSE",
        "nct": "NCT04039113",
        "drug": "Tezepelumab",
        "pathway": "TSLP",
        "phase": "Phase 2a",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG000"],
        "placebo_groups": ["EG001"],
        "extra_variants": [],
        "dose_regimen": "420 mg SC Q4W",
        "followup_window": "52 wk tx (SAEs to wk 64)",
        "enrolled_eosinophil_criteria": "All-comer safety set (stratified <150, 150-<300, >=300/uL)",
        "mari_2027_adjudicated_mace": "No",
        "year_primary_pub": 2025,
    },
    {
        "trial": "NOTUS",
        "nct": "NCT04456673",
        "drug": "Dupilumab",
        "pathway": "IL-4Ra",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG001"],
        "placebo_groups": ["EG000"],
        "extra_variants": [],
        "dose_regimen": "300 mg SC Q2W",
        "followup_window": "52 wk tx (+98 d; <=506 d)",
        "enrolled_eosinophil_criteria": "Eosinophilic (>=300/uL) + chronic bronchitis",
        "mari_2027_adjudicated_mace": "Yes",
        "year_primary_pub": 2024,
    },
    {
        "trial": "MATINEE",
        "nct": "NCT04133909",
        "drug": "Mepolizumab",
        "pathway": "IL-5",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG000"],
        "placebo_groups": ["EG001"],
        "extra_variants": [],
        "dose_regimen": "100 mg SC Q4W",
        "followup_window": "52-104 wk (SAEs <=wk 104)",
        "enrolled_eosinophil_criteria": "Eosinophilic (>=300/uL)",
        "mari_2027_adjudicated_mace": "Yes",
        "year_primary_pub": 2025,
    },
    {
        "trial": "RESOLUTE",
        "nct": "NCT04053634",
        "drug": "Benralizumab",
        "pathway": "IL-5Ra",
        "phase": "Phase 3",
        "cohort_inclusion": "primary_9_exacerbation_prevention",
        "active_groups": ["EG000"],
        "placebo_groups": ["EG001"],
        "extra_variants": [],
        "dose_regimen": "100 mg SC Q8W",
        "followup_window": "56 wk prim. (var. <=296 wk)",
        "enrolled_eosinophil_criteria": "Eosinophilic (>=300/uL) + frequent exacerbations",
        "mari_2027_adjudicated_mace": "No (results posted Nov 2026)",
        "year_primary_pub": 2026,
    },
    # Three additional smaller / older / acute-hospitalization posted COPD anti-T2 RCTs (12-trial sensitivity)
    {
        "trial": "NCT01227278_Ph2a",
        "nct": "NCT01227278",
        "drug": "Benralizumab",
        "pathway": "IL-5Ra",
        "phase": "Phase 2a",
        "cohort_inclusion": "sensitivity_3_additional_posted_rcts",
        "active_groups": ["EG001"],
        "placebo_groups": ["EG000"],
        "extra_variants": [],
        "dose_regimen": "100 mg SC Q4W/Q8W",
        "followup_window": "56 wk tx (SAEs to d 561)",
        "enrolled_eosinophil_criteria": "Sputum eosinophils >=3.0% (earlier exploratory Phase 2a)",
        "mari_2027_adjudicated_mace": "No (older small Phase 2a; no arm-level deaths posted)",
        "year_primary_pub": 2014,
    },
    {
        "trial": "NCT01463644_IV",
        "nct": "NCT01463644",
        "drug": "Mepolizumab",
        "pathway": "IL-5",
        "phase": "Phase 3 (small IV)",
        "cohort_inclusion": "sensitivity_3_additional_posted_rcts",
        "active_groups": ["EG000"],
        "placebo_groups": ["EG001"],
        "extra_variants": [],
        "dose_regimen": "750 mg IV Q4W x 6 mo",
        "followup_window": "6 mo tx (SAEs to 10 mo)",
        "enrolled_eosinophil_criteria": "Sputum eosinophils >=3% (single-center IV sputum pilot)",
        "mari_2027_adjudicated_mace": "No (small IV sputum trial)",
        "year_primary_pub": 2017,
    },
    {
        "trial": "COPD_HELP",
        "nct": "NCT04075331",
        "drug": "Mepolizumab",
        "pathway": "IL-5",
        "phase": "Phase 2/3 (acute)",
        "cohort_inclusion": "sensitivity_3_additional_posted_rcts",
        "active_groups": ["EG001"],
        "placebo_groups": ["EG000"],
        "extra_variants": [],
        "dose_regimen": "100 mg SC Q4W (acute hosp.)",
        "followup_window": "48 wk acute post-hosp.",
        "enrolled_eosinophil_criteria": "Acute COPD hospital admission + eosinophils >=300/uL",
        "mari_2027_adjudicated_mace": "No (acute hospitalization pragmatic trial)",
        "year_primary_pub": 2026,
    },
]

# Transparent, auditable MedDRA Preferred Term baskets (all lowercase matching)
PT_MI_NARROW = {
    "acute myocardial infarction",
    "myocardial infarction",
}
PT_MI_ACS = PT_MI_NARROW | {
    "acute coronary syndrome",
    "coronary artery occlusion",
}
PT_STROKE_HEMORRHAGIC = {
    "haemorrhagic stroke",
    "cerebral haemorrhage",
    "basal ganglia haemorrhage",
    "cerebellar haemorrhage",
    "thalamus haemorrhage",
    "haemorrhage intracranial",
    "subarachnoid haemorrhage",  # filtered to Nervous system disorders SOC only
    "cerebral haematoma",
}
PT_STROKE_EXPLICIT_ISCHEMIC = {
    "ischaemic stroke",
    "cerebral infarction",
    "embolic stroke",
    "lacunar stroke",
    "thrombotic stroke",
    "thrombotic cerebral infarction",
    "ischaemic cerebral infarction",
}
PT_STROKE_ISCHEMIC_OR_UNSPEC = PT_STROKE_EXPLICIT_ISCHEMIC | {
    "cerebrovascular accident",
}
PT_STROKE_NON_TRAUMATIC = PT_STROKE_ISCHEMIC_OR_UNSPEC | PT_STROKE_HEMORRHAGIC
PT_ARREST_SCD = {
    "cardiac arrest",
    "cardio-respiratory arrest",
    "sudden cardiac death",
}
PT_STRICT_MACE_PROXY = PT_MI_ACS | PT_STROKE_NON_TRAUMATIC | PT_ARREST_SCD
PT_NARROW_MI_STROKE = PT_MI_NARROW | PT_STROKE_NON_TRAUMATIC
PT_NON_HEMORRHAGIC_MI_STROKE = PT_MI_NARROW | PT_STROKE_ISCHEMIC_OR_UNSPEC
PT_EXPLICIT_ISCHEMIC_MI_STROKE = PT_MI_NARROW | PT_STROKE_EXPLICIT_ISCHEMIC
PT_HEART_FAILURE = {
    "cardiac failure",
    "cardiac failure congestive",
    "congestive heart failure",
    "cardiac failure acute",
    "cardiac failure chronic",
    "left ventricular failure",
    "right ventricular failure",
    "acute right ventricular failure",
    "heart failure with reduced ejection fraction",
    "cardiopulmonary failure",
    "cardiogenic shock",
    "left ventricular dysfunction",
}
PT_ATRIAL_FIBRILLATION = {"atrial fibrillation"}
PT_CORONARY_ISCHEMIC = PT_MI_ACS | {
    "angina unstable",
    "angina pectoris",
    "postinfarction angina",
    "coronary artery disease",
    "coronary artery stenosis",
    "coronary artery insufficiency",
    "arteriosclerosis coronary artery",
    "myocardial ischaemia",
}
PT_VTE = {
    "pulmonary embolism",
    "deep vein thrombosis",
    "pulmonary artery thrombosis",
    "subclavian vein thrombosis",
}


def fetch_ctgov_study(nct: str) -> dict[str, Any]:
    """Fetch live ClinicalTrials.gov v2 study JSON with local cache."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cfile = CACHE_DIR / f"{nct}.json"
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))

    url = f"https://clinicaltrials.gov/api/v2/studies/{nct}"
    last_err: Exception | None = None
    for attempt in range(4):
        if attempt > 0:
            time.sleep(2.0 ** attempt)
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                cfile.write_text(json.dumps(data), encoding="utf-8")
                time.sleep(0.2)
                return data
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError) as exc:
            last_err = exc
    raise RuntimeError(f"Failed to fetch ClinicalTrials.gov study {nct}: {last_err}")


def sum_basket_with_bounds(
    serious_events: list[dict[str, Any]],
    act_ids: list[str],
    pbo_ids: list[str],
    pt_set: set[str] | None = None,
    soc_filter: str | None = None,
) -> tuple[int, int, int, int, list[str]]:
    """Compute both zero-overlap PT-row sum (upper bound) AND per-arm max-overlap lower bound.

    Because separate ClinicalTrials.gov eventGroups represent mutually exclusive randomized
    arms, the exact minimum number of unique affected subjects across a set of arms is the
    sum over disjoint eventGroups of max(numAffected across matching PTs in that eventGroup).
    """
    act_total = 0
    pbo_total = 0
    act_eg_max = {g: 0 for g in act_ids}
    pbo_eg_max = {g: 0 for g in pbo_ids}
    matched_pts: list[str] = []

    for ev in serious_events:
        term_raw = str(ev.get("term", ""))
        term = term_raw.strip().lower()
        soc = str(ev.get("organSystem", "")).strip()
        is_match = False
        if pt_set is not None and term in pt_set:
            if term == "subarachnoid haemorrhage" and soc != "Nervous system disorders":
                continue
            is_match = True
        elif soc_filter is not None and soc == soc_filter:
            is_match = True

        if not is_match:
            continue

        row_act = 0
        row_pbo = 0
        for st in ev.get("stats", []):
            gid = st.get("groupId")
            affected = int(st.get("numAffected") or 0)
            if gid in act_eg_max:
                row_act += affected
                if affected > act_eg_max[gid]:
                    act_eg_max[gid] = affected
            elif gid in pbo_eg_max:
                row_pbo += affected
                if affected > pbo_eg_max[gid]:
                    pbo_eg_max[gid] = affected
        if row_act > 0 or row_pbo > 0:
            act_total += row_act
            pbo_total += row_pbo
            matched_pts.append(f"{term_raw} ({row_act}/{row_pbo})")

    act_lb = sum(act_eg_max.values())
    pbo_lb = sum(pbo_eg_max.values())
    return act_total, pbo_total, act_lb, pbo_lb, matched_pts


def peto_meta(rows: list[tuple[int, int, int, int]]) -> dict[str, float]:
    """Compute exact Yusuf-Peto fixed-effect odds ratio from list of (e_act, n_act, e_pbo, n_pbo)."""
    sum_oe = 0.0
    sum_v = 0.0
    study_log_ors: list[float] = []
    study_vars: list[float] = []
    k_informative = 0

    for e1, n1, e0, n0 in rows:
        tot_e = e1 + e0
        tot_n = n1 + n0
        if tot_e == 0 or tot_e == tot_n or tot_n <= 1:
            continue
        k_informative += 1
        exp_e1 = n1 * tot_e / tot_n
        oe = e1 - exp_e1
        v = (n1 * n0 * tot_e * (tot_n - tot_e)) / ((tot_n ** 2) * (tot_n - 1.0))
        sum_oe += oe
        sum_v += v
        if v > 0:
            study_log_ors.append(oe / v)
            study_vars.append(1.0 / v)

    if sum_v <= 0:
        return {
            "k_inf": 0,
            "or": float("nan"),
            "ci_lo": float("nan"),
            "ci_hi": float("nan"),
            "log_or": float("nan"),
            "se": float("nan"),
            "z": float("nan"),
            "p": float("nan"),
            "q": float("nan"),
            "q_p": float("nan"),
            "i2": float("nan"),
        }

    log_or = sum_oe / sum_v
    se = 1.0 / math.sqrt(sum_v)
    z = log_or / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    or_val = math.exp(log_or)
    ci_lo = math.exp(log_or - 1.959963984540054 * se)
    ci_hi = math.exp(log_or + 1.959963984540054 * se)

    # Heterogeneity Q using Peto weights w_i = V_i; NA for single-study pools (df == 0)
    df = k_informative - 1
    if df > 0:
        q_val = sum((1.0 / var_i) * ((lor - log_or) ** 2) for lor, var_i in zip(study_log_ors, study_vars))
        q_p = float(stats.chi2.sf(q_val, df))
        i2 = max(0.0, (q_val - df) / q_val * 100.0) if q_val > 0 else 0.0
    else:
        q_val = float("nan")
        q_p = float("nan")
        i2 = float("nan")

    return {
        "k_inf": k_informative,
        "or": or_val,
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "log_or": log_or,
        "se": se,
        "z": z,
        "p": p,
        "q": q_val,
        "q_p": q_p,
        "i2": i2,
    }


def mh_and_dl_meta(rows: list[tuple[int, int, int, int]]) -> dict[str, float]:
    """Compute Mantel-Haenszel OR (no CC, RBG SE) and DerSimonian-Laird random-effects OR + Egger test."""
    num_r = 0.0
    den_s = 0.0
    sum_pr = 0.0
    sum_ps_qr = 0.0
    sum_qs = 0.0

    yi_list: list[float] = []
    vi_list: list[float] = []

    for e1, n1, e0, n0 in rows:
        if (e1 == 0 and e0 == 0) or (e1 == n1 and e0 == n0):
            continue
        a, b = float(e1), float(n1 - e1)
        c, d = float(e0), float(n0 - e0)
        t = a + b + c + d
        if t <= 0:
            continue

        r_i = a * d / t
        s_i = b * c / t
        p_i = (a + d) / t
        q_i = (b + c) / t
        num_r += r_i
        den_s += s_i
        sum_pr += p_i * r_i
        sum_ps_qr += p_i * s_i + q_i * r_i
        sum_qs += q_i * s_i

        aa, bb, cc, dd = a, b, c, d
        if 0.0 in (aa, bb, cc, dd):
            aa += 0.5
            bb += 0.5
            cc += 0.5
            dd += 0.5
        yi = math.log((aa * dd) / (bb * cc))
        vi = 1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd
        yi_list.append(yi)
        vi_list.append(vi)

    if num_r > 0 and den_s > 0:
        mh_or = num_r / den_s
        mh_var = (
            sum_pr / (2.0 * (num_r ** 2))
            + sum_ps_qr / (2.0 * num_r * den_s)
            + sum_qs / (2.0 * (den_s ** 2))
        )
        mh_se = math.sqrt(max(mh_var, 1e-18))
        mh_lo = math.exp(math.log(mh_or) - 1.959963984540054 * mh_se)
        mh_hi = math.exp(math.log(mh_or) + 1.959963984540054 * mh_se)
        mh_p = float(2.0 * stats.norm.sf(abs(math.log(mh_or) / mh_se)))
    else:
        mh_or = mh_lo = mh_hi = mh_p = float("nan")

    k = len(yi_list)
    if k >= 1:
        wi = [1.0 / v for v in vi_list]
        sum_w = sum(wi)
        sum_w2 = sum(w * w for w in wi)
        fe_est = sum(w * y for w, y in zip(wi, yi_list)) / sum_w
        q_iv = sum(w * ((y - fe_est) ** 2) for w, y in zip(wi, yi_list))
        df = max(k - 1, 0)
        c_denom = sum_w - (sum_w2 / sum_w) if sum_w > 0 else 0.0
        tau2 = max(0.0, (q_iv - df) / c_denom) if (df > 0 and c_denom > 0) else 0.0
        w_re = [1.0 / (v + tau2) for v in vi_list]
        sum_wre = sum(w_re)
        dl_log_or = sum(w * y for w, y in zip(w_re, yi_list)) / sum_wre
        dl_se = math.sqrt(1.0 / sum_wre)
        dl_or = math.exp(dl_log_or)
        dl_lo = math.exp(dl_log_or - 1.959963984540054 * dl_se)
        dl_hi = math.exp(dl_log_or + 1.959963984540054 * dl_se)
        dl_p = float(2.0 * stats.norm.sf(abs(dl_log_or / dl_se)))
        fe_var = 1.0 / sum_w
        re_var = 1.0 / sum_wre
        d2 = max(0.0, 1.0 - fe_var / re_var) if re_var > 0 else 0.0
        i2_iv = max(0.0, (q_iv - df) / q_iv * 100.0) if (df > 0 and q_iv > 0) else (float("nan") if df == 0 else 0.0)
    else:
        dl_or = dl_lo = dl_hi = dl_p = tau2 = d2 = i2_iv = float("nan")

    if k >= 3:
        se_list = [math.sqrt(v) for v in vi_list]
        prec = [1.0 / s for s in se_list]
        snd = [y / s for y, s in zip(yi_list, se_list)]
        n_obs = float(k)
        x_bar = sum(prec) / n_obs
        y_bar = sum(snd) / n_obs
        sxx = sum((x - x_bar) ** 2 for x in prec)
        sxy = sum((x - x_bar) * (y - y_bar) for x, y in zip(prec, snd))
        if sxx > 1e-12:
            slope = sxy / sxx
            intercept = y_bar - slope * x_bar
            resid = [y - (intercept + slope * x) for x, y in zip(prec, snd)]
            mse = sum(r * r for r in resid) / (n_obs - 2.0)
            se_int = math.sqrt(max(mse * (1.0 / n_obs + (x_bar ** 2) / sxx), 1e-18))
            t_int = intercept / se_int
            egger_p = float(2.0 * stats.t.sf(abs(t_int), df=k - 2))
        else:
            egger_p = float("nan")
    else:
        egger_p = float("nan")

    return {
        "mh_or": mh_or,
        "mh_lo": mh_lo,
        "mh_hi": mh_hi,
        "mh_p": mh_p,
        "dl_or": dl_or,
        "dl_lo": dl_lo,
        "dl_hi": dl_hi,
        "dl_p": dl_p,
        "tau2": tau2,
        "d2": d2,
        "i2_iv": i2_iv,
        "egger_p": egger_p,
    }


def compute_tsa_ris_equal_alloc(
    pc: float,
    rrr: float,
    alpha: float = 0.05,
    power: float = 0.80,
    diversity_d2: float = 0.0,
) -> float:
    """Compute diversity-adjusted Required Information Size (equal-allocation 1:1 benchmark)."""
    if pc <= 0.0 or pc >= 1.0:
        return float("nan")
    p_e = pc * (1.0 - rrr)
    p_bar = 0.5 * (pc + p_e)
    z_alpha = float(stats.norm.isf(alpha / 2.0))
    z_beta = float(stats.norm.isf(1.0 - power))
    den = (pc - p_e) ** 2
    n_per_arm = (
        (
            z_alpha * math.sqrt(2.0 * p_bar * (1.0 - p_bar))
            + z_beta * math.sqrt(pc * (1.0 - pc) + p_e * (1.0 - p_e))
        )
        ** 2
    ) / den
    total_ris = 2.0 * n_per_arm
    if 0.0 < diversity_d2 < 0.99:
        total_ris = total_ris / (1.0 - diversity_d2)
    return total_ris


def compute_obf_sequential_boundaries(
    info_fracs: list[float],
    alpha: float = 0.05,
    n_bins: int = 360,
) -> list[dict[str, Any]]:
    """Canonical two-sided Lan-DeMets O'Brien-Fleming sequential boundaries.

    Computes sequential critical values c_k via recursive finite-grid normal-CDF Markov
    transition integration (n_bins = 360) over the Brownian motion continuation region so
    that cumulative two-sided crossing probabilities track alpha*(t_k) = 2 * [1 - Phi(z_{alpha/2}/sqrt(t_k))]
    (independent integration confirms terminal mortality crossing probability 0.049993 vs 0.050000).
    Once t_k >= 1.0, the terminal look spends remaining alpha up to alpha and subsequent
    post-terminal accruals do not spend extra alpha.
    """
    z_a2 = float(stats.norm.isf(alpha / 2.0))

    def alpha_spend(t: float) -> float:
        if t <= 0.0:
            return 0.0
        if t >= 1.0:
            return alpha
        return float(2.0 * stats.norm.sf(z_a2 / math.sqrt(t)))

    results: list[dict[str, Any]] = []
    prev_t = 0.0
    prev_alpha = 0.0
    prev_mids: np.ndarray | None = None
    prev_mass: np.ndarray | None = None
    terminal_reached = False
    terminal_c = z_a2

    for raw_t in info_fracs:
        if math.isnan(raw_t) or raw_t <= 0.0:
            results.append({
                "raw_t": raw_t,
                "eff_t": float("nan"),
                "cum_alpha": float("nan"),
                "inc_alpha": float("nan"),
                "obf_z": float("nan"),
                "status": "undefined",
            })
            continue

        if terminal_reached:
            results.append({
                "raw_t": raw_t,
                "eff_t": 1.0,
                "cum_alpha": alpha,
                "inc_alpha": 0.0,
                "obf_z": terminal_c,
                "status": "post_terminal_no_extra_spending",
            })
            continue

        eff_t = min(raw_t, 1.0)
        if raw_t >= 1.0:
            terminal_reached = True

        cum_a = alpha_spend(eff_t)
        inc_a = max(cum_a - prev_alpha, 0.0)

        if prev_mids is None or prev_alpha < 1e-14:
            if cum_a < 1e-300:
                c_k = z_a2 / math.sqrt(eff_t)
            else:
                c_k = float(stats.norm.isf(cum_a / 2.0))
            b_k = c_k * math.sqrt(eff_t)
            edges = np.linspace(-b_k, b_k, n_bins + 1)
            prev_mids = 0.5 * (edges[:-1] + edges[1:])
            prev_mass = np.diff(stats.norm.cdf(edges, loc=0.0, scale=math.sqrt(eff_t)))
            check_cum = 1.0 - float(np.sum(prev_mass))
        else:
            delta_t = eff_t - prev_t
            if delta_t <= 1e-12 or inc_a <= 1e-16:
                c_k = z_a2 / math.sqrt(eff_t)
                check_cum = prev_alpha
            else:
                sd_inc = math.sqrt(delta_t)
                assert prev_mass is not None

                def cross_prob(c_cand: float) -> float:
                    b_cand = c_cand * math.sqrt(eff_t)
                    return float(2.0 * np.sum(prev_mass * stats.norm.sf((b_cand - prev_mids) / sd_inc)))

                lo_c = 1.0
                hi_c = max(12.0, z_a2 / math.sqrt(eff_t) + 2.0)
                while cross_prob(hi_c) > inc_a:
                    hi_c *= 1.5
                c_k = float(optimize.brentq(lambda c: cross_prob(c) - inc_a, lo_c, hi_c, xtol=1e-11, rtol=1e-11))
                b_k = c_k * math.sqrt(eff_t)

                edges = np.linspace(-b_k, b_k, n_bins + 1)
                mids = 0.5 * (edges[:-1] + edges[1:])
                z_edges = (edges[:, None] - prev_mids[None, :]) / sd_inc
                trans_mass = np.diff(stats.norm.cdf(z_edges), axis=0)
                prev_mass = trans_mass @ prev_mass
                prev_mids = mids
                check_cum = 1.0 - float(np.sum(prev_mass))

        if abs(check_cum - cum_a) > 1e-6:
            raise RuntimeError(
                f"OBF numerical integration mismatch at t={eff_t:.4f}: check={check_cum:.8g} vs target={cum_a:.8g}"
            )

        if terminal_reached:
            terminal_c = c_k

        results.append({
            "raw_t": raw_t,
            "eff_t": eff_t,
            "cum_alpha": cum_a,
            "inc_alpha": inc_a,
            "obf_z": c_k,
            "status": "terminal_look" if terminal_reached else "interim_look",
        })
        prev_t = eff_t
        prev_alpha = cum_a

    return results


def subgroup_interaction_q(subgroups: list[dict[str, float]]) -> tuple[float, int, float]:
    """Cochran Q_between test for subgroup differences using Peto log-OR and SE."""
    valid = [sg for sg in subgroups if not math.isnan(sg["log_or"]) and sg["se"] > 0]
    if len(valid) < 2:
        return float("nan"), 0, float("nan")
    ws = [1.0 / (sg["se"] ** 2) for sg in valid]
    pooled = sum(w * sg["log_or"] for w, sg in zip(ws, valid)) / sum(ws)
    q_between = sum(w * ((sg["log_or"] - pooled) ** 2) for w, sg in zip(ws, valid))
    df = len(valid) - 1
    p_int = float(stats.chi2.sf(q_between, df))
    return q_between, df, p_int


def bh_adjust(p_items: list[tuple[int, float]]) -> dict[int, float]:
    """Benjamini-Hochberg FDR adjustment retaining full float precision."""
    valid = [(idx, p) for idx, p in p_items if not math.isnan(p)]
    m = len(valid)
    if m == 0:
        return {}
    valid.sort(key=lambda x: x[1])
    out: dict[int, float] = {}
    running_min = 1.0
    for rank in range(m, 0, -1):
        idx, p = valid[rank - 1]
        q = min(running_min, p * m / rank)
        running_min = q
        out[idx] = q
    return out


def fmt_num(val: float, digits: int = 4) -> str | float:
    return round(val, digits) if not math.isnan(val) else ""


def fmt_p(val: float) -> str:
    return f"{val:.6g}" if not math.isnan(val) else ""


def main() -> None:
    meta_rows: list[dict[str, Any]] = []
    event_rows: list[dict[str, Any]] = []

    # 12 prespecified baskets + 1 pure ischemic MI+Stroke sensitivity basket
    baskets: list[tuple[str, str, set[str] | None, str | None, str, bool]] = [
        ("strict_mace_proxy", "Strict MACE-Proxy (MI/ACS + Non-Traumatic Stroke + Cardiac Arrest/SCD)", PT_STRICT_MACE_PROXY, None, "zero_overlap_pt_sum_sensitivity", True),
        ("narrow_mi_stroke", "Narrow MI + Non-Traumatic Stroke", PT_NARROW_MI_STROKE, None, "zero_overlap_pt_sum_sensitivity", True),
        ("mi_acs", "Myocardial Infarction / ACS", PT_MI_ACS, None, "zero_overlap_pt_sum_sensitivity", True),
        ("stroke", "Non-Traumatic Stroke (Ischemic + Hemorrhagic)", PT_STROKE_NON_TRAUMATIC, None, "zero_overlap_pt_sum_sensitivity", True),
        ("cardiac_arrest_scd", "Cardiac Arrest / Sudden Cardiac Death", PT_ARREST_SCD, None, "zero_overlap_pt_sum_sensitivity", True),
        ("all_cause_mortality", "All-Cause Mortality (Exact Unique Subjects)", None, None, "exact_unique_subjects", True),
        ("cardiac_soc_sae", "Cardiac Disorders SOC SAEs (Event Sum)", None, "Cardiac disorders", "zero_overlap_pt_sum_sensitivity", True),
        ("heart_failure_sae", "Heart Failure SAEs", PT_HEART_FAILURE, None, "zero_overlap_pt_sum_sensitivity", True),
        ("atrial_fibrillation_sae", "Atrial Fibrillation SAE (Single PT Unique Subjects)", PT_ATRIAL_FIBRILLATION, None, "exact_unique_subjects", True),
        ("coronary_ischemic_sae", "Coronary Ischemic SAEs (MI/ACS/Angina/CAD)", PT_CORONARY_ISCHEMIC, None, "zero_overlap_pt_sum_sensitivity", True),
        ("vte_sae", "Venous Thromboembolism SAEs (PE/DVT)", PT_VTE, None, "zero_overlap_pt_sum_sensitivity", True),
        ("any_serious_ae", "Any Serious Adverse Event (Exact Unique Subjects)", None, None, "exact_unique_subjects", True),
        ("ischemic_mi_stroke", "Non-Hemorrhagic MI + Stroke (Incl. Unspecified CVA, Excl. Hemorrhagic)", PT_NON_HEMORRHAGIC_MI_STROKE, None, "zero_overlap_pt_sum_sensitivity", False),
        ("explicit_ischemic_mi_stroke", "Explicitly Ischemic MI + Stroke (Excl. Hemorrhagic & Unspecified CVA)", PT_EXPLICIT_ISCHEMIC_MI_STROKE, None, "zero_overlap_pt_sum_sensitivity", False),
    ]

    # Store extracted counts keyed by (trial_key, basket_key):
    # (e_act_ub, n_act, e_pbo_ub, n_pbo, e_act_lb, e_pbo_lb) or None if missing (e.g., NCT01227278 mortality)
    extracted: dict[tuple[str, str], tuple[int, int, int, int, int, int] | None] = {}
    trial_info_map: dict[str, dict[str, Any]] = {}

    for spec in TRIAL_SPECS:
        data = fetch_ctgov_study(spec["nct"])
        ps = data["protocolSection"]
        rs = data["resultsSection"]
        ae = rs["adverseEventsModule"]
        eg_map = {eg["id"]: eg for eg in ae["eventGroups"]}
        serious_events = ae.get("seriousEvents", [])
        sm = ps.get("statusModule", {})
        sponsor = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("name", "")
        ae_timeframe_raw = str(ae.get("timeFrame", "")).replace("\n", " ").strip()
        results_post_date = sm.get("resultsFirstPostDateStruct", {}).get("date", "")

        variants: list[tuple[str, list[str], list[str], str, str]] = [
            (spec["trial"], spec["active_groups"], spec["placebo_groups"], "Overall", spec["dose_regimen"]),
        ]
        for v_key, v_act, v_pbo, v_lbl, v_dose in spec.get("extra_variants", []):
            variants.append((v_key, v_act, v_pbo, v_lbl, v_dose))

        for tkey, act_ids, pbo_ids, stratum_label, dose_lbl in variants:
            n_act = sum(int(eg_map[g]["seriousNumAtRisk"]) for g in act_ids)
            n_pbo = sum(int(eg_map[g]["seriousNumAtRisk"]) for g in pbo_ids)
            s_act = sum(int(eg_map[g].get("seriousNumAffected") or 0) for g in act_ids)
            s_pbo = sum(int(eg_map[g].get("seriousNumAffected") or 0) for g in pbo_ids)

            # Preserve missing mortality as None/NA (NEVER impute 0!)
            deaths_missing = any(eg_map[g].get("deathsNumAffected") is None for g in act_ids + pbo_ids)
            if deaths_missing:
                d_act: int | None = None
                d_pbo: int | None = None
                dn_act: int | None = None
                dn_pbo: int | None = None
            else:
                d_act = sum(int(eg_map[g]["deathsNumAffected"]) for g in act_ids)
                d_pbo = sum(int(eg_map[g]["deathsNumAffected"]) for g in pbo_ids)
                dn_act = sum(int(eg_map[g].get("deathsNumAtRisk") or eg_map[g]["seriousNumAtRisk"]) for g in act_ids)
                dn_pbo = sum(int(eg_map[g].get("deathsNumAtRisk") or eg_map[g]["seriousNumAtRisk"]) for g in pbo_ids)

            info = {
                "trial_key": tkey,
                "trial": spec["trial"],
                "stratum": stratum_label,
                "cohort_inclusion": spec["cohort_inclusion"] if stratum_label == "Overall" else "sensitivity_stratum_or_dose",
                "nct": spec["nct"],
                "drug": spec["drug"],
                "pathway": spec["pathway"],
                "phase": spec["phase"],
                "dose_regimen": dose_lbl,
                "followup_window": spec["followup_window"],
                "ae_timeframe_raw": ae_timeframe_raw,
                "enrolled_eosinophil_criteria": spec["enrolled_eosinophil_criteria"],
                "sponsor": sponsor,
                "n_active": n_act,
                "n_placebo": n_pbo,
                "n_total": n_act + n_pbo,
                "alloc_ratio_act_to_pbo": round(n_act / n_pbo, 3),
                "deaths_active": "" if d_act is None else d_act,
                "deaths_n_active": "" if dn_act is None else dn_act,
                "deaths_placebo": "" if d_pbo is None else d_pbo,
                "deaths_n_placebo": "" if dn_pbo is None else dn_pbo,
                "serious_ae_subjects_active": s_act,
                "serious_ae_subjects_placebo": s_pbo,
                "start_date": sm.get("startDateStruct", {}).get("date", ""),
                "primary_completion_date": sm.get("primaryCompletionDateStruct", {}).get("date", ""),
                "results_first_post_date": results_post_date,
                "mari_2027_adjudicated_mace": spec["mari_2027_adjudicated_mace"],
                "year_primary_pub": spec["year_primary_pub"],
            }
            trial_info_map[tkey] = info
            meta_rows.append(info)

            for bkey, blabel, pt_set, soc_f, count_type, _ in baskets:
                if bkey == "all_cause_mortality":
                    if d_act is None or d_pbo is None or dn_act is None or dn_pbo is None:
                        extracted[(tkey, bkey)] = None
                        event_rows.append({
                            "trial_key": tkey,
                            "trial": spec["trial"],
                            "stratum": stratum_label,
                            "cohort_inclusion": info["cohort_inclusion"],
                            "nct": spec["nct"],
                            "drug": spec["drug"],
                            "pathway": spec["pathway"],
                            "phase": spec["phase"],
                            "basket": bkey,
                            "basket_label": blabel,
                            "count_type": count_type,
                            "events_active": "NA",
                            "events_active_lb": "NA",
                            "events_active_bounds": "NA",
                            "n_active": n_act,
                            "rate_active_pct": "NA",
                            "events_placebo": "NA",
                            "events_placebo_lb": "NA",
                            "events_placebo_bounds": "NA",
                            "n_placebo": n_pbo,
                            "rate_placebo_pct": "NA",
                            "peto_or": "",
                            "peto_ci_lo": "",
                            "peto_ci_hi": "",
                            "fisher_p": "",
                            "matched_meddra_pts": "Not posted in ClinicalTrials.gov eventGroups (NA)",
                        })
                        continue
                    ca, cp, lb_a, lb_p = d_act, d_pbo, d_act, d_pbo
                    use_na, use_np = dn_act, dn_pbo
                    pts_str = "eventGroups.deathsNumAffected"
                elif bkey == "any_serious_ae":
                    ca, cp, lb_a, lb_p = s_act, s_pbo, s_act, s_pbo
                    use_na, use_np = n_act, n_pbo
                    pts_str = "eventGroups.seriousNumAffected"
                else:
                    ca, cp, lb_a, lb_p, matched = sum_basket_with_bounds(
                        serious_events, act_ids, pbo_ids, pt_set=pt_set, soc_filter=soc_f
                    )
                    use_na, use_np = n_act, n_pbo
                    pts_str = "; ".join(matched)

                extracted[(tkey, bkey)] = (ca, use_na, cp, use_np, lb_a, lb_p)
                pm = peto_meta([(ca, use_na, cp, use_np)])
                _, fp = stats.fisher_exact([[ca, max(use_na - ca, 0)], [cp, max(use_np - cp, 0)]], alternative="two-sided")
                act_b_str = f"{ca}" if lb_a == ca else f"{lb_a}-{ca}"
                pbo_b_str = f"{cp}" if lb_p == cp else f"{lb_p}-{cp}"
                event_rows.append({
                    "trial_key": tkey,
                    "trial": spec["trial"],
                    "stratum": stratum_label,
                    "cohort_inclusion": info["cohort_inclusion"],
                    "nct": spec["nct"],
                    "drug": spec["drug"],
                    "pathway": spec["pathway"],
                    "phase": spec["phase"],
                    "basket": bkey,
                    "basket_label": blabel,
                    "count_type": count_type,
                    "events_active": ca,
                    "events_active_lb": lb_a,
                    "events_active_bounds": act_b_str,
                    "n_active": use_na,
                    "rate_active_pct": round(100.0 * ca / use_na, 3),
                    "events_placebo": cp,
                    "events_placebo_lb": lb_p,
                    "events_placebo_bounds": pbo_b_str,
                    "n_placebo": use_np,
                    "rate_placebo_pct": round(100.0 * cp / use_np, 3),
                    "peto_or": fmt_num(pm["or"], 4),
                    "peto_ci_lo": fmt_num(pm["ci_lo"], 4),
                    "peto_ci_hi": fmt_num(pm["ci_hi"], 4),
                    "fisher_p": f"{fp:.6g}",
                    "matched_meddra_pts": pts_str,
                })

    # Sort primary 9 trials strictly by ClinicalTrials.gov resultsFirstPostDateStruct (tie-break by NCT)
    primary_9_keys = [s["trial"] for s in TRIAL_SPECS if s["cohort_inclusion"] == "primary_9_exacerbation_prevention"]
    all_9 = sorted(primary_9_keys, key=lambda tk: (trial_info_map[tk]["results_first_post_date"], trial_info_map[tk]["nct"]))
    # Verify COURSE (2025-02-18) precedes NOTUS (2025-03-17)
    if all_9.index("COURSE") >= all_9.index("NOTUS"):
        raise RuntimeError(f"Chronology check failed: expected COURSE before NOTUS in {all_9}")

    all_12 = sorted(
        [s["trial"] for s in TRIAL_SPECS],
        key=lambda tk: (trial_info_map[tk]["results_first_post_date"], trial_info_map[tk]["nct"]),
    )
    phase3_8 = [tk for tk in all_9 if tk != "COURSE"]
    eos_phase3_8 = ["METREX_HIGH_EOS" if tk == "METREX" else tk for tk in phase3_8]
    eos_all_9 = ["METREX_HIGH_EOS" if tk == "METREX" else tk for tk in all_9]
    mari_3 = ["BOREAS", "NOTUS", "MATINEE"]
    expansion_6 = [tk for tk in all_9 if tk not in mari_3]
    il4ra_dupi = ["BOREAS", "NOTUS"]
    il5_mepo_all = ["METREX", "METREO", "MATINEE"]
    il5_mepo_high = ["METREX_HIGH_EOS", "METREO", "MATINEE"]
    il5_mepo_100mg = ["METREX", "METREO_100MG", "MATINEE"]
    il5_mepo_5 = ["METREX", "METREO", "MATINEE", "NCT01463644_IV", "COPD_HELP"]
    il5ra_benra = ["GALATHEA", "TERRANOVA", "RESOLUTE"]
    il5ra_benra_100mg = ["GALATHEA_100MG", "TERRANOVA_100MG", "RESOLUTE"]
    il5ra_benra_30mg = ["GALATHEA_30MG", "TERRANOVA_30MG"]
    il5ra_benra_4 = ["NCT01227278_Ph2a", "GALATHEA", "TERRANOVA", "RESOLUTE"]
    il5ra_gal_ter = ["GALATHEA", "TERRANOVA"]
    il5_axis_6 = ["METREX", "METREO", "GALATHEA", "TERRANOVA", "MATINEE", "RESOLUTE"]
    tslp_teze = ["COURSE"]

    cohorts: list[tuple[str, str, list[str]]] = [
        ("all_9_rcts", "All 9 Primary Exacerbation-Prevention COPD RCTs (Overall)", all_9),
        ("all_12_rcts_completeness", "12-Trial Completeness Sensitivity (Primary 9 + 3 Additional Posted RCTs)", all_12),
        ("phase3_8_rcts", "Phase 3 Only (8 RCTs, Excl. COURSE)", phase3_8),
        ("eos_enriched_phase3_8", "Phase 3 Using METREX High-Eosinophil Stratum (8 RCTs)", eos_phase3_8),
        ("eos_enriched_all_9", "All 9 RCTs Using METREX High-Eosinophil Stratum", eos_all_9),
        ("mari_anchor_3_rcts", "Mari et al. 3-Trial Adjudicated Anchor Overlap (BOREAS/NOTUS/MATINEE)", mari_3),
        ("expansion_6_rcts", "6 Newly Pooled Registry Trials (METREX/METREO/GALATHEA/TERRANOVA/COURSE/RESOLUTE)", expansion_6),
        ("pathway_il4ra_dupilumab", "Pathway Subgroup: IL-4Ra (Dupilumab: BOREAS + NOTUS)", il4ra_dupi),
        ("pathway_il5_mepolizumab_all", "Pathway Subgroup: IL-5 (Mepolizumab: METREX + METREO + MATINEE)", il5_mepo_all),
        ("pathway_il5_mepolizumab_high_eos", "Pathway Subgroup: IL-5 (Mepolizumab High-Eos: METREX-High + METREO + MATINEE)", il5_mepo_high),
        ("sensitivity_mepolizumab_100mg_only", "Dose Sensitivity: Mepolizumab 100 mg SC Only (METREX + METREO-100 + MATINEE)", il5_mepo_100mg),
        ("sensitivity_il5_mepolizumab_5_rcts", "Completeness Sensitivity: All 5 Mepolizumab COPD RCTs (incl. IV & COPD-HELP)", il5_mepo_5),
        ("pathway_il5ra_benralizumab", "Pathway Subgroup: IL-5Ra (Benralizumab: GALATHEA + TERRANOVA + RESOLUTE)", il5ra_benra),
        ("sensitivity_benralizumab_100mg_only", "Dose Sensitivity: Benralizumab 100 mg Only (GALATHEA-100 + TERRANOVA-100 + RESOLUTE, 1:1)", il5ra_benra_100mg),
        ("sensitivity_benralizumab_30mg_only", "Dose Sensitivity: Benralizumab 30 mg Only (GALATHEA-30 + TERRANOVA-30, 1:1)", il5ra_benra_30mg),
        ("sensitivity_il5ra_benralizumab_4_rcts", "Completeness Sensitivity: All 4 Benralizumab COPD RCTs (incl. NCT01227278)", il5ra_benra_4),
        ("pathway_il5ra_galathea_terranova", "Benralizumab Pre-RESOLUTE (GALATHEA + TERRANOVA)", il5ra_gal_ter),
        ("pathway_il5_axis_combined", "Combined Anti-IL-5 / IL-5Ra Axis (Mepolizumab + Benralizumab, 6 RCTs)", il5_axis_6),
        ("pathway_tslp_tezepelumab", "Pathway Subgroup: TSLP (Tezepelumab: COURSE Phase 2a)", tslp_teze),
    ]

    summary_rows: list[dict[str, Any]] = []
    peto_cache: dict[tuple[str, str], dict[str, float]] = {}

    # Track interaction row indices for exact BH-FDR adjustments
    inter_4pw_12_items: list[tuple[int, float]] = []
    inter_all_60_items: list[tuple[int, float]] = []
    inter_all_exec_items: list[tuple[int, float]] = []

    for bkey, blabel, _, _, count_type, is_primary_12 in baskets:
        for ckey, clabel, tlist in cohorts:
            # Skip trials where this endpoint was not posted (e.g. NCT01227278 mortality = NA)
            valid_tlist = [tk for tk in tlist if extracted[(tk, bkey)] is not None]
            ext_items = [extracted[(tk, bkey)] for tk in valid_tlist]
            tuple_rows = [(x[0], x[1], x[2], x[3]) for x in ext_items if x is not None]
            e_act = sum(x[0] for x in ext_items if x is not None)
            n_act = sum(x[1] for x in ext_items if x is not None)
            e_pbo = sum(x[2] for x in ext_items if x is not None)
            n_pbo = sum(x[3] for x in ext_items if x is not None)
            lb_act = sum(x[4] for x in ext_items if x is not None)
            lb_pbo = sum(x[5] for x in ext_items if x is not None)

            pm = peto_meta(tuple_rows)
            md = mh_and_dl_meta(tuple_rows)
            peto_cache[(bkey, ckey)] = pm

            # Equal-allocation RIS benchmark & exact canonical sequential OBF bound across chronological trials
            pc = e_pbo / n_pbo if n_pbo > 0 else 0.0
            ris_rrr25 = compute_tsa_ris_equal_alloc(pc, 0.25, diversity_d2=md["d2"]) if pc > 0 else float("nan")
            ris_rrr30 = compute_tsa_ris_equal_alloc(pc, 0.30, diversity_d2=md["d2"]) if pc > 0 else float("nan")
            pct_ris25 = (100.0 * (n_act + n_pbo) / ris_rrr25) if (not math.isnan(ris_rrr25) and ris_rrr25 > 0) else float("nan")
            pct_ris30 = (100.0 * (n_act + n_pbo) / ris_rrr30) if (not math.isnan(ris_rrr30) and ris_rrr30 > 0) else float("nan")

            # Compute exact canonical sequential OBF boundary across this cohort's chronological accrual
            chron_tlist = sorted(
                valid_tlist,
                key=lambda tk: (trial_info_map[tk]["results_first_post_date"], trial_info_map[tk]["nct"]),
            )
            cum_ns: list[int] = []
            running_n = 0
            for tk in chron_tlist:
                x = extracted[(tk, bkey)]
                assert x is not None
                running_n += x[1] + x[3]
                cum_ns.append(running_n)
            if not math.isnan(ris_rrr25) and ris_rrr25 > 0 and cum_ns:
                obf_seq_25 = compute_obf_sequential_boundaries([cn / ris_rrr25 for cn in cum_ns])
                obf_z_25 = obf_seq_25[-1]["obf_z"]
            else:
                obf_z_25 = float("nan")
            if not math.isnan(ris_rrr30) and ris_rrr30 > 0 and cum_ns:
                obf_seq_30 = compute_obf_sequential_boundaries([cn / ris_rrr30 for cn in cum_ns])
                obf_z_30 = obf_seq_30[-1]["obf_z"]
            else:
                obf_z_30 = float("nan")

            act_b_str = f"{e_act}" if lb_act == e_act else f"{lb_act}-{e_act}"
            pbo_b_str = f"{e_pbo}" if lb_pbo == e_pbo else f"{lb_pbo}-{e_pbo}"

            summary_rows.append({
                "basket": bkey,
                "basket_label": blabel,
                "count_type": count_type,
                "cohort": ckey,
                "cohort_label": clabel,
                "k_trials": len(valid_tlist),
                "k_informative": pm["k_inf"],
                "events_active": e_act,
                "events_active_lb": lb_act,
                "events_active_bounds": act_b_str,
                "n_active": n_act,
                "rate_active_pct": round(100.0 * e_act / n_act, 3) if n_act > 0 else "",
                "events_placebo": e_pbo,
                "events_placebo_lb": lb_pbo,
                "events_placebo_bounds": pbo_b_str,
                "n_placebo": n_pbo,
                "rate_placebo_pct": round(100.0 * e_pbo / n_pbo, 3) if n_pbo > 0 else "",
                "n_total": n_act + n_pbo,
                "peto_or": fmt_num(pm["or"], 4),
                "peto_ci_lo": fmt_num(pm["ci_lo"], 4),
                "peto_ci_hi": fmt_num(pm["ci_hi"], 4),
                "peto_z": fmt_num(pm["z"], 4),
                "peto_p": fmt_p(pm["p"]),
                "mh_or": fmt_num(md["mh_or"], 4),
                "mh_ci_lo": fmt_num(md["mh_lo"], 4),
                "mh_ci_hi": fmt_num(md["mh_hi"], 4),
                "mh_p": fmt_p(md["mh_p"]),
                "dl_or": fmt_num(md["dl_or"], 4),
                "dl_ci_lo": fmt_num(md["dl_lo"], 4),
                "dl_ci_hi": fmt_num(md["dl_hi"], 4),
                "dl_p": fmt_p(md["dl_p"]),
                "cochran_q_peto": fmt_num(pm["q"], 4),
                "cochran_q_p": fmt_p(pm["q_p"]),
                "i2_peto_pct": fmt_num(pm["i2"], 2),
                "tau2": fmt_num(md["tau2"], 5),
                "egger_p": fmt_p(md["egger_p"]),
                "tsa_ris_type": "equal_allocation_benchmark",
                "tsa_ris_rrr25": fmt_num(ris_rrr25, 1),
                "tsa_pct_ris_rrr25": fmt_num(pct_ris25, 2),
                "tsa_obf_z_rrr25": fmt_num(obf_z_25, 4),
                "tsa_ris_rrr30": fmt_num(ris_rrr30, 1),
                "tsa_pct_ris_rrr30": fmt_num(pct_ris30, 2),
                "tsa_obf_z_rrr30": fmt_num(obf_z_30, 4),
                "subgroup_q_between": "",
                "subgroup_df": "",
                "subgroup_p_interaction": "",
                "subgroup_fdr_q_4pathway_12": "",
                "subgroup_fdr_q_all_60": "",
                "subgroup_fdr_q_all_executed": "",
            })

        # Add dedicated subgroup interaction test rows for each basket
        interactions = [
            ("interaction_4_pathways", "Subgroup Interaction: 4 Pathways (IL-4Ra vs IL-5 vs IL-5Ra vs TSLP)",
             ["pathway_il4ra_dupilumab", "pathway_il5_mepolizumab_all", "pathway_il5ra_benralizumab", "pathway_tslp_tezepelumab"]),
            ("interaction_3_phase3_pathways", "Subgroup Interaction: 3 Phase-3 Pathways (IL-4Ra vs IL-5 vs IL-5Ra)",
             ["pathway_il4ra_dupilumab", "pathway_il5_mepolizumab_all", "pathway_il5ra_benralizumab"]),
            ("interaction_il4ra_vs_il5_axis", "Subgroup Interaction: IL-4Ra (Dupilumab) vs Anti-IL-5/5Ra Axis (6 RCTs)",
             ["pathway_il4ra_dupilumab", "pathway_il5_axis_combined"]),
            ("interaction_il4ra_vs_il5ra_benra", "Subgroup Interaction: IL-4Ra (Dupilumab) vs IL-5Ra (Benralizumab)",
             ["pathway_il4ra_dupilumab", "pathway_il5ra_benralizumab"]),
            ("interaction_il4ra_vs_il5_mepo", "Subgroup Interaction: IL-4Ra (Dupilumab) vs IL-5 (Mepolizumab)",
             ["pathway_il4ra_dupilumab", "pathway_il5_mepolizumab_all"]),
        ]
        for ikey, ilabel, sg_keys in interactions:
            qb, df, pint = subgroup_interaction_q([peto_cache[(bkey, sk)] for sk in sg_keys])
            row_idx = len(summary_rows)
            if not math.isnan(pint):
                inter_all_exec_items.append((row_idx, pint))
                if is_primary_12:
                    inter_all_60_items.append((row_idx, pint))
                    if ikey == "interaction_4_pathways":
                        inter_4pw_12_items.append((row_idx, pint))

            summary_rows.append({
                "basket": bkey,
                "basket_label": blabel,
                "count_type": count_type,
                "cohort": ikey,
                "cohort_label": ilabel,
                "k_trials": "",
                "k_informative": "",
                "events_active": "",
                "events_active_lb": "",
                "events_active_bounds": "",
                "n_active": "",
                "rate_active_pct": "",
                "events_placebo": "",
                "events_placebo_lb": "",
                "events_placebo_bounds": "",
                "n_placebo": "",
                "rate_placebo_pct": "",
                "n_total": "",
                "peto_or": "",
                "peto_ci_lo": "",
                "peto_ci_hi": "",
                "peto_z": "",
                "peto_p": "",
                "mh_or": "",
                "mh_ci_lo": "",
                "mh_ci_hi": "",
                "mh_p": "",
                "dl_or": "",
                "dl_ci_lo": "",
                "dl_ci_hi": "",
                "dl_p": "",
                "cochran_q_peto": "",
                "cochran_q_p": "",
                "i2_peto_pct": "",
                "tau2": "",
                "egger_p": "",
                "tsa_ris_type": "",
                "tsa_ris_rrr25": "",
                "tsa_pct_ris_rrr25": "",
                "tsa_obf_z_rrr25": "",
                "tsa_ris_rrr30": "",
                "tsa_pct_ris_rrr30": "",
                "tsa_obf_z_rrr30": "",
                "subgroup_q_between": fmt_num(qb, 4),
                "subgroup_df": df,
                "subgroup_p_interaction": fmt_p(pint),
                "subgroup_fdr_q_4pathway_12": "",
                "subgroup_fdr_q_all_60": "",
                "subgroup_fdr_q_all_executed": "",
            })

    # Apply exact BH-FDR multiplicity adjustments with full float precision
    q_4pw_12 = bh_adjust(inter_4pw_12_items)
    q_all_60 = bh_adjust(inter_all_60_items)
    q_all_exec = bh_adjust(inter_all_exec_items)
    for idx, q in q_4pw_12.items():
        summary_rows[idx]["subgroup_fdr_q_4pathway_12"] = f"{q:.6g}"
    for idx, q in q_all_60.items():
        summary_rows[idx]["subgroup_fdr_q_all_60"] = f"{q:.6g}"
    for idx, q in q_all_exec.items():
        summary_rows[idx]["subgroup_fdr_q_all_executed"] = f"{q:.6g}"

    # Build chronological TSA trajectory CSV sorted strictly by ClinicalTrials.gov resultsFirstPostDateStruct
    tsa_rows: list[dict[str, Any]] = []
    for bkey in ["strict_mace_proxy", "all_cause_mortality"]:
        all_ext = [extracted[(tk, bkey)] for tk in all_9]
        all_tuples = [(x[0], x[1], x[2], x[3]) for x in all_ext if x is not None]
        pc_all = sum(r[2] for r in all_tuples) / sum(r[3] for r in all_tuples)
        md_all = mh_and_dl_meta(all_tuples)
        ris_25 = compute_tsa_ris_equal_alloc(pc_all, 0.25, diversity_d2=md_all["d2"])
        ris_30 = compute_tsa_ris_equal_alloc(pc_all, 0.30, diversity_d2=md_all["d2"])

        cum_ns: list[int] = []
        running_n = 0
        for tk in all_9:
            x = extracted[(tk, bkey)]
            assert x is not None
            running_n += x[1] + x[3]
            cum_ns.append(running_n)

        seq_25 = compute_obf_sequential_boundaries([cn / ris_25 for cn in cum_ns])
        seq_30 = compute_obf_sequential_boundaries([cn / ris_30 for cn in cum_ns])

        cum_tuples: list[tuple[int, int, int, int]] = []
        cum_n = 0
        for step_idx, (tk, b25, b30) in enumerate(zip(all_9, seq_25, seq_30), 1):
            x = extracted[(tk, bkey)]
            assert x is not None
            cum_tuples.append((x[0], x[1], x[2], x[3]))
            cum_n += x[1] + x[3]
            pm = peto_meta(cum_tuples)
            tsa_rows.append({
                "basket": bkey,
                "step": step_idx,
                "trial_added": tk,
                "nct": trial_info_map[tk]["nct"],
                "drug": trial_info_map[tk]["drug"],
                "pathway": trial_info_map[tk]["pathway"],
                "results_first_post_date": trial_info_map[tk]["results_first_post_date"],
                "year_primary_pub": trial_info_map[tk]["year_primary_pub"],
                "cum_n": cum_n,
                "cum_events_active": sum(r[0] for r in cum_tuples),
                "cum_events_placebo": sum(r[2] for r in cum_tuples),
                "cum_peto_or": fmt_num(pm["or"], 4),
                "cum_peto_z": fmt_num(pm["z"], 4),
                "cum_peto_p": fmt_p(pm["p"]),
                "control_rate_pct": round(100.0 * pc_all, 3),
                "ris_type": "equal_allocation_benchmark",
                "ris_rrr25": round(ris_25, 1),
                "info_frac_rrr25_pct": round(100.0 * b25["raw_t"], 2),
                "obf_alpha_spent_rrr25": f"{b25['cum_alpha']:.6g}",
                "obf_z_rrr25": round(b25["obf_z"], 4),
                "obf_status_rrr25": b25["status"],
                "ris_rrr30": round(ris_30, 1),
                "info_frac_rrr30_pct": round(100.0 * b30["raw_t"], 2),
                "obf_alpha_spent_rrr30": f"{b30['cum_alpha']:.6g}",
                "obf_z_rrr30": round(b30["obf_z"], 4),
                "obf_status_rrr30": b30["status"],
            })

    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            raise RuntimeError(f"Refusing to write empty CSV: {path}")
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "ctgov_trial_metadata.csv", meta_rows)
    write_csv(ROOT / "ctgov_cardiovascular_sae_events.csv", event_rows)
    write_csv(ROOT / "ctgov_meta_analysis_summary.csv", summary_rows)
    write_csv(ROOT / "ctgov_tsa_trajectory.csv", tsa_rows)

    print("=== PILLAR 1: CLINICALTRIALS.GOV 9-TRIAL (+12-TRIAL & DOSE SENSITIVITY) SUMMARY ===")
    for r in summary_rows:
        if r["basket"] in {"strict_mace_proxy", "narrow_mi_stroke", "ischemic_mi_stroke", "explicit_ischemic_mi_stroke", "all_cause_mortality", "atrial_fibrillation_sae"}:
            if r["cohort"] in {
                "all_9_rcts", "all_12_rcts_completeness", "phase3_8_rcts", "eos_enriched_phase3_8", "mari_anchor_3_rcts",
                "pathway_il4ra_dupilumab", "pathway_il5_mepolizumab_all", "sensitivity_mepolizumab_100mg_only",
                "pathway_il5ra_benralizumab", "sensitivity_benralizumab_100mg_only", "sensitivity_benralizumab_30mg_only",
                "pathway_tslp_tezepelumab",
                "interaction_4_pathways", "interaction_3_phase3_pathways", "interaction_il4ra_vs_il5ra_benra",
            }:
                if r["subgroup_p_interaction"]:
                    print(
                        f"  [{r['basket']}] {r['cohort']}: Q={r['subgroup_q_between']} (df={r['subgroup_df']}), "
                        f"p_int={r['subgroup_p_interaction']}, q_4pw12={r['subgroup_fdr_q_4pathway_12']}, q_all60={r['subgroup_fdr_q_all_60']}"
                    )
                else:
                    print(
                        f"  [{r['basket']}] {r['cohort']} (k={r['k_trials']}, N={r['n_total']}): "
                        f"[{r['events_active_bounds']}]/{r['n_active']} vs [{r['events_placebo_bounds']}]/{r['n_placebo']} | "
                        f"Peto={r['peto_or']} ({r['peto_ci_lo']}-{r['peto_ci_hi']}, p={r['peto_p']}) | "
                        f"DL={r['dl_or']} ({r['dl_ci_lo']}-{r['dl_ci_hi']}, p={r['dl_p']}) | "
                        f"I2={r['i2_peto_pct']}% | RIS30={r['tsa_ris_rrr30']} ({r['tsa_pct_ris_rrr30']}%, Z_OBF={r['tsa_obf_z_rrr30']})"
                    )


if __name__ == "__main__":
    main()
