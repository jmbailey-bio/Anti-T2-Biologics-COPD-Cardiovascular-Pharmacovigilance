#!/usr/bin/env python3
"""Pillar 2: Indication-Stratified OpenFDA FAERS Pharmacovigilance Surveillance of Anti-T2 Biologics in COPD.

Audits 5 anti-T2 biologics (dupilumab, mepolizumab, benralizumab, tezepelumab, omalizumab)
and 4 active inhaled/oral COPD comparators (Trelegy Ellipta, Breztri Aerosphere, tiotropium,
roflumilast) across all-date records through the live OpenFDA snapshot max receivedate:
  1. COPD-restricted (vs rest-of-COPD FAERS background + strictly disjoint head-to-head comparisons)
  2. COPD serious-report-restricted (`serious:1`) vs rest-of-serious-COPD AND disjoint head-to-head
  3. Asthma-restricted (all reports + `serious:1`-restricted + strictly disjoint head-to-head)
  4. Non-airway Atopic Dermatitis (dupilumab vs rest-of-AD + disjoint COPD-only vs AD-only,
     both all-reports AND `serious:1`-restricted)
  5. Global All-Indications (vs total FAERS background)

Note on FAERS Indication Query Semantics:
  OpenFDA indication queries (`patient.drug.drugindication:"..."`) match reports mentioning both
  the drug and the indication anywhere in the report's drug array (spot-checked ~84% drug-entry-
  level linkage in live records). All counts use strict consistency assertions (no silent clamps),
  validated OpenFDA NOT_FOUND ("No matches found") handling, and full float precision prior to
  Benjamini-Hochberg FDR adjustment.

Also quantifies:
  - Exact % of reports missed by openfda.generic_name alone vs union generic + brand/medicinalproduct queries
  - Live OpenFDA snapshot `meta.last_updated` and max `receivedate`
  - Post-US-approval date-filtered COPD counts (dupilumab >=2024-09-27; mepolizumab >=2025-05-22)
  - Annual COPD reporting velocity (2020-2025 full years; 2026 Jan-Sep partial year) plus
    matched like-period velocity (Jan-Sep 2025 vs Jan-Sep 2026)

Outputs (root directory):
  - faers_cohort_counts.csv
  - faers_disproportionality_results.csv
  - faers_temporal_velocity.csv
"""

from __future__ import annotations

import csv
import math
import urllib.parse
from pathlib import Path
from typing import Any

from openfda_client import (
    exact_fisher_with_log10p,
    fetch_openfda_json,
    haldane_or_ci95,
    is_validated_openfda_not_found,
)

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "openfda"
OPENFDA_EVENT_URL = "https://api.fda.gov/drug/event.json"

# Drug definitions: (display_name, class_label, generic_only_query, union_query, post_approval_copd_start)
DRUG_DEFS: dict[str, dict[str, str]] = {
    "Dupilumab": {
        "class": "IL-4Ra Biologic",
        "generic_only": 'patient.drug.openfda.generic_name:"DUPILUMAB"',
        "union": '(patient.drug.openfda.generic_name:"DUPILUMAB" OR patient.drug.medicinalproduct:"DUPIXENT" OR patient.drug.medicinalproduct:"DUPILUMAB")',
        "copd_approval_date": "20240927",
    },
    "Mepolizumab": {
        "class": "IL-5 Biologic",
        "generic_only": 'patient.drug.openfda.generic_name:"MEPOLIZUMAB"',
        "union": '(patient.drug.openfda.generic_name:"MEPOLIZUMAB" OR patient.drug.medicinalproduct:"NUCALA" OR patient.drug.medicinalproduct:"MEPOLIZUMAB")',
        "copd_approval_date": "20250522",
    },
    "Benralizumab": {
        "class": "IL-5Ra Biologic",
        "generic_only": 'patient.drug.openfda.generic_name:"BENRALIZUMAB"',
        "union": '(patient.drug.openfda.generic_name:"BENRALIZUMAB" OR patient.drug.medicinalproduct:"FASENRA" OR patient.drug.medicinalproduct:"BENRALIZUMAB")',
        "copd_approval_date": "",
    },
    "Tezepelumab": {
        "class": "TSLP Biologic",
        "generic_only": 'patient.drug.openfda.generic_name:"TEZEPELUMAB-EKKO"',
        "union": '(patient.drug.openfda.generic_name:"TEZEPELUMAB" OR patient.drug.openfda.generic_name:"TEZEPELUMAB-EKKO" OR patient.drug.medicinalproduct:"TEZSPIRE" OR patient.drug.medicinalproduct:"TEZEPELUMAB")',
        "copd_approval_date": "",
    },
    "Omalizumab": {
        "class": "IgE Biologic (CV Label Benchmark)",
        "generic_only": 'patient.drug.openfda.generic_name:"OMALIZUMAB"',
        "union": '(patient.drug.openfda.generic_name:"OMALIZUMAB" OR patient.drug.medicinalproduct:"XOLAIR" OR patient.drug.medicinalproduct:"OMALIZUMAB")',
        "copd_approval_date": "",
    },
    "Trelegy_FF_UMEC_VI": {
        "class": "COPD Triple Inhaled (ICS/LAMA/LABA)",
        "generic_only": 'patient.drug.openfda.generic_name:"FLUTICASONE FUROATE, UMECLIDINIUM BROMIDE AND VILANTEROL TRIFENATATE"',
        "union": '(patient.drug.openfda.generic_name:"FLUTICASONE FUROATE, UMECLIDINIUM BROMIDE AND VILANTEROL TRIFENATATE" OR patient.drug.medicinalproduct:"TRELEGY" OR patient.drug.medicinalproduct:"TRELEGY ELLIPTA" OR patient.drug.openfda.brand_name:"TRELEGY ELLIPTA")',
        "copd_approval_date": "",
    },
    "Breztri_BUD_GLY_FOR": {
        "class": "COPD Triple Inhaled (ICS/LAMA/LABA)",
        "generic_only": 'patient.drug.openfda.generic_name:"BUDESONIDE, GLYCOPYRROLATE, AND FORMOTEROL FUMARATE"',
        "union": '(patient.drug.openfda.generic_name:"BUDESONIDE, GLYCOPYRROLATE, AND FORMOTEROL FUMARATE" OR patient.drug.medicinalproduct:"BREZTRI" OR patient.drug.medicinalproduct:"BREZTRI AEROSPHERE" OR patient.drug.openfda.brand_name:"BREZTRI AEROSPHERE")',
        "copd_approval_date": "",
    },
    "Tiotropium": {
        "class": "COPD LAMA Comparator",
        "generic_only": 'patient.drug.openfda.generic_name:"TIOTROPIUM"',
        "union": '(patient.drug.openfda.generic_name:"TIOTROPIUM" OR patient.drug.openfda.generic_name:"TIOTROPIUM BROMIDE" OR patient.drug.medicinalproduct:"SPIRIVA" OR patient.drug.medicinalproduct:"TIOTROPIUM")',
        "copd_approval_date": "",
    },
    "Roflumilast": {
        "class": "COPD PDE4 Inhibitor Comparator",
        "generic_only": 'patient.drug.openfda.generic_name:"ROFLUMILAST"',
        "union": '(patient.drug.openfda.generic_name:"ROFLUMILAST" OR patient.drug.medicinalproduct:"DALIRESP" OR patient.drug.medicinalproduct:"DAXAS" OR patient.drug.medicinalproduct:"ROFLUMILAST")',
        "copd_approval_date": "",
    },
}

IND_COPD = 'patient.drug.drugindication:"CHRONIC OBSTRUCTIVE PULMONARY DISEASE"'
IND_ASTHMA = 'patient.drug.drugindication:"ASTHMA"'
IND_AD = '(patient.drug.drugindication:"ATOPIC DERMATITIS" OR patient.drug.drugindication:"DERMATITIS ATOPIC")'


def pt_expr(terms: list[str]) -> str:
    joined = " OR ".join(f'patient.reaction.reactionmeddrapt:"{t}"' for t in terms)
    return f"({joined})" if len(terms) > 1 else joined


ENDPOINTS: list[tuple[str, str, str, str]] = [
    (
        "mace_proxy_composite",
        "MACE-Proxy Composite (MI/Stroke/Cardiac Arrest)",
        "Cardiovascular",
        pt_expr([
            "MYOCARDIAL INFARCTION",
            "ACUTE MYOCARDIAL INFARCTION",
            "CEREBROVASCULAR ACCIDENT",
            "ISCHAEMIC STROKE",
            "CEREBRAL INFARCTION",
            "HAEMORRHAGIC STROKE",
            "CARDIAC ARREST",
            "CARDIO-RESPIRATORY ARREST",
            "SUDDEN CARDIAC DEATH",
        ]),
    ),
    (
        "mi_composite",
        "Myocardial Infarction (MI / Acute MI)",
        "Cardiovascular",
        pt_expr(["MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION"]),
    ),
    (
        "stroke_composite",
        "Stroke (CVA / Ischemic / Hemorrhagic)",
        "Cardiovascular",
        pt_expr(["CEREBROVASCULAR ACCIDENT", "ISCHAEMIC STROKE", "CEREBRAL INFARCTION", "HAEMORRHAGIC STROKE"]),
    ),
    (
        "cardiac_arrest",
        "Cardiac Arrest / Cardio-Respiratory Arrest",
        "Cardiovascular",
        pt_expr(["CARDIAC ARREST", "CARDIO-RESPIRATORY ARREST"]),
    ),
    (
        "heart_failure",
        "Heart Failure (Cardiac Failure / CHF)",
        "Cardiovascular",
        pt_expr(["CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE"]),
    ),
    (
        "atrial_fibrillation",
        "Atrial Fibrillation",
        "Cardiovascular",
        pt_expr(["ATRIAL FIBRILLATION"]),
    ),
    (
        "vte_composite",
        "Venous Thromboembolism (PE / DVT)",
        "Thromboembolic",
        pt_expr(["PULMONARY EMBOLISM", "DEEP VEIN THROMBOSIS"]),
    ),
    (
        "egpa",
        "Eosinophilic Granulomatosis with Polyangiitis (EGPA)",
        "Eosinophilic Rebound",
        pt_expr(["EOSINOPHILIC GRANULOMATOSIS WITH POLYANGIITIS"]),
    ),
    (
        "eosinophilia_hes",
        "Eosinophilia / Hypereosinophilic Syndrome",
        "Eosinophilic Rebound",
        pt_expr(["EOSINOPHILIA", "HYPEREOSINOPHILIC SYNDROME", "EOSINOPHIL COUNT INCREASED"]),
    ),
    (
        "ocular_surface",
        "Ocular Surface Toxicity (Conjunctivitis / Keratitis)",
        "Pathway-Divergent Immune",
        pt_expr(["CONJUNCTIVITIS", "CONJUNCTIVITIS ALLERGIC", "KERATITIS"]),
    ),
    (
        "arthritis_arthralgia",
        "Arthritis / Arthralgia",
        "Pathway-Divergent Immune",
        pt_expr(["ARTHRITIS", "ARTHRALGIA", "POLYARTHRITIS"]),
    ),
    (
        "anaphylaxis",
        "Anaphylactic Reaction / Shock",
        "Pathway-Divergent Immune",
        pt_expr(["ANAPHYLACTIC REACTION", "ANAPHYLACTIC SHOCK"]),
    ),
    (
        "adrenal_insufficiency",
        "Adrenal Insufficiency / Crisis (Steroid Withdrawal)",
        "Corticosteroid Withdrawal",
        pt_expr(["ADRENAL INSUFFICIENCY", "ADRENAL CRISIS"]),
    ),
    (
        "fatal_outcome",
        "Fatal Outcome (seriousnessdeath=1)",
        "Global Severity",
        "seriousnessdeath:1",
    ),
    (
        "serious_outcome",
        "Serious Outcome (serious=1)",
        "Global Severity",
        "serious:1",
    ),
]


def query_faers_count(search_expr: str) -> int:
    """Query exact FAERS report total; strictly validates NOT_FOUND ('No matches found') -> 0 vs RuntimeError."""
    encoded = urllib.parse.quote(search_expr, safe=':+()"[]')
    url = f"{OPENFDA_EVENT_URL}?search={encoded}&limit=1"
    payload = fetch_openfda_json(url, cache_dir=CACHE_DIR, min_sleep_s=0.26)
    if payload.get("_openfda_not_found"):
        return 0
    if "error" in payload:
        if is_validated_openfda_not_found(payload["error"]):
            return 0
        raise RuntimeError(f"OpenFDA FAERS query returned API error: {payload['error']}")
    meta = payload.get("meta", {}).get("results", {})
    if "total" not in meta:
        raise RuntimeError(f"OpenFDA FAERS response missing meta.results.total for query: {search_expr}")
    return int(meta["total"])


def query_openfda_snapshot_metadata() -> tuple[str, str]:
    """Query live OpenFDA meta.last_updated and latest receivedate."""
    p_meta = fetch_openfda_json(f"{OPENFDA_EVENT_URL}?limit=1", cache_dir=CACHE_DIR, min_sleep_s=0.26)
    last_updated = str(p_meta.get("meta", {}).get("last_updated", ""))
    p_latest = fetch_openfda_json(
        f"{OPENFDA_EVENT_URL}?sort=receivedate:desc&limit=1", cache_dir=CACHE_DIR, min_sleep_s=0.26
    )
    results = p_latest.get("results", [])
    max_recv_raw = str(results[0].get("receivedate", "")) if results else ""
    if not last_updated or len(max_recv_raw) != 8:
        raise RuntimeError(f"Failed to retrieve OpenFDA snapshot dates: last_updated={last_updated}, max_recv={max_recv_raw}")
    return last_updated, max_recv_raw


def compute_disproportionality(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Compute Woolf/Haldane-Anscombe ROR, PRR, WHO-UMC Bayesian IC/IC025, and exact Fisher p."""
    if min(a, b, c, d) < 0:
        raise ValueError(f"Invalid negative 2x2 cell encountered: a={a}, b={b}, c={c}, d={d}")

    ror, ror_lo, ror_hi = haldane_or_ci95(a, b, c, d)

    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if 0.0 in (aa, bb, cc, dd):
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    p1 = aa / (aa + bb)
    p0 = cc / (cc + dd)
    prr = p1 / p0
    se_prr = math.sqrt((1.0 / aa) - (1.0 / (aa + bb)) + (1.0 / cc) - (1.0 / (cc + dd)))
    prr_lo = math.exp(math.log(prr) - 1.959963984540054 * se_prr)
    prr_hi = math.exp(math.log(prr) + 1.959963984540054 * se_prr)

    n_tot = float(a + b + c + d)
    e_exp = ((a + b) * (a + c)) / n_tot if n_tot > 0 else 0.0
    ic = math.log2((a + 0.5) / (e_exp + 0.5))
    ic025 = ic - 3.3 * ((a + 0.5) ** -0.5) - 2.0 * ((a + 0.5) ** -1.5)

    fisher_p, neg_log10_p, p_display = exact_fisher_with_log10p(a, b, c, d)

    return {
        "ror": ror,
        "ror_lo": ror_lo,
        "ror_hi": ror_hi,
        "prr": prr,
        "prr_lo": prr_lo,
        "prr_hi": prr_hi,
        "ic": ic,
        "ic025": ic025,
        "fisher_p_raw": fisher_p,
        "neg_log10_p": neg_log10_p,
        "p_display": p_display,
    }


def apply_bh_fdr_full_precision(rows: list[dict[str, Any]], group_key: str) -> None:
    """Apply Benjamini-Hochberg FDR using FULL floating-point p-values prior to formatting."""
    groups: dict[str, list[int]] = {}
    for idx, row in enumerate(rows):
        groups.setdefault(str(row[group_key]), []).append(idx)

    for indices in groups.values():
        m = len(indices)
        # Sort by full-precision float p (tie-break by -neg_log10_p for exact ordering among underflowed rows)
        pvals = [(float(rows[i]["_fisher_p_raw"]), -float(rows[i]["neg_log10_p"]), i) for i in indices]
        pvals.sort(key=lambda x: (x[0], x[1]))
        qvals = [0.0] * m
        running_min = 1.0
        for rank in range(m, 0, -1):
            p = pvals[rank - 1][0]
            q = min(running_min, p * m / rank)
            running_min = q
            qvals[rank - 1] = q
        for (_, _, row_idx), q in zip(pvals, qvals):
            p_raw = float(rows[row_idx]["_fisher_p_raw"])
            rows[row_idx]["fisher_p"] = f"{p_raw:.6g}" if p_raw > 0.0 else "<1e-308"
            rows[row_idx]["fdr_q"] = f"{q:.6g}" if q > 0.0 else "<1e-308"
            rows[row_idx]["fdr_q_numeric"] = f"{q:.6e}" if q > 0.0 else "1e-308"

    for row in rows:
        row.pop("_fisher_p_raw", None)


def main() -> None:
    print("[Pillar 2] Querying live OpenFDA snapshot dates & global/indication denominators...")
    openfda_last_updated, max_recv_raw = query_openfda_snapshot_metadata()
    max_recv_iso = f"{max_recv_raw[:4]}-{max_recv_raw[4:6]}-{max_recv_raw[6:8]}"
    print(f"  OpenFDA meta.last_updated={openfda_last_updated} | max receivedate={max_recv_iso}")

    total_faers = query_faers_count("_exists_:safetyreportid")
    total_copd = query_faers_count(IND_COPD)
    total_asthma = query_faers_count(IND_ASTHMA)
    total_ad = query_faers_count(IND_AD)

    # 1. Cohort counts, live AD counts for all drugs, union-query audit, and post-approval COPD counts
    cohort_rows: list[dict[str, Any]] = [
        {
            "entity": "GLOBAL_FAERS_ALL",
            "drug_class": "Background Denominator",
            "openfda_last_updated": openfda_last_updated,
            "max_receivedate": max_recv_iso,
            "generic_only_all": total_faers,
            "union_all": total_faers,
            "reports_missed_by_generic_only": 0,
            "pct_missed_by_generic_only": 0.0,
            "copd_all_date_n": total_copd,
            "copd_post_approval_window": "All dates through " + max_recv_iso,
            "copd_post_approval_n": "",
            "copd_post_approval_serious_n": "",
            "copd_post_approval_serious_mace_n": "",
            "asthma_n": total_asthma,
            "atopic_dermatitis_n": total_ad,
        }
    ]
    mace_ep_q = dict((k, q) for k, _, _, q in ENDPOINTS)["mace_proxy_composite"]
    drug_counts: dict[str, dict[str, int]] = {}
    for dname, ddef in DRUG_DEFS.items():
        g_all = query_faers_count(ddef["generic_only"])
        u_all = query_faers_count(ddef["union"])
        if g_all > u_all:
            raise ValueError(f"Union count ({u_all}) smaller than generic_only count ({g_all}) for {dname}")
        u_copd = query_faers_count(f"{ddef['union']} AND {IND_COPD}")
        u_asth = query_faers_count(f"{ddef['union']} AND {IND_ASTHMA}")
        # Query live AD count for EVERY drug (zero unqueried fake 0s!)
        u_ad = query_faers_count(f"{ddef['union']} AND {IND_AD}")
        missed = u_all - g_all
        pct_missed = round(100.0 * missed / u_all, 2) if u_all > 0 else 0.0

        app_start = ddef["copd_approval_date"]
        if app_start:
            post_win = f"{app_start[:4]}-{app_start[4:6]}-{app_start[6:8]} to {max_recv_iso}"
            post_base_q = f"{ddef['union']} AND {IND_COPD} AND receivedate:[{app_start} TO {max_recv_raw}]"
            post_n: int | str = query_faers_count(post_base_q)
            post_ser_n: int | str = query_faers_count(f"{post_base_q} AND serious:1")
            post_ser_mace_n: int | str = query_faers_count(f"{post_base_q} AND serious:1 AND {mace_ep_q}")
        else:
            post_win = "NA"
            post_n = "NA"
            post_ser_n = "NA"
            post_ser_mace_n = "NA"

        drug_counts[dname] = {
            "all": u_all,
            "copd": u_copd,
            "asthma": u_asth,
            "ad": u_ad,
        }
        cohort_rows.append({
            "entity": dname,
            "drug_class": ddef["class"],
            "openfda_last_updated": openfda_last_updated,
            "max_receivedate": max_recv_iso,
            "generic_only_all": g_all,
            "union_all": u_all,
            "reports_missed_by_generic_only": missed,
            "pct_missed_by_generic_only": pct_missed,
            "copd_all_date_n": u_copd,
            "copd_post_approval_window": post_win,
            "copd_post_approval_n": post_n,
            "copd_post_approval_serious_n": post_ser_n,
            "copd_post_approval_serious_mace_n": post_ser_mace_n,
            "asthma_n": u_asth,
            "atopic_dermatitis_n": u_ad,
        })
        print(
            f"  {dname:<20}: union={u_all:>7} (missed={pct_missed:5.1f}%) | "
            f"COPD={u_copd:>6} (post-app={post_n}) | Asthma={u_asth:>6} | AD={u_ad:>6}"
        )

    # Background endpoint totals for each stratum
    print("[Pillar 2] Querying background event totals across Global, COPD, Asthma, and Atopic Dermatitis...")
    bg_counts: dict[tuple[str, str], int] = {}
    for ep_key, _, _, ep_q in ENDPOINTS:
        bg_counts[("global", ep_key)] = query_faers_count(ep_q)
        bg_counts[("copd", ep_key)] = query_faers_count(f"{IND_COPD} AND {ep_q}")
        bg_counts[("asthma", ep_key)] = query_faers_count(f"{IND_ASTHMA} AND {ep_q}")
        bg_counts[("ad", ep_key)] = query_faers_count(f"{IND_AD} AND {ep_q}")

    results_rows: list[dict[str, Any]] = []

    def add_result(
        stratum: str,
        comparison_type: str,
        target_label: str,
        comparator_label: str,
        ep_key: str,
        ep_label: str,
        ep_domain: str,
        a: int,
        n_target: int,
        c: int,
        n_comp: int,
    ) -> None:
        if a > n_target:
            raise ValueError(f"Inconsistent target count: a={a} > n_target={n_target} ({stratum} {target_label} {ep_key})")
        if c > n_comp:
            raise ValueError(f"Inconsistent comparator count: c={c} > n_comp={n_comp} ({stratum} {comparator_label} {ep_key})")
        b = n_target - a
        d = n_comp - c
        res = compute_disproportionality(a, b, c, d)
        results_rows.append({
            "stratum": stratum,
            "comparison_type": comparison_type,
            "fdr_family": f"{stratum}__{comparison_type}",
            "target_arm": target_label,
            "comparator_arm": comparator_label,
            "endpoint": ep_key,
            "endpoint_label": ep_label,
            "domain": ep_domain,
            "a_target_events": a,
            "n_target": n_target,
            "target_rate_pct": round(100.0 * a / n_target, 3) if n_target > 0 else 0.0,
            "c_comp_events": c,
            "n_comp": n_comp,
            "comp_rate_pct": round(100.0 * c / n_comp, 3) if n_comp > 0 else 0.0,
            "ror": round(res["ror"], 4),
            "ror_ci_lo": round(res["ror_lo"], 4),
            "ror_ci_hi": round(res["ror_hi"], 4),
            "prr": round(res["prr"], 4),
            "prr_ci_lo": round(res["prr_lo"], 4),
            "prr_ci_hi": round(res["prr_hi"], 4),
            "ic": round(res["ic"], 4),
            "ic025": round(res["ic025"], 4),
            "fisher_p": "",
            "p_display": res["p_display"],
            "neg_log10_p": round(res["neg_log10_p"], 2),
            "fdr_q": "",
            "fdr_q_numeric": "",
            "_fisher_p_raw": res["fisher_p_raw"],
        })

    # 2. Stratum A: COPD-Restricted vs Rest-of-COPD FAERS Background (all 9 drugs)
    print("[Pillar 2] Running Stratum A: COPD-Restricted vs Rest-of-COPD background (9 drugs x 15 endpoints)...")
    for dname, ddef in DRUG_DEFS.items():
        n_t = drug_counts[dname]["copd"]
        if n_t > total_copd:
            raise ValueError(f"{dname} COPD count {n_t} > total_copd {total_copd}")
        n_c = total_copd - n_t
        for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
            a = query_faers_count(f"{ddef['union']} AND {IND_COPD} AND {ep_q}")
            if a > bg_counts[("copd", ep_key)]:
                raise ValueError(f"COPD {dname} {ep_key}: a={a} > bg={bg_counts[('copd', ep_key)]}")
            c = bg_counts[("copd", ep_key)] - a
            add_result("COPD", "vs_indication_background", dname, "Rest_of_COPD_FAERS", ep_key, ep_label, ep_dom, a, n_t, c, n_c)

    # 3. Stratum B: Strictly Disjoint Head-to-Head Comparisons within COPD (All Reports)
    print("[Pillar 2] Running Stratum B: Strictly Disjoint COPD Head-to-Head Comparisons (All Reports)...")
    copd_pairs = [
        ("Dupilumab", "Mepolizumab"),
        ("Dupilumab", "Benralizumab"),
        ("Dupilumab", "Omalizumab"),
        ("Dupilumab", "Trelegy_FF_UMEC_VI"),
        ("Dupilumab", "Tiotropium"),
        ("Mepolizumab", "Trelegy_FF_UMEC_VI"),
        ("Mepolizumab", "Omalizumab"),
    ]
    for d1, d2 in copd_pairs:
        q1 = f"{DRUG_DEFS[d1]['union']} AND {IND_COPD} NOT {DRUG_DEFS[d2]['union']}"
        q2 = f"{DRUG_DEFS[d2]['union']} AND {IND_COPD} NOT {DRUG_DEFS[d1]['union']}"
        n1 = query_faers_count(q1)
        n2 = query_faers_count(q2)
        for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
            a = query_faers_count(f"({q1}) AND {ep_q}")
            c = query_faers_count(f"({q2}) AND {ep_q}")
            add_result("COPD", "disjoint_head_to_head", f"{d1}_excl_{d2}", f"{d2}_excl_{d1}", ep_key, ep_label, ep_dom, a, n1, c, n2)

    # 3b. Stratum B2: Strictly Disjoint Head-to-Head Comparisons within COPD Restricted to serious:1
    print("[Pillar 2] Running Stratum B2: Strictly Disjoint COPD Head-to-Head Restricted to serious:1...")
    non_ser_eps = [ep for ep in ENDPOINTS if ep[0] != "serious_outcome"]
    copd_serious_pairs = list(copd_pairs)
    for d1, d2 in copd_serious_pairs:
        q1 = f"{DRUG_DEFS[d1]['union']} AND {IND_COPD} AND serious:1 NOT {DRUG_DEFS[d2]['union']}"
        q2 = f"{DRUG_DEFS[d2]['union']} AND {IND_COPD} AND serious:1 NOT {DRUG_DEFS[d1]['union']}"
        n1 = query_faers_count(q1)
        n2 = query_faers_count(q2)
        for ep_key, ep_label, ep_dom, ep_q in non_ser_eps:
            a = query_faers_count(f"({q1}) AND {ep_q}")
            c = query_faers_count(f"({q2}) AND {ep_q}")
            add_result(
                "COPD_Serious_Only",
                "disjoint_head_to_head_serious",
                f"{d1}_excl_{d2}",
                f"{d2}_excl_{d1}",
                ep_key,
                ep_label,
                ep_dom,
                a,
                n1,
                c,
                n2,
            )

    # 4. Stratum C: Asthma-Restricted vs Rest-of-Asthma FAERS + Disjoint Head-to-Head
    print("[Pillar 2] Running Stratum C: Asthma-Restricted Surveillance (5 biologics + 4 disjoint pairs)...")
    biologics = ["Dupilumab", "Mepolizumab", "Benralizumab", "Tezepelumab", "Omalizumab"]
    for dname in biologics:
        n_t = drug_counts[dname]["asthma"]
        if n_t > total_asthma:
            raise ValueError(f"{dname} Asthma count {n_t} > total_asthma {total_asthma}")
        n_c = total_asthma - n_t
        for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
            a = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {IND_ASTHMA} AND {ep_q}")
            if a > bg_counts[("asthma", ep_key)]:
                raise ValueError(f"Asthma {dname} {ep_key}: a={a} > bg={bg_counts[('asthma', ep_key)]}")
            c = bg_counts[("asthma", ep_key)] - a
            add_result("Asthma", "vs_indication_background", dname, "Rest_of_Asthma_FAERS", ep_key, ep_label, ep_dom, a, n_t, c, n_c)

    asthma_pairs = [
        ("Dupilumab", "Mepolizumab"),
        ("Dupilumab", "Benralizumab"),
        ("Dupilumab", "Omalizumab"),
        ("Benralizumab", "Mepolizumab"),
    ]
    for d1, d2 in asthma_pairs:
        q1 = f"{DRUG_DEFS[d1]['union']} AND {IND_ASTHMA} NOT {DRUG_DEFS[d2]['union']}"
        q2 = f"{DRUG_DEFS[d2]['union']} AND {IND_ASTHMA} NOT {DRUG_DEFS[d1]['union']}"
        n1 = query_faers_count(q1)
        n2 = query_faers_count(q2)
        for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
            a = query_faers_count(f"({q1}) AND {ep_q}")
            c = query_faers_count(f"({q2}) AND {ep_q}")
            add_result("Asthma", "disjoint_head_to_head", f"{d1}_excl_{d2}", f"{d2}_excl_{d1}", ep_key, ep_label, ep_dom, a, n1, c, n2)

    # 5. Stratum D: Non-Airway Atopic Dermatitis Control (All Reports + serious:1-Restricted)
    print("[Pillar 2] Running Stratum D: Atopic Dermatitis Non-Airway Control (All Reports & serious:1)...")
    n_dupi_ad = drug_counts["Dupilumab"]["ad"]
    if n_dupi_ad > total_ad:
        raise ValueError(f"Dupilumab AD count {n_dupi_ad} > total_ad {total_ad}")
    n_rest_ad = total_ad - n_dupi_ad
    for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
        a = query_faers_count(f"{DRUG_DEFS['Dupilumab']['union']} AND {IND_AD} AND {ep_q}")
        if a > bg_counts[("ad", ep_key)]:
            raise ValueError(f"AD Dupilumab {ep_key}: a={a} > bg={bg_counts[('ad', ep_key)]}")
        c = bg_counts[("ad", ep_key)] - a
        add_result("Atopic_Dermatitis", "vs_indication_background", "Dupilumab", "Rest_of_AD_FAERS", ep_key, ep_label, ep_dom, a, n_dupi_ad, c, n_rest_ad)

    # Disjoint Dupilumab COPD (NOT AD) vs Dupilumab AD (NOT COPD) — All Reports
    q_d_copd_only = f"{DRUG_DEFS['Dupilumab']['union']} AND {IND_COPD} NOT {IND_AD}"
    q_d_ad_only = f"{DRUG_DEFS['Dupilumab']['union']} AND {IND_AD} NOT {IND_COPD}"
    n_dc = query_faers_count(q_d_copd_only)
    n_da = query_faers_count(q_d_ad_only)
    for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
        a = query_faers_count(f"({q_d_copd_only}) AND {ep_q}")
        c = query_faers_count(f"({q_d_ad_only}) AND {ep_q}")
        add_result("Cross_Indication", "disjoint_indication_shift", "Dupilumab_COPD_only", "Dupilumab_AD_only", ep_key, ep_label, ep_dom, a, n_dc, c, n_da)

    # Disjoint Dupilumab COPD (NOT AD) vs Dupilumab AD (NOT COPD) — Restricted to serious:1
    q_d_copd_ser = f"{DRUG_DEFS['Dupilumab']['union']} AND {IND_COPD} AND serious:1 NOT {IND_AD}"
    q_d_ad_ser = f"{DRUG_DEFS['Dupilumab']['union']} AND {IND_AD} AND serious:1 NOT {IND_COPD}"
    n_dc_ser = query_faers_count(q_d_copd_ser)
    n_da_ser = query_faers_count(q_d_ad_ser)
    for ep_key, ep_label, ep_dom, ep_q in non_ser_eps:
        a = query_faers_count(f"({q_d_copd_ser}) AND {ep_q}")
        c = query_faers_count(f"({q_d_ad_ser}) AND {ep_q}")
        add_result(
            "Cross_Indication_Serious_Only",
            "disjoint_indication_shift_serious",
            "Dupilumab_COPD_only_serious",
            "Dupilumab_AD_only_serious",
            ep_key,
            ep_label,
            ep_dom,
            a,
            n_dc_ser,
            c,
            n_da_ser,
        )

    # 6. Stratum E: Global All-Indications vs Global FAERS Background (5 biologics)
    print("[Pillar 2] Running Stratum E: Global All-Indications Surveillance (5 biologics)...")
    for dname in biologics:
        n_t = drug_counts[dname]["all"]
        if n_t > total_faers:
            raise ValueError(f"{dname} Global count {n_t} > total_faers {total_faers}")
        n_c = total_faers - n_t
        for ep_key, ep_label, ep_dom, ep_q in ENDPOINTS:
            a = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {ep_q}")
            if a > bg_counts[("global", ep_key)]:
                raise ValueError(f"Global {dname} {ep_key}: a={a} > bg={bg_counts[('global', ep_key)]}")
            c = bg_counts[("global", ep_key)] - a
            add_result("Global_All_Indications", "vs_global_background", dname, "Rest_of_Global_FAERS", ep_key, ep_label, ep_dom, a, n_t, c, n_c)

    # 6b. Stratum F: Serious-Report-Restricted Background Sensitivity (serious:1)
    print("[Pillar 2] Running Stratum F: Serious-Report-Restricted Background Sensitivity (serious:1)...")
    sens_eps = [ep for ep in ENDPOINTS if ep[0] in {"mace_proxy_composite", "heart_failure", "atrial_fibrillation", "vte_composite", "eosinophilia_hes", "arthritis_arthralgia", "fatal_outcome"}]
    for s_name, ind_expr, dlist in [
        ("COPD_Serious_Only", f"{IND_COPD} AND serious:1", biologics + ["Trelegy_FF_UMEC_VI", "Roflumilast"]),
        ("Asthma_Serious_Only", f"{IND_ASTHMA} AND serious:1", biologics),
    ]:
        tot_s = query_faers_count(ind_expr)
        bg_s = {ep_k: query_faers_count(f"({ind_expr}) AND {ep_q}") for ep_k, _, _, ep_q in sens_eps}
        for dname in dlist:
            n_t = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {ind_expr}")
            if n_t > tot_s:
                raise ValueError(f"{s_name} {dname}: n_t={n_t} > tot_s={tot_s}")
            n_c = tot_s - n_t
            for ep_key, ep_label, ep_dom, ep_q in sens_eps:
                a = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {ind_expr} AND {ep_q}")
                if a > bg_s[ep_key]:
                    raise ValueError(f"{s_name} {dname} {ep_key}: a={a} > bg={bg_s[ep_key]}")
                c = bg_s[ep_key] - a
                add_result(s_name, "serious_restricted_sensitivity", dname, f"Rest_of_{s_name}", ep_key, ep_label, ep_dom, a, n_t, c, n_c)

    # Apply Benjamini-Hochberg FDR with full float precision within each stratum/comparison family
    apply_bh_fdr_full_precision(results_rows, "fdr_family")

    # 7. Annual COPD Reporting Velocity (2020-2026) + Like-Period Jan-Sep 2025 vs Jan-Sep 2026
    print("[Pillar 2] Computing Annual COPD Reporting Velocity (2020-2026) & Like-Period (Jan-Sep 2025 vs 2026)...")
    mace_q = ENDPOINTS[0][3]
    vel_rows: list[dict[str, Any]] = []

    periods: list[tuple[str, str, str, str, str]] = [
        ("2020", "annual_calendar", "Full Year (Jan-Dec 2020)", "20200101", "20201231"),
        ("2021", "annual_calendar", "Full Year (Jan-Dec 2021)", "20210101", "20211231"),
        ("2022", "annual_calendar", "Full Year (Jan-Dec 2022)", "20220101", "20221231"),
        ("2023", "annual_calendar", "Full Year (Jan-Dec 2023)", "20230101", "20231231"),
        ("2024", "annual_calendar", "Full Year (Jan-Dec 2024)", "20240101", "20241231"),
        ("2025", "annual_calendar", "Full Year (Jan-Dec 2025)", "20250101", "20251231"),
        ("2026", "annual_partial_9mo", f"Partial Year (Jan-Sep 2026, through {max_recv_iso})", "20260101", max_recv_raw),
        ("2025_Jan_Sep", "like_period_9mo", "Matched 9-Month Window (Jan-Sep 2025)", "20250101", "20250930"),
        ("2026_Jan_Sep", "like_period_9mo", f"Matched 9-Month Window (Jan-Sep 2026, through {max_recv_iso})", "20260101", max_recv_raw),
    ]
    for yr_key, ptype, plabel, d_start, d_end in periods:
        date_q = f"receivedate:[{d_start} TO {d_end}]"
        yr_copd_tot = query_faers_count(f"{IND_COPD} AND {date_q}")
        for dname in biologics:
            n_yr = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {IND_COPD} AND {date_q}")
            mace_yr = query_faers_count(f"{DRUG_DEFS[dname]['union']} AND {IND_COPD} AND {date_q} AND {mace_q}") if n_yr > 0 else 0
            vel_rows.append({
                "year": yr_key,
                "period_type": ptype,
                "period_label": plabel,
                "openfda_last_updated": openfda_last_updated,
                "max_receivedate": max_recv_iso,
                "drug": dname,
                "copd_reports": n_yr,
                "copd_mace_proxy_reports": mace_yr,
                "mace_share_pct": round(100.0 * mace_yr / n_yr, 3) if n_yr > 0 else 0.0,
                "all_copd_faers_period": yr_copd_tot,
                "biologic_share_of_copd_faers_pct": round(100.0 * n_yr / yr_copd_tot, 3) if yr_copd_tot > 0 else 0.0,
            })

    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        if not rows:
            raise RuntimeError(f"Refusing to write empty CSV: {path}")
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "faers_cohort_counts.csv", cohort_rows)
    write_csv(ROOT / "faers_disproportionality_results.csv", results_rows)
    write_csv(ROOT / "faers_temporal_velocity.csv", vel_rows)

    print(f"[Pillar 2] DONE! Wrote {len(cohort_rows)} cohort rows, {len(results_rows)} disproportionality rows, {len(vel_rows)} temporal velocity rows.")
    print("\n--- KEY SERIOUS:1 CROSS-INDICATION & DISJOINT HEAD-TO-HEAD HIGHLIGHTS ---")
    for r in results_rows:
        if r["stratum"] in {"Cross_Indication_Serious_Only", "COPD_Serious_Only"} and r["comparison_type"] in {"disjoint_indication_shift_serious", "disjoint_head_to_head_serious"}:
            if r["endpoint"] in {"mace_proxy_composite", "heart_failure", "atrial_fibrillation", "vte_composite", "eosinophilia_hes", "arthritis_arthralgia", "ocular_surface", "fatal_outcome"}:
                print(
                    f"  [{r['comparison_type']}] {r['target_arm']} vs {r['comparator_arm']} | {r['endpoint']}: "
                    f"{r['a_target_events']}/{r['n_target']} ({r['target_rate_pct']}%) vs "
                    f"{r['c_comp_events']}/{r['n_comp']} ({r['comp_rate_pct']}%) | "
                    f"ROR={r['ror']} ({r['ror_ci_lo']}-{r['ror_ci_hi']}), p={r['p_display']}, q={r['fdr_q']}"
                )


if __name__ == "__main__":
    main()
