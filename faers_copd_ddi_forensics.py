#!/usr/bin/env python3
"""Pillar 3: Exact Two-Sided Fisher Drug-Drug Interaction (DDI) & Co-Medication Forensics.

Within COPD-restricted AND Asthma-restricted OpenFDA FAERS reports for Dupilumab,
Mepolizumab, and Omalizumab (cardiovascular label benchmark), compares strictly disjoint
co-medication exposure arms:
    (Biologic + Co-Drug in Indication)  vs  (Biologic WITHOUT Co-Drug in Same Indication)
across BOTH:
  - `all_reports`: All matching reports in the indication
  - `serious_only`: Reports restricted to `serious:1` (neutralizing non-serious reporting
    completeness differences between reports with and without co-medication listings)

Evaluates 5 clinically relevant COPD/airway co-medication classes:
  1. Systemic Corticosteroids (Prednisone OR Methylprednisolone OR Prednisolone)
  2. Azithromycin (chronic COPD macrolide)
  3. Antithrombotics / Antiplatelets (Aspirin OR Clopidogrel OR Apixaban OR Warfarin — baseline CV/VTE probe)
  4. Inhaled_LAMA_LABA_Background (Tiotropium OR Umeclidinium OR Formoterol + Spiriva/Trelegy/Breztri/Symbicort)
  5. Roflumilast (COPD PDE4 inhibitor; COPD-restricted arm)

Computes exact two-sided Fisher p-values (full float precision prior to BH-FDR, plus
exact hypergeometric -log10(p) underflow bounds), indication-and-stratum-stratified
Benjamini-Hochberg FDR q-values, and Woolf/Haldane-Anscombe Odds Ratios with 95% CIs.

Output (root directory):
  - faers_copd_ddi_results.csv
"""

from __future__ import annotations

import csv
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

BIOLOGICS: dict[str, str] = {
    "Dupilumab": '(patient.drug.openfda.generic_name:"DUPILUMAB" OR patient.drug.medicinalproduct:"DUPIXENT" OR patient.drug.medicinalproduct:"DUPILUMAB")',
    "Mepolizumab": '(patient.drug.openfda.generic_name:"MEPOLIZUMAB" OR patient.drug.medicinalproduct:"NUCALA" OR patient.drug.medicinalproduct:"MEPOLIZUMAB")',
    "Omalizumab": '(patient.drug.openfda.generic_name:"OMALIZUMAB" OR patient.drug.medicinalproduct:"XOLAIR" OR patient.drug.medicinalproduct:"OMALIZUMAB")',
}

INDICATIONS: dict[str, str] = {
    "COPD": 'patient.drug.drugindication:"CHRONIC OBSTRUCTIVE PULMONARY DISEASE"',
    "Asthma": 'patient.drug.drugindication:"ASTHMA"',
}

SEVERITY_STRATA: list[tuple[str, str]] = [
    ("all_reports", ""),
    ("serious_only", "serious:1"),
]

COMEDS: dict[str, dict[str, Any]] = {
    "Systemic_Corticosteroids": {
        "label": "Systemic Corticosteroids (Prednisone/Methylprednisolone/Prednisolone)",
        "query": '(patient.drug.openfda.generic_name:"PREDNISONE" OR patient.drug.openfda.generic_name:"METHYLPREDNISOLONE" OR patient.drug.openfda.generic_name:"PREDNISOLONE" OR patient.drug.medicinalproduct:"PREDNISONE" OR patient.drug.medicinalproduct:"METHYLPREDNISOLONE" OR patient.drug.medicinalproduct:"PREDNISOLONE")',
        "endpoints": ["mace_proxy", "heart_failure", "egpa", "eosinophilia_hes", "adrenal_insufficiency", "fatal_outcome"],
        "indications": ["COPD", "Asthma"],
        "mechanism_hypothesis": "Steroid-tapering eosinophilic/EGPA unmasking, adrenal withdrawal, and exacerbation severity",
    },
    "Azithromycin": {
        "label": "Azithromycin (Chronic COPD Macrolide)",
        "query": '(patient.drug.openfda.generic_name:"AZITHROMYCIN" OR patient.drug.medicinalproduct:"AZITHROMYCIN" OR patient.drug.medicinalproduct:"ZITHROMAX")',
        "endpoints": ["atrial_fibrillation", "cardiac_arrest", "mace_proxy", "fatal_outcome"],
        "indications": ["COPD", "Asthma"],
        "mechanism_hypothesis": "Frequent-exacerbator / acute-pneumonia severity confounding and macrolide arrhythmic vulnerability",
    },
    "Antithrombotics_Antiplatelets": {
        "label": "Antithrombotics / Antiplatelets (Aspirin/Clopidogrel/Apixaban/Warfarin)",
        "query": '(patient.drug.openfda.generic_name:"ASPIRIN" OR patient.drug.openfda.generic_name:"CLOPIDOGREL" OR patient.drug.openfda.generic_name:"APIXABAN" OR patient.drug.openfda.generic_name:"WARFARIN" OR patient.drug.medicinalproduct:"ASPIRIN" OR patient.drug.medicinalproduct:"ELIQUIS" OR patient.drug.medicinalproduct:"PLAVIX" OR patient.drug.medicinalproduct:"WARFARIN")',
        "endpoints": ["mace_proxy", "stroke", "mi", "pulmonary_embolism", "fatal_outcome"],
        "indications": ["COPD", "Asthma"],
        "mechanism_hypothesis": "Baseline atherosclerotic/thromboembolic morbidity channeling and post-event anticoagulation (positive control)",
    },
    "Inhaled_LAMA_LABA_Background": {
        "label": "Inhaled LAMA/LABA Background (Tiotropium/Umeclidinium/Formoterol)",
        "query": '(patient.drug.openfda.generic_name:"TIOTROPIUM" OR patient.drug.openfda.generic_name:"TIOTROPIUM BROMIDE" OR patient.drug.openfda.generic_name:"UMECLIDINIUM" OR patient.drug.openfda.generic_name:"FORMOTEROL" OR patient.drug.medicinalproduct:"SPIRIVA" OR patient.drug.medicinalproduct:"TRELEGY" OR patient.drug.medicinalproduct:"BREZTRI" OR patient.drug.medicinalproduct:"SYMBICORT")',
        "endpoints": ["mace_proxy", "atrial_fibrillation", "heart_failure", "fatal_outcome"],
        "indications": ["COPD", "Asthma"],
        "mechanism_hypothesis": "Bronchodilator/inhaled maintenance background & severe airway comorbidity",
    },
    "Roflumilast": {
        "label": "Roflumilast (COPD PDE4 Inhibitor)",
        "query": '(patient.drug.openfda.generic_name:"ROFLUMILAST" OR patient.drug.medicinalproduct:"DALIRESP" OR patient.drug.medicinalproduct:"DAXAS" OR patient.drug.medicinalproduct:"ROFLUMILAST")',
        "endpoints": ["atrial_fibrillation", "mace_proxy", "fatal_outcome"],
        "indications": ["COPD"],
        "mechanism_hypothesis": "Severe chronic bronchitis phenotype & PDE4 sympathetic/arrhythmic susceptibility",
    },
}


def pt_expr(terms: list[str]) -> str:
    joined = " OR ".join(f'patient.reaction.reactionmeddrapt:"{t}"' for t in terms)
    return f"({joined})" if len(terms) > 1 else joined


ENDPOINT_MAP: dict[str, tuple[str, str]] = {
    "mace_proxy": (
        "MACE-Proxy Composite (MI/Stroke/Cardiac Arrest)",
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
    "mi": (
        "Myocardial Infarction",
        pt_expr(["MYOCARDIAL INFARCTION", "ACUTE MYOCARDIAL INFARCTION"]),
    ),
    "stroke": (
        "Stroke (CVA / Ischemic / Hemorrhagic)",
        pt_expr(["CEREBROVASCULAR ACCIDENT", "ISCHAEMIC STROKE", "CEREBRAL INFARCTION", "HAEMORRHAGIC STROKE"]),
    ),
    "cardiac_arrest": (
        "Cardiac Arrest",
        pt_expr(["CARDIAC ARREST", "CARDIO-RESPIRATORY ARREST"]),
    ),
    "heart_failure": (
        "Heart Failure",
        pt_expr(["CARDIAC FAILURE", "CARDIAC FAILURE CONGESTIVE", "CARDIAC FAILURE ACUTE"]),
    ),
    "atrial_fibrillation": (
        "Atrial Fibrillation",
        pt_expr(["ATRIAL FIBRILLATION"]),
    ),
    "pulmonary_embolism": (
        "Pulmonary Embolism",
        pt_expr(["PULMONARY EMBOLISM"]),
    ),
    "egpa": (
        "EGPA (Eosinophilic Granulomatosis with Polyangiitis)",
        pt_expr(["EOSINOPHILIC GRANULOMATOSIS WITH POLYANGIITIS"]),
    ),
    "eosinophilia_hes": (
        "Eosinophilia / Hypereosinophilic Syndrome",
        pt_expr(["EOSINOPHILIA", "HYPEREOSINOPHILIC SYNDROME", "EOSINOPHIL COUNT INCREASED"]),
    ),
    "adrenal_insufficiency": (
        "Adrenal Insufficiency / Crisis",
        pt_expr(["ADRENAL INSUFFICIENCY", "ADRENAL CRISIS"]),
    ),
    "fatal_outcome": (
        "Fatal Outcome (seriousnessdeath=1)",
        "seriousnessdeath:1",
    ),
}


def query_faers_count(search_expr: str) -> int:
    """Query exact FAERS count with strict validated NOT_FOUND ('No matches found') -> 0 vs RuntimeError."""
    encoded = urllib.parse.quote(search_expr, safe=':+()"[]')
    url = f"{OPENFDA_EVENT_URL}?search={encoded}&limit=1"
    payload = fetch_openfda_json(url, cache_dir=CACHE_DIR, min_sleep_s=0.26)
    if payload.get("_openfda_not_found"):
        return 0
    if "error" in payload:
        if is_validated_openfda_not_found(payload["error"]):
            return 0
        raise RuntimeError(f"OpenFDA FAERS API error: {payload['error']}")
    meta = payload.get("meta", {}).get("results", {})
    if "total" not in meta:
        raise RuntimeError(f"OpenFDA payload missing meta.results.total: {search_expr}")
    return int(meta["total"])


def apply_bh_fdr_full_precision(rows: list[dict[str, Any]], group_key: str) -> None:
    """Benjamini-Hochberg FDR using FULL floating-point Fisher p-values prior to formatting."""
    groups: dict[str, list[int]] = {}
    for idx, row in enumerate(rows):
        groups.setdefault(str(row[group_key]), []).append(idx)
    for indices in groups.values():
        m = len(indices)
        pvals = sorted(
            ((float(rows[i]["_fisher_p_raw"]), -float(rows[i]["neg_log10_p"]), i) for i in indices),
            key=lambda x: (x[0], x[1]),
        )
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
    rows: list[dict[str, Any]] = []

    for sev_name, sev_filter in SEVERITY_STRATA:
        print(f"\n[Pillar 3] === Severity Stratum: {sev_name} ===")
        for ind_name, ind_q in INDICATIONS.items():
            for bio_name, bio_q in BIOLOGICS.items():
                base_q = f"{bio_q} AND {ind_q}" + (f" AND {sev_filter}" if sev_filter else "")
                n_base = query_faers_count(base_q)
                print(f"[Pillar 3] {sev_name} | {ind_name} | {bio_name} (N={n_base})")

                for cm_key, cm_cfg in COMEDS.items():
                    if ind_name not in cm_cfg["indications"]:
                        continue
                    cm_q = cm_cfg["query"]
                    q_with = f"({base_q}) AND {cm_q}"
                    q_without = f"({base_q}) NOT {cm_q}"
                    n_with = query_faers_count(q_with)
                    n_without = query_faers_count(q_without)
                    if n_with + n_without != n_base:
                        raise ValueError(
                            f"Disjoint partition mismatch for {sev_name}/{ind_name}/{bio_name}/{cm_key}: "
                            f"{n_with} + {n_without} != {n_base}"
                        )

                    for ep_key in cm_cfg["endpoints"]:
                        ep_label, ep_q = ENDPOINT_MAP[ep_key]
                        a = query_faers_count(f"({q_with}) AND {ep_q}") if n_with > 0 else 0
                        c = query_faers_count(f"({q_without}) AND {ep_q}") if n_without > 0 else 0
                        if a > n_with:
                            raise ValueError(f"Inconsistent count a={a} > n_with={n_with} ({bio_name} {cm_key} {ep_key})")
                        if c > n_without:
                            raise ValueError(f"Inconsistent count c={c} > n_without={n_without} ({bio_name} {cm_key} {ep_key})")
                        b = n_with - a
                        d = n_without - c

                        or_val, ci_lo, ci_hi = haldane_or_ci95(a, b, c, d)
                        fisher_p, neg_log10_p, p_display = exact_fisher_with_log10p(a, b, c, d)

                        rows.append({
                            "severity_stratum": sev_name,
                            "fdr_family": f"{ind_name}__{sev_name}",
                            "indication": ind_name,
                            "biologic": bio_name,
                            "comed_class": cm_key,
                            "comed_label": cm_cfg["label"],
                            "endpoint": ep_key,
                            "endpoint_label": ep_label,
                            "a_with_comed_events": a,
                            "n_with_comed": n_with,
                            "rate_with_comed_pct": round(100.0 * a / n_with, 3) if n_with > 0 else 0.0,
                            "c_without_comed_events": c,
                            "n_without_comed": n_without,
                            "rate_without_comed_pct": round(100.0 * c / n_without, 3) if n_without > 0 else 0.0,
                            "or_haldane": round(or_val, 4),
                            "or_ci_lo": round(ci_lo, 4),
                            "or_ci_hi": round(ci_hi, 4),
                            "fisher_p": "",
                            "p_display": p_display,
                            "neg_log10_p": round(neg_log10_p, 2),
                            "fdr_q": "",
                            "fdr_q_numeric": "",
                            "mechanism_hypothesis": cm_cfg["mechanism_hypothesis"],
                            "_fisher_p_raw": fisher_p,
                        })

    apply_bh_fdr_full_precision(rows, "fdr_family")

    out_path = ROOT / "faers_copd_ddi_results.csv"
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"[Pillar 3] DONE! Wrote {len(rows)} exact Fisher DDI rows (all_reports + serious_only) to {out_path.name}")
    print("\n--- KEY SERIOUS_ONLY vs ALL_REPORTS DDI COMPARISON (q < 0.05 in either stratum) ---")
    by_key = {(r["severity_stratum"], r["indication"], r["biologic"], r["comed_class"], r["endpoint"]): r for r in rows}
    for r in rows:
        if r["severity_stratum"] == "all_reports" and float(r["fdr_q_numeric"]) < 0.05 and r["a_with_comed_events"] >= 3:
            rs = by_key[("serious_only", r["indication"], r["biologic"], r["comed_class"], r["endpoint"])]
            print(
                f"  [{r['indication']}] {r['biologic']} + {r['comed_class']} -> {r['endpoint']}: "
                f"ALL OR={r['or_haldane']} ({r['or_ci_lo']}-{r['or_ci_hi']}, n={r['a_with_comed_events']}, q={r['fdr_q']}) || "
                f"SERIOUS OR={rs['or_haldane']} ({rs['or_ci_lo']}-{rs['or_ci_hi']}, n={rs['a_with_comed_events']}/{rs['n_with_comed']}, q={rs['fdr_q']})"
            )


if __name__ == "__main__":
    main()
