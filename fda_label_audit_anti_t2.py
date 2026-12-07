#!/usr/bin/env python3
"""Pillar 4: Live 2025-2026 OpenFDA US Prescribing Information (USPI) & Regulatory Gap Audit.

Queries live OpenFDA Drug Labeling API (https://api.fda.gov/drug/label.json) for:
  - Dupixent (dupilumab)
  - Nucala (mepolizumab)
  - Fasenra (benralizumab)
  - Tezspire (tezepelumab-ekko)
  - Xolair (omalizumab)
  - Trelegy Ellipta (fluticasone furoate / umeclidinium / vilanterol)
  - Daliresp (roflumilast)

100% dynamically parsed from live OpenFDA SPL JSON (zero hardcoded brand-specific
disclosure constants). Extracts SPL set_id, SPL version, effective_time, OpenFDA
label snapshot date, approved COPD indication language, Boxed Warning, Section 5
cardiovascular/eosinophilic/corticosteroid-reduction warnings, general cardiovascular
or blood-pressure mentions (e.g. hypotension/hypertension), structured clinical trial
MACE/CV blocks, and COPD-specific MACE disclosure status.

Output (root directory):
  - fda_label_audit_anti_t2.csv
"""

from __future__ import annotations

import csv
import re
import urllib.parse
from pathlib import Path
from typing import Any

from openfda_client import fetch_openfda_json

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "openfda_labels"
LABEL_URL = "https://api.fda.gov/drug/label.json"

TARGETS: list[dict[str, str]] = [
    {"drug": "Dupilumab", "brand": "DUPIXENT", "class": "IL-4Ra Biologic", "query": '(openfda.brand_name:"DUPIXENT" OR indications_and_usage:"DUPIXENT")'},
    {"drug": "Mepolizumab", "brand": "NUCALA", "class": "IL-5 Biologic", "query": '(openfda.brand_name:"NUCALA" OR indications_and_usage:"NUCALA")'},
    {"drug": "Benralizumab", "brand": "FASENRA", "class": "IL-5Ra Biologic", "query": '(openfda.brand_name:"FASENRA" OR indications_and_usage:"FASENRA")'},
    {"drug": "Tezepelumab", "brand": "TEZSPIRE", "class": "TSLP Biologic", "query": '(openfda.brand_name:"TEZSPIRE" OR indications_and_usage:"TEZSPIRE")'},
    {"drug": "Omalizumab", "brand": "XOLAIR", "class": "IgE Biologic (CV Benchmark)", "query": '(openfda.brand_name:"XOLAIR" OR indications_and_usage:"XOLAIR")'},
    {"drug": "Fluticasone/Umeclidinium/Vilanterol", "brand": "TRELEGY ELLIPTA", "class": "COPD Triple Inhaled", "query": '(openfda.brand_name:"TRELEGY ELLIPTA" OR indications_and_usage:"TRELEGY ELLIPTA")'},
    {"drug": "Roflumilast", "brand": "DALIRESP", "class": "COPD PDE4 Inhibitor", "query": '(openfda.brand_name:"DALIRESP" OR indications_and_usage:"DALIRESP")'},
]


def join_section(rec: dict[str, Any], *keys: str) -> str:
    parts: list[str] = []
    for k in keys:
        val = rec.get(k)
        if isinstance(val, list):
            parts.extend(str(x) for x in val)
        elif isinstance(val, str):
            parts.append(val)
    return re.sub(r"\s+", " ", " ".join(parts)).strip()


def extract_snippet(text: str, pattern: str, pre: int = 40, post: int = 260) -> str:
    m = re.search(pattern, text, flags=re.IGNORECASE)
    if not m:
        return ""
    start = max(m.start() - pre, 0)
    end = min(m.end() + post, len(text))
    return text[start:end].strip()


def extract_mace_block(combined_text: str) -> str:
    """Dynamically extract any structured clinical-trial MACE / CV-event subsection from USPI text."""
    block_patterns = [
        # Dedicated Section 6.1 Cardiovascular Thromboembolic Events block
        r"Cardiovascular Thromboembolic Events\b.*?(?=6\.2\s+Postmarketing|7\s+DRUG INTERACTIONS|$)",
        # Dedicated Section 6.1 Cardiovascular and Cerebrovascular Events block
        r"Cardiovascular and Cerebrovascular Events\b.*?(?=6\.2\s+Postmarketing|Malignancies|7\s+DRUG INTERACTIONS|$)",
        # Dedicated Section 6.1 Cardiovascular Events trial block
        r"Cardiovascular Events\s+In a randomized\b.*?(?=Injection Site Reactions|6\.2\s+Postmarketing|7\s+DRUG INTERACTIONS|$)",
        # Exposure-adjusted on-treatment MACE paragraph in COPD trial
        r"In a \d+-week trial of subjects with COPD,\s+the exposure-adjusted rates for any on-treatment major adverse cardiac event\b.*?(?=5\.13|6\s+ADVERSE REACTIONS|$)",
    ]
    for pat in block_patterns:
        m = re.search(pat, combined_text, flags=re.IGNORECASE)
        if m:
            return m.group(0).strip()
    return ""


def summarize_general_cv_bp_mentions(warnings: str, adverse: str) -> tuple[str, str]:
    """Dynamically identify CV/thromboembolic or blood-pressure mentions in Sec 5 warnings and Sec 6 AR."""
    terms = [
        "cardiovascular",
        "cerebrovascular",
        "arterial thromboembolic",
        "myocardial infarction",
        "major adverse cardiac event",
        "major adverse cardiovascular event",
        "atrial fibrillation",
        "hypotension",
        "hypertension",
    ]
    w_hits = [t for t in terms if re.search(rf"\b{re.escape(t)}\b", warnings, re.I)]
    a_hits = [t for t in terms if re.search(rf"\b{re.escape(t)}\b", adverse, re.I)]

    parts: list[str] = []
    if w_hits:
        parts.append("Sec 5: " + ", ".join(w_hits))
    if a_hits:
        parts.append("Sec 6: " + ", ".join(a_hits))
    if not parts:
        return "None", "No CV or blood-pressure mention in Sec 5 or Sec 6"

    major_cv = {"cardiovascular", "cerebrovascular", "arterial thromboembolic", "myocardial infarction",
                "major adverse cardiac event", "major adverse cardiovascular event", "atrial fibrillation"}
    has_major = bool((set(w_hits) | set(a_hits)) & major_cv)
    code = "major_cv_or_afib_mention" if has_major else "bp_only_hypotension_hypertension"
    return code, "; ".join(parts)


def main() -> None:
    meta_payload = fetch_openfda_json(f"{LABEL_URL}?limit=1", cache_dir=CACHE_DIR, min_sleep_s=0.3)
    label_last_updated = str(meta_payload.get("meta", {}).get("last_updated", ""))

    rows: list[dict[str, Any]] = []

    for tgt in TARGETS:
        enc = urllib.parse.quote(tgt["query"], safe=':+()"[]')
        url = f"{LABEL_URL}?search={enc}&limit=10"
        payload = fetch_openfda_json(url, cache_dir=CACHE_DIR, min_sleep_s=0.3)
        results = payload.get("results", [])
        if not results:
            raise RuntimeError(f"No OpenFDA USPI label returned for {tgt['brand']}")

        def sort_key(r: dict[str, Any]) -> tuple[int, str]:
            manuf = " ".join(r.get("openfda", {}).get("manufacturer_name", [])).lower()
            is_repack = 1 if any(k in manuf for k in ("repack", "bryant ranch", "aidarex", "proficient", "pd-rx")) else 0
            return (1 - is_repack, str(r.get("effective_time", "")))

        rec = sorted(results, key=sort_key, reverse=True)[0]
        set_id = str(rec.get("set_id", ""))
        eff_time = str(rec.get("effective_time", ""))
        spl_version = str(rec.get("version", ""))
        manuf = "; ".join(rec.get("openfda", {}).get("manufacturer_name", [])) or "Originator SPL (unmapped openfda metadata)"

        indications = join_section(rec, "indications_and_usage")
        boxed = join_section(rec, "boxed_warning")
        warnings = join_section(rec, "warnings_and_cautions", "warnings")
        adverse = join_section(rec, "adverse_reactions")
        clinical_studies = join_section(rec, "clinical_studies")
        combined = warnings + " " + adverse + " " + clinical_studies

        has_copd_ind = bool(re.search(r"chronic obstructive pulmonary disease|\bCOPD\b", indications, re.I))
        copd_ind_snip = extract_snippet(indications, r"chronic obstructive pulmonary disease|\bCOPD\b", 40, 280) if has_copd_ind else "Not approved for COPD in USPI"

        has_boxed = bool(boxed)
        boxed_snip = boxed[:260] if has_boxed else "None"

        # Dedicated Sec 5 cardiovascular / arterial thromboembolic warning (excluding incidental hypotension in anaphylaxis)
        has_cv_warn_sec5 = bool(
            re.search(r"cardiovascular|cerebrovascular|arterial thrombo|myocardial infarction|ischemic heart|arrhythmia|qtc", warnings, re.I)
        )
        cv_warn_snip = (
            extract_snippet(warnings, r"cardiovascular|cerebrovascular|arterial thrombo|myocardial infarction|ischemic heart|arrhythmia", 40, 260)
            if has_cv_warn_sec5
            else "No dedicated CV/MACE warning in Section 5"
        )

        # Dedicated Sec 5 Eosinophilic Conditions / EGPA warning
        has_eos_warn_sec5 = bool(re.search(r"5\.\d+\s+eosinophilic conditions", warnings, re.I))
        if has_eos_warn_sec5:
            eos_warn_snip = extract_snippet(warnings, r"5\.\d+\s+eosinophilic conditions|eosinophilic conditions", 40, 260)
        elif re.search(r"eosinophilic conditions", warnings, re.I):
            eos_warn_snip = "Mentioned only as systemic steroid withdrawal unmasking: " + extract_snippet(warnings, r"eosinophilic conditions", 80, 180)
        else:
            eos_warn_snip = "None"

        # Sec 5 Corticosteroid-Reduction warning
        has_steroid_warn_sec5 = bool(
            re.search(
                r"reduction of corticosteroid|reduction in corticosteroid|corticosteroid reduction|transferring patients from systemic corticosteroid",
                warnings,
                re.I,
            )
        )
        steroid_warn_snip = (
            extract_snippet(
                warnings,
                r"5\.\d+\s+(?:reduction of corticosteroid|reduction in corticosteroid|risk associated with abrupt reduction|corticosteroid reduction|transferring patients from systemic corticosteroid)",
                20,
                260,
            )
            or extract_snippet(
                warnings,
                r"reduction of corticosteroid|reduction in corticosteroid|corticosteroid reduction|transferring.*systemic corticosteroid",
                40,
                240,
            )
            if has_steroid_warn_sec5
            else "None"
        )

        # Dynamic general CV / blood pressure mention audit across Sec 5 and Sec 6
        general_cv_code, general_cv_detail = summarize_general_cv_bp_mentions(warnings, adverse)

        # Dynamic structured clinical trial MACE / CV disclosure extraction (ZERO brand-name conditionals!)
        mace_block = extract_mace_block(combined)
        has_mace_block = bool(mace_block)
        has_afib_copd_ae = bool(has_copd_ind and re.search(r"atrial fibrillation", adverse, re.I))

        # Dynamically parse disclosed indications & exposure-adjusted rates directly from mace_block
        disclosed_inds: list[str] = []
        if mace_block:
            for m_ind in re.finditer(
                r"\b(?:with\s+)?(asthma|severe asthma|moderate to severe persistent asthma|AD|CRSwNP|EoE|CSU|AFRS|COPD)\b(?:\s*\(([A-Za-z][^)]{1,38})\))?",
                mace_block,
                re.I,
            ):
                ind_tok = m_ind.group(1)
                trial_tok = m_ind.group(2)
                entry = f"{ind_tok} ({trial_tok})" if trial_tok else ind_tok
                if entry.lower() not in {x.lower() for x in disclosed_inds}:
                    disclosed_inds.append(entry)

        rate_match = re.search(
            r"(\d+\.\d+\s+per\s+\d+(?:,\d+)?\s+patient-years|\d+\.\d+\s+and\s+\d+\.\d+,\s+respectively,\s+with an IRD of [^)]+\))",
            mace_block,
            re.I,
        )
        extracted_rate = rate_match.group(1) if rate_match else ""

        copd_mace_in_block = bool(mace_block and re.search(r"\bCOPD\b|chronic obstructive pulmonary disease", mace_block, re.I))
        has_cv_trial_disc = has_mace_block or has_afib_copd_ae

        if copd_mace_in_block:
            copd_mace_code = "yes_copd_mace"
            rate_note = f": {extracted_rate}" if extracted_rate else ""
            copd_mace_status = f"Yes (COPD adjudicated MACE disclosed{rate_note})"
            cv_trial_snip = mace_block[:340]
        elif has_copd_ind and has_mace_block:
            copd_mace_code = "omitted_copd_gap"
            ind_summary = ", ".join(disclosed_inds[:8]) if disclosed_inds else "non-COPD trials"
            copd_mace_status = f"Omitted for COPD (MACE disclosed only for: {ind_summary})"
            cv_trial_snip = mace_block[:340]
        elif has_copd_ind and has_afib_copd_ae:
            copd_mace_code = "partial_afib_only"
            copd_mace_status = "Partial (Atrial fibrillation SAE disclosed in COPD trials; no MACE table)"
            cv_trial_snip = extract_snippet(adverse, r"atrial fibrillation", 60, 240)
        elif has_copd_ind:
            copd_mace_code = "omitted_copd_gap"
            copd_mace_status = f"Omitted for COPD (No MACE/CV trial summary; general mentions: {general_cv_detail})"
            cv_trial_snip = "No MACE or COPD cardiovascular trial summary in USPI text"
        elif has_mace_block:
            copd_mace_code = "non_copd_mace_only"
            ind_summary = ", ".join(disclosed_inds[:4]) if disclosed_inds else "non-COPD indication"
            rate_note = f"; {extracted_rate}" if extracted_rate else ""
            copd_mace_status = f"Non-COPD MACE/CV disclosed ({ind_summary}{rate_note}; not COPD-approved)"
            cv_trial_snip = mace_block[:340]
        else:
            copd_mace_code = "none_not_copd_approved"
            copd_mace_status = "None (Not COPD-approved; no MACE/CV trial table)"
            cv_trial_snip = "No MACE or CV-event adjudication table in USPI text"

        rows.append({
            "drug": tgt["drug"],
            "brand": tgt["brand"],
            "drug_class": tgt["class"],
            "manufacturer": manuf,
            "source_api": "openFDA drug/label.json",
            "openfda_label_last_updated": label_last_updated,
            "spl_set_id": set_id,
            "spl_version": spl_version,
            "effective_time": eff_time,
            "copd_fda_approved": "Yes" if has_copd_ind else "No",
            "copd_indication_snippet": copd_ind_snip,
            "boxed_warning_present": "Yes" if has_boxed else "No",
            "boxed_warning_snippet": boxed_snip,
            "cv_or_ate_warning_sec5": "Yes" if has_cv_warn_sec5 else "No",
            "cv_warning_snippet": cv_warn_snip,
            "general_cv_or_bp_mention_code": general_cv_code,
            "general_cv_or_bp_mention_detail": general_cv_detail,
            "dedicated_eos_egpa_warning_sec5": "Yes" if has_eos_warn_sec5 else "No",
            "eosinophilic_warning_snippet": eos_warn_snip,
            "corticosteroid_reduction_warning_sec5": "Yes" if has_steroid_warn_sec5 else "No",
            "corticosteroid_warning_snippet": steroid_warn_snip,
            "cv_events_disclosed_anywhere_uspi": "Yes" if has_cv_trial_disc else "No",
            "copd_mace_code": copd_mace_code,
            "extracted_mace_rate": extracted_rate,
            "copd_mace_disclosure_gap": copd_mace_status,
            "cv_disclosure_snippet": cv_trial_snip,
        })
        print(
            f"  {tgt['brand']:<16} | eff={eff_time} v{spl_version:<2} | COPD={rows[-1]['copd_fda_approved']:<3} | "
            f"CV5={rows[-1]['cv_or_ate_warning_sec5']:<3} | GenCV={general_cv_code:<28} | "
            f"Code={copd_mace_code:<22} | {copd_mace_status[:75]}"
        )

    out_path = ROOT / "fda_label_audit_anti_t2.csv"
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"[Pillar 4] DONE! Wrote {len(rows)} dynamically parsed live USPI audit rows to {out_path.name}")


if __name__ == "__main__":
    main()
