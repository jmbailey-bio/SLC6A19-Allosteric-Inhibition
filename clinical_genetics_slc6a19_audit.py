#!/usr/bin/env python3
"""Live ClinicalTrials.gov v2 PKU/SLC6A19 Pipeline Audit & Open Targets v4 Genetic Constraint Analysis.

Portable, 100% live-verified script querying:
  1. ClinicalTrials.gov API v2 across SLC6A19 inhibitors (JNT-517/repinatrabit, RO7759985,
     GenSci144/SLC6A19/B0AT1), sepiapterin/PTC923, pegvaliase/BMN 165, sapropterin, and
     phenylketonuria interventional pharmacotherapy trials, with strict NCT deduplication,
     intervention verification, false-positive exclusion audit, and separate ACTUAL vs
     ESTIMATED enrollment accounting.
  2. Open Targets Platform v4 GraphQL for SLC6A19, PAH, ACE2, CLTRN, SLC6A18, and SLC6A15
     (gnomAD LoF/missense/synonymous constraint, PKU/Hartnup disease associations, and
     small-molecule/antibody tractability).

Outputs (in script directory):
  - slc6a19_clinical_trials.csv
  - slc6a19_clinical_trials_summary.json
  - slc6a19_opentargets_constraint.csv
  - slc6a19_opentargets_summary.json
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "clinical_genetics"
USER_AGENT = "jmbailey-bio-slc6a19-research/1.0"

CT_QUERIES: list[tuple[str, dict[str, str]]] = [
    ("JNT-517", {"query.term": "JNT-517", "pageSize": "100"}),
    ("repinatrabit", {"query.term": "repinatrabit", "pageSize": "100"}),
    ("RO7759985", {"query.term": "RO7759985", "pageSize": "100"}),
    ("SLC6A19", {"query.term": "SLC6A19", "pageSize": "100"}),
    ("B0AT1", {"query.term": "B0AT1", "pageSize": "100"}),
    ("sepiapterin", {"query.intr": "sepiapterin OR PTC923 OR CNSA-001", "pageSize": "100"}),
    ("pegvaliase", {"query.intr": "pegvaliase OR BMN 165 OR Palynziq OR rAvPAL-PEG", "pageSize": "100"}),
    ("sapropterin", {"query.cond": "phenylketonuria", "query.intr": "sapropterin OR Kuvan OR BH4", "pageSize": "100"}),
]

OT_GENES: list[dict[str, str]] = [
    {"symbol": "SLC6A19", "ensembl_id": "ENSG00000174358", "role": "Primary_Target_B0AT1"},
    {"symbol": "PAH", "ensembl_id": "ENSG00000171759", "role": "PKU_Causal_Enzyme"},
    {"symbol": "ACE2", "ensembl_id": "ENSG00000130234", "role": "Intestinal_Trafficking_Partner"},
    {"symbol": "CLTRN", "ensembl_id": "ENSG00000147003", "role": "Renal_Trafficking_Partner"},
    {"symbol": "SLC6A18", "ensembl_id": "ENSG00000164363", "role": "Renal_Paralog_B0AT3"},
    {"symbol": "SLC6A15", "ensembl_id": "ENSG00000072041", "role": "CNS_Paralog_B0AT2"},
]

OT_GQL = """
query($id: String!) {
  target(ensemblId: $id) {
    id
    approvedSymbol
    approvedName
    biotype
    genomicLocation { chromosome start end strand }
    geneticConstraint {
      constraintType
      exp
      obs
      oe
      oeLower
      oeUpper
      score
      upperRank
      upperBin
      upperBin6
    }
    tractability {
      label
      modality
      value
    }
    associatedDiseases(page: {index: 0, size: 50}) {
      count
      rows {
        score
        disease { id name }
        datatypeScores { id score }
      }
    }
  }
}
"""


def fetch_json(url: str, method: str = "GET", body: dict[str, Any] | None = None, min_sleep: float = 0.25) -> dict[str, Any]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key_src = f"{method}|{url}|{json.dumps(body, sort_keys=True) if body else ''}"
    cfile = CACHE_DIR / f"cache_{hashlib.sha256(key_src.encode('utf-8')).hexdigest()[:24]}.json"
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))

    last_err: Exception | None = None
    for attempt in range(5):
        time.sleep(min_sleep if attempt == 0 else min(2.0 ** attempt, 12.0))
        data = json.dumps(body).encode("utf-8") if body is not None else None
        headers = {"User-Agent": USER_AGENT}
        if data is not None:
            headers["Content-Type"] = "application/json"
        req = urllib.request.Request(url, data=data, headers=headers, method=method)
        try:
            with urllib.request.urlopen(req, timeout=45, context=SSL_CTX) as resp:
                parsed = json.loads(resp.read().decode("utf-8"))
                cfile.write_text(json.dumps(parsed), encoding="utf-8")
                return parsed
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if attempt < 4:
                continue
            raise RuntimeError(f"API fetch failed for {url}: {exc}") from exc
    raise RuntimeError(f"API fetch exhausted retries for {url}: {last_err}")


def fetch_ctgov_all(params: dict[str, str]) -> list[dict[str, Any]]:
    studies: list[dict[str, Any]] = []
    cur_params = dict(params)
    while True:
        url = "https://clinicaltrials.gov/api/v2/studies?" + urllib.parse.urlencode(cur_params)
        payload = fetch_json(url)
        studies.extend(payload.get("studies", []))
        nxt = payload.get("nextPageToken")
        if not nxt:
            break
        cur_params["pageToken"] = nxt
    return studies


def classify_trial(
    nct_id: str,
    title: str,
    conditions: list[str],
    interventions: list[str],
    study_type: str,
    matched_queries: list[str],
) -> tuple[bool, str, str]:
    """Verify intervention & indication relevance; return (keep, mechanism_class, exclusion_reason)."""
    cond_txt = " | ".join(conditions).lower()
    intr_txt = " | ".join(interventions).lower()
    title_low = title.lower()
    combined = f"{title_low} || {cond_txt} || {intr_txt}"

    is_slc6a19 = bool(
        re.search(r"\b(jnt[- ]?517|repinatrabit|ro7759985|gensci144|slc6a19|b0at1)\b", combined)
    )
    is_pulm_non_pku = bool(
        re.search(r"\b(copd|chronic obstructive pulmonary|lung disease|pulmonary)\b", cond_txt + " " + title_low)
    )
    is_pku_cond = bool(
        re.search(r"(phenylketonur|hyperphenylalanin|phenylalanine hydroxylase|\bpku\b|\bhpa\b)", cond_txt + " " + title_low)
    ) and not is_pulm_non_pku
    is_hv_cond = bool(re.search(r"\bhealthy\b", cond_txt))

    # Strict intervention verification
    has_sepiapterin = bool(re.search(r"\b(sepiapterin|ptc[- ]?923|cnsa[- ]?001|sephience)\b", intr_txt + " " + title_low))
    has_pegvaliase = bool(re.search(r"\b(pegvaliase|bmn[- ]?165|palynziq|ravpal[- ]?peg|peg[- ]?pal)\b", intr_txt + " " + title_low))
    has_sapropterin = bool(re.search(r"\b(sapropterin|kuvan|phenoptin|tetrahydrobiopterin|\bbh4\b)\b", intr_txt + " " + title_low))

    if is_slc6a19:
        if not (is_pku_cond or is_hv_cond):
            return False, "", "SLC6A19_query_hit_non_PKU_non_HV_condition"
        # Verify an actual SLC6A19 pharmacological intervention is present
        if not re.search(r"(jnt[- ]?517|repinatrabit|ro7759985|gensci144|slc6a19|b0at1)", intr_txt + " " + title_low):
            return False, "", "No_verified_SLC6A19_intervention"
        return True, "SLC6A19_Allosteric_Inhibitor", ""

    if not is_pku_cond:
        return False, "", f"Non_PKU_indication ({'; '.join(conditions[:3])})"

    if has_sepiapterin:
        return True, "BH4_Precursor_Sepiapterin", ""
    if has_pegvaliase:
        return True, "Enzyme_Substitution_Pegvaliase", ""
    if has_sapropterin:
        return True, "BH4_Cofactor_Sapropterin", ""

    return False, "", "False_positive_no_verified_target_intervention"


def normalize_phase(phases: list[str] | None) -> str:
    if not phases:
        return "NA_or_Observational"
    clean = [p.replace("PHASE", "Phase ").replace("EARLY_Phase ", "Early Phase ").replace("NA", "N/A") for p in phases]
    return " / ".join(clean)


def fmt_num(val: Any, digits: int = 4) -> Any:
    if val is None or val == "":
        return ""
    if isinstance(val, int):
        return val
    try:
        f = float(val)
        if abs(f) > 0 and abs(f) < 1e-4:
            return f"{f:.3e}"
        return round(f, digits)
    except Exception:
        return ""


def run_clinical_trials_audit() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    raw_by_nct: dict[str, dict[str, Any]] = {}
    query_hits: dict[str, int] = {}
    nct_sources: dict[str, list[str]] = defaultdict(list)

    for qname, qparams in CT_QUERIES:
        studies = fetch_ctgov_all(qparams)
        query_hits[qname] = len(studies)
        for st in studies:
            nct = st["protocolSection"]["identificationModule"]["nctId"]
            raw_by_nct[nct] = st
            nct_sources[nct].append(qname)

    kept_rows: list[dict[str, Any]] = []
    excluded_log: list[dict[str, Any]] = []

    for nct in sorted(raw_by_nct.keys()):
        ps = raw_by_nct[nct]["protocolSection"]
        idm = ps.get("identificationModule", {})
        stm = ps.get("statusModule", {})
        dsm = ps.get("designModule", {})
        condm = ps.get("conditionsModule", {})
        armsm = ps.get("armsInterventionsModule", {})
        spom = ps.get("sponsorCollaboratorsModule", {})
        eligm = ps.get("eligibilityModule", {})

        title = idm.get("briefTitle", "")
        conditions = condm.get("conditions", [])
        interventions = [i.get("name", "") for i in armsm.get("interventions", [])]
        study_type = dsm.get("studyType", "")
        phases = dsm.get("phases", [])
        enr_info = dsm.get("enrollmentInfo", {})
        enr_count = enr_info.get("count")
        enr_type = enr_info.get("type", "")
        status = stm.get("overallStatus", "")
        start_date = stm.get("startDateStruct", {}).get("date", "")
        comp_date = stm.get("primaryCompletionDateStruct", {}).get("date", "")
        sponsor = spom.get("leadSponsor", {}).get("name", "")
        hv_flag = bool(eligm.get("healthyVolunteers", False))

        keep, mech_class, excl_reason = classify_trial(
            nct, title, conditions, interventions, study_type, nct_sources[nct]
        )
        if not keep:
            excluded_log.append(
                {
                    "nct_id": nct,
                    "matched_queries": nct_sources[nct],
                    "brief_title": title,
                    "conditions": conditions,
                    "interventions": interventions,
                    "exclusion_reason": excl_reason,
                }
            )
            continue

        # Identify focal agent name cleanly
        intr_joined = " ; ".join(interventions)
        focal_agent = ""
        low_all = f"{title} {intr_joined}".lower()
        if re.search(r"jnt[- ]?517|repinatrabit", low_all):
            focal_agent = "Repinatrabit (JNT-517)"
        elif "gensci144" in low_all:
            focal_agent = "GenSci144"
        elif mech_class == "BH4_Precursor_Sepiapterin":
            focal_agent = "Sepiapterin (PTC923)"
        elif mech_class == "Enzyme_Substitution_Pegvaliase":
            focal_agent = "Pegvaliase-pqpz (BMN 165)"
        elif mech_class == "BH4_Cofactor_Sapropterin":
            focal_agent = "Sapropterin dihydrochloride"
        else:
            focal_agent = interventions[0] if interventions else "Unspecified"

        kept_rows.append(
            {
                "nct_id": nct,
                "mechanism_class": mech_class,
                "focal_agent": focal_agent,
                "study_type": study_type,
                "phase": normalize_phase(phases),
                "overall_status": status,
                "healthy_volunteers": hv_flag,
                "enrollment_count": enr_count if enr_count is not None else "",
                "enrollment_type": enr_type,
                "start_date": start_date,
                "primary_completion_date": comp_date,
                "lead_sponsor": sponsor,
                "conditions": "; ".join(conditions),
                "interventions": "; ".join(interventions),
                "matched_queries": "; ".join(sorted(set(nct_sources[nct]))),
                "brief_title": title,
            }
        )

    mech_order = {
        "SLC6A19_Allosteric_Inhibitor": 0,
        "BH4_Precursor_Sepiapterin": 1,
        "Enzyme_Substitution_Pegvaliase": 2,
        "BH4_Cofactor_Sapropterin": 3,
    }
    kept_rows.sort(key=lambda r: (mech_order.get(r["mechanism_class"], 9), r["phase"], r["nct_id"]))

    # Aggregate summary strictly separating ACTUAL, ESTIMATED, and UNSPECIFIED_ENROLLMENT_TYPE enrollment
    by_mech: dict[str, dict[str, Any]] = {}
    for mech in sorted({r["mechanism_class"] for r in kept_rows}, key=lambda m: mech_order.get(m, 9)):
        sub = [r for r in kept_rows if r["mechanism_class"] == mech]
        unspec_sub = [r for r in sub if r["enrollment_type"] not in ("ACTUAL", "ESTIMATED") and r["enrollment_count"] != ""]
        by_mech[mech] = {
            "n_trials": len(sub),
            "n_interventional": sum(1 for r in sub if r["study_type"] == "INTERVENTIONAL"),
            "n_observational": sum(1 for r in sub if r["study_type"] != "INTERVENTIONAL"),
            "n_healthy_volunteer_eligible": sum(1 for r in sub if r["healthy_volunteers"]),
            "by_phase": dict(Counter(r["phase"] for r in sub)),
            "by_status": dict(Counter(r["overall_status"] for r in sub)),
            "enrollment_actual_sum": sum(int(r["enrollment_count"]) for r in sub if r["enrollment_type"] == "ACTUAL" and r["enrollment_count"] != ""),
            "enrollment_estimated_sum": sum(int(r["enrollment_count"]) for r in sub if r["enrollment_type"] == "ESTIMATED" and r["enrollment_count"] != ""),
            "enrollment_unspecified_type_sum": sum(int(r["enrollment_count"]) for r in unspec_sub),
            "n_trials_actual_enrollment": sum(1 for r in sub if r["enrollment_type"] == "ACTUAL"),
            "n_trials_estimated_enrollment": sum(1 for r in sub if r["enrollment_type"] == "ESTIMATED"),
            "n_trials_unspecified_enrollment_type": len(unspec_sub),
            "unspecified_enrollment_type_nct_ids": [r["nct_id"] for r in unspec_sub],
            "n_trials_missing_enrollment_count": sum(1 for r in sub if r["enrollment_count"] == ""),
            "nct_ids": [r["nct_id"] for r in sub],
        }

    unspec_all = [r for r in kept_rows if r["enrollment_type"] not in ("ACTUAL", "ESTIMATED") and r["enrollment_count"] != ""]
    summary = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "ClinicalTrials.gov API v2 (live query)",
        "raw_query_hit_counts": query_hits,
        "total_unique_nct_retrieved": len(raw_by_nct),
        "total_verified_included_trials": len(kept_rows),
        "total_excluded_false_positives": len(excluded_log),
        "overall_by_study_type": dict(Counter(r["study_type"] for r in kept_rows)),
        "overall_by_phase": dict(Counter(r["phase"] for r in kept_rows)),
        "overall_by_status": dict(Counter(r["overall_status"] for r in kept_rows)),
        "overall_enrollment_actual_sum": sum(int(r["enrollment_count"]) for r in kept_rows if r["enrollment_type"] == "ACTUAL" and r["enrollment_count"] != ""),
        "overall_enrollment_estimated_sum": sum(int(r["enrollment_count"]) for r in kept_rows if r["enrollment_type"] == "ESTIMATED" and r["enrollment_count"] != ""),
        "overall_enrollment_unspecified_type_sum": sum(int(r["enrollment_count"]) for r in unspec_all),
        "UNSPECIFIED_ENROLLMENT_TYPE": {
            "enrollment_sum": sum(int(r["enrollment_count"]) for r in unspec_all),
            "n_trials": len(unspec_all),
            "trials": [
                {
                    "nct_id": r["nct_id"],
                    "mechanism_class": r["mechanism_class"],
                    "phase": r["phase"],
                    "overall_status": r["overall_status"],
                    "enrollment_count": int(r["enrollment_count"]),
                }
                for r in unspec_all
            ],
        },
        "breakdown_by_mechanism": by_mech,
        "excluded_trials_audit_log": excluded_log,
    }
    return kept_rows, summary


def run_opentargets_audit() -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    details: dict[str, Any] = {}

    for g in OT_GENES:
        payload = fetch_json(
            "https://api.platform.opentargets.org/api/v4/graphql",
            method="POST",
            body={"query": OT_GQL, "variables": {"id": g["ensembl_id"]}},
            min_sleep=0.25,
        )
        t = payload["data"]["target"]
        gc_map = {c["constraintType"]: c for c in (t.get("geneticConstraint") or [])}
        lof = gc_map.get("lof", {})
        mis = gc_map.get("mis", {})
        syn = gc_map.get("syn", {})

        tract_sm = [x["label"] for x in (t.get("tractability") or []) if x.get("modality") == "SM" and x.get("value")]
        tract_ab = [x["label"] for x in (t.get("tractability") or []) if x.get("modality") == "AB" and x.get("value")]

        assoc = t.get("associatedDiseases", {}).get("rows", [])
        hartnup_score = ""
        pku_score = ""
        top3 = []
        for a in assoc:
            dn = a["disease"]["name"]
            did = a["disease"]["id"]
            sc = round(float(a["score"]), 4)
            if len(top3) < 3:
                top3.append(f"{dn} ({did}: {sc})")
            if did == "MONDO_0009324" or "hartnup" in dn.lower():
                hartnup_score = sc
            if "phenylketonuria" in dn.lower() or did in ("MONDO_0009861", "EFO_0000654"):
                if pku_score == "" or sc > float(pku_score):
                    pku_score = sc

        gloc = t.get("genomicLocation") or {}
        rows.append(
            {
                "symbol": t["approvedSymbol"],
                "ensembl_id": t["id"],
                "biological_role": g["role"],
                "chromosome": gloc.get("chromosome", ""),
                "lof_obs": fmt_num(lof.get("obs"), 0),
                "lof_exp": fmt_num(lof.get("exp"), 2),
                "lof_oe": fmt_num(lof.get("oe"), 4),
                "lof_oe_lower": fmt_num(lof.get("oeLower"), 4),
                "lof_loeuf_upper": fmt_num(lof.get("oeUpper"), 4),
                "lof_pli_score": fmt_num(lof.get("score"), 4),
                "lof_upper_bin": fmt_num(lof.get("upperBin"), 0),
                "mis_obs": fmt_num(mis.get("obs"), 0),
                "mis_exp": fmt_num(mis.get("exp"), 2),
                "mis_oe": fmt_num(mis.get("oe"), 4),
                "mis_z_score": fmt_num(mis.get("score"), 3),
                "syn_oe": fmt_num(syn.get("oe"), 4),
                "hartnup_ot_score": hartnup_score,
                "pku_ot_score": pku_score,
                "sm_tractability_buckets": "; ".join(tract_sm),
                "ab_tractability_buckets": "; ".join(tract_ab),
                "top_3_associated_diseases": " | ".join(top3),
            }
        )
        details[t["approvedSymbol"]] = {
            "ensembl_id": t["id"],
            "approved_name": t["approvedName"],
            "chromosome": gloc.get("chromosome"),
            "genetic_constraint": gc_map,
            "sm_tractability": tract_sm,
            "ab_tractability": tract_ab,
            "total_associated_diseases": t.get("associatedDiseases", {}).get("count", 0),
            "top_10_diseases": [
                {"id": a["disease"]["id"], "name": a["disease"]["name"], "score": round(float(a["score"]), 4)}
                for a in assoc[:10]
            ],
        }

    summary = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "Open Targets Platform v4 GraphQL API (live query)",
        "genes_audited": [g["symbol"] for g in OT_GENES],
        "missing_value_policy": "Any absent/null constraint or disease-score field is preserved as an empty string rather than coerced to zero.",
        "gene_details": details,
    }
    return rows, summary


def main() -> None:
    ct_rows, ct_summary = run_clinical_trials_audit()
    ot_rows, ot_summary = run_opentargets_audit()

    def write_csv(path: Path, data: list[dict[str, Any]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
            w.writeheader()
            w.writerows(data)

    write_csv(ROOT / "slc6a19_clinical_trials.csv", ct_rows)
    (ROOT / "slc6a19_clinical_trials_summary.json").write_text(json.dumps(ct_summary, indent=2) + "\n", encoding="utf-8")
    write_csv(ROOT / "slc6a19_opentargets_constraint.csv", ot_rows)
    (ROOT / "slc6a19_opentargets_summary.json").write_text(json.dumps(ot_summary, indent=2) + "\n", encoding="utf-8")

    print(f"[DONE] ClinicalTrials.gov: {ct_summary['total_verified_included_trials']} verified PKU/SLC6A19 trials ({ct_summary['total_excluded_false_positives']} excluded)")
    for mech, info in ct_summary["breakdown_by_mechanism"].items():
        print(
            f"  {mech:30s}: n={info['n_trials']:2d} | ACTUAL={info['enrollment_actual_sum']:5d} ({info['n_trials_actual_enrollment']} trials) "
            f"| EST={info['enrollment_estimated_sum']:5d} ({info['n_trials_estimated_enrollment']} trials) "
            f"| UNSPEC_TYPE={info['enrollment_unspecified_type_sum']:4d} ({info['n_trials_unspecified_enrollment_type']} trials) | phases={info['by_phase']}"
        )
    print("\n--- Open Targets v4 Genetic Constraint ---")
    for r in ot_rows:
        print(
            f"  {r['symbol']:8s} (chr{str(r['chromosome']):2s}) | LoF obs/exp={r['lof_obs']}/{r['lof_exp']} "
            f"oe={r['lof_oe']} LOEUF={r['lof_loeuf_upper']} pLI={r['lof_pli_score']} | "
            f"Hartnup={r['hartnup_ot_score']} PKU={r['pku_ot_score']} | SM=[{r['sm_tractability_buckets']}]"
        )


if __name__ == "__main__":
    main()
