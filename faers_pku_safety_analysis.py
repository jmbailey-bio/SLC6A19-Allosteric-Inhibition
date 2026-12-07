#!/usr/bin/env python3
"""OpenFDA FAERS Disproportionality & FDA Drug Label Audit for Phenylketonuria (PKU) Therapies.

100% live-verified, portable analysis comparing approved PKU therapies:
  - PEGVALIASE-PQPZ (Palynziq, enzyme substitution therapy)
  - SAPROPTERIN DIHYDROCHLORIDE (Kuvan, BH4 cofactor)
  - SEPIAPTERIN (Sephience, newly approved oral dual-action BH4 precursor)

Implements:
  - Exact Title-Case MedDRA Preferred Terms via patient.reaction.reactionmeddrapt.exact
  - Case-complete PKU indication stratum (Title Case + ALL CAPS exact terms)
  - Mutually exclusive head-to-head PKU comparator (PEGVALIASE-PQPZ vs SAPROPTERIN)
  - Within-PKU-stratum and Global FAERS disproportionality
  - Exact 2x2 counts, ROR, 95% Wald CI (Haldane 0.5 ONLY on zero cells, never for Fisher p)
  - Arbitrary-precision Decimal two-sided Fisher exact p-values (no float underflow to 0.0)
  - Benjamini-Hochberg FDR q-values per test family
  - Temporal year-stratified reporting counts (Weber/notoriety bias audit)
  - OpenFDA /drug/label.json structured warnings audit

Outputs (in script directory):
  - faers_pku_results.csv
  - faers_pku_label_audit.csv
  - faers_pku_audit.json
"""

from __future__ import annotations

import csv
import datetime as dt
import decimal
import hashlib
import json
import math
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

ROOT = Path(__file__).resolve().parent
CACHE_DIR = ROOT / ".cache" / "openfda"
USER_AGENT = "jmbailey-bio-slc6a19-research/1.0"

decimal.getcontext().prec = 80

DRUGS: list[dict[str, str]] = [
    {"key": "PEGVALIASE", "generic_exact": "PEGVALIASE-PQPZ", "label": "Pegvaliase-pqpz"},
    {"key": "SAPROPTERIN", "generic_exact": "SAPROPTERIN DIHYDROCHLORIDE", "label": "Sapropterin dihydrochloride"},
    {"key": "SEPIAPTERIN", "generic_exact": "SEPIAPTERIN", "label": "Sepiapterin"},
]

# Case-complete exact PKU indication terms observed in OpenFDA FAERS
PKU_INDICATION_TERMS: list[str] = [
    "Phenylketonuria",
    "PHENYLKETONURIA",
    "Hyperphenylalaninaemia",
    "HYPERPHENYLALANINAEMIA",
    "Hyperphenylalaninemia",
    "HYPERPHENYLALANINEMIA",
]

# Exact Title-Case MedDRA Preferred Term composites
MEDDRA_COMPOSITES: dict[str, dict[str, Any]] = {
    "Anaphylaxis_Strict": {
        "role": "Primary_Immune_Endpoint",
        "terms": ["Anaphylactic reaction", "Anaphylactic shock", "Anaphylactoid reaction"],
    },
    "Hypersensitivity_Angioedema": {
        "role": "Primary_Immune_Endpoint",
        "terms": ["Hypersensitivity", "Angioedema", "Urticaria", "Serum sickness"],
    },
    "Injection_Site_Reactions": {
        "role": "Route_Specific_Endpoint",
        "terms": [
            "Injection site reaction",
            "Injection site erythema",
            "Injection site pruritus",
            "Injection site pain",
            "Injection site swelling",
            "Injection site rash",
        ],
    },
    "Arthralgia_Musculoskeletal": {
        "role": "Immune_Complex_Endpoint",
        "terms": ["Arthralgia", "Myalgia", "Joint swelling", "Arthritis"],
    },
    "Gastrointestinal_Common": {
        "role": "Negative_Comparator_Control",
        "terms": ["Nausea", "Diarrhoea", "Vomiting", "Abdominal pain", "Constipation"],
    },
}


def fetch_openfda_json(url: str, retries: int = 4, timeout: int = 35, min_sleep_s: float = 0.28) -> dict[str, Any]:
    """Fetch OpenFDA JSON with strict NOT_FOUND->0 vs real-error RuntimeError semantics."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cfile = CACHE_DIR / f"openfda_{hashlib.sha256(url.encode('utf-8')).hexdigest()[:24]}.json"
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))

    last_err: Exception | None = None
    for attempt in range(retries + 1):
        time.sleep(min_sleep_s if attempt == 0 else min(2.0 ** attempt, 15.0))
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout, context=SSL_CTX) as resp:
                payload = json.loads(resp.read().decode("utf-8"))
                if not isinstance(payload, dict):
                    raise RuntimeError(f"Non-object JSON from OpenFDA: {url}")
                if "error" in payload:
                    raise RuntimeError(f"OpenFDA API error: {payload['error']}")
                cfile.write_text(json.dumps(payload), encoding="utf-8")
                return payload
        except urllib.error.HTTPError as exc:
            raw = exc.read().decode("utf-8", errors="replace") if exc.fp else ""
            if exc.code == 404:
                try:
                    parsed = json.loads(raw)
                    err = parsed.get("error", {}) if isinstance(parsed, dict) else {}
                    code = str(err.get("code", "")).upper()
                    msg = str(err.get("message", ""))
                    if code == "NOT_FOUND" and "no matches found" in msg.lower():
                        empty = {"meta": {"results": {"total": 0}}, "results": [], "_openfda_not_found": True}
                        cfile.write_text(json.dumps(empty), encoding="utf-8")
                        return empty
                    raise RuntimeError(f"OpenFDA HTTP 404 ({code}): {msg}") from exc
                except RuntimeError:
                    raise
                except Exception as parse_exc:
                    raise RuntimeError(f"OpenFDA HTTP 404 unparseable body: {raw[:200]}") from parse_exc
            if exc.code in {429, 500, 502, 503, 504} and attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA HTTP {exc.code}: {raw[:200]}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            if attempt < retries:
                last_err = exc
                continue
            raise RuntimeError(f"OpenFDA network failure after {retries + 1} tries: {exc}") from exc
    raise RuntimeError(f"OpenFDA exhausted retries for {url}: {last_err}")


def faers_total(search_expr: str | None = None) -> int:
    if not search_expr:
        url = "https://api.fda.gov/drug/event.json?limit=1"
    else:
        q = urllib.parse.quote(search_expr, safe="")
        url = f"https://api.fda.gov/drug/event.json?search={q}&limit=1"
    payload = fetch_openfda_json(url)
    return int(payload.get("meta", {}).get("results", {}).get("total", 0))


def or_clause(field: str, terms: list[str]) -> str:
    joined = " OR ".join(f'{field}:"{t}"' for t in terms)
    return f"({joined})"


def drug_clause(generic_exact: str) -> str:
    return f'patient.drug.openfda.generic_name.exact:"{generic_exact}"'


def ror_wald_ci95(a: int, b: int, c: int, d: int) -> tuple[float, float, float, bool]:
    """Compute ROR and 95% Wald CI; apply Haldane-Anscombe 0.5 ONLY when any cell is 0."""
    haldane = 0 in (a, b, c, d)
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if haldane:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.959963984540054 * se)
    hi = math.exp(math.log(ror) + 1.959963984540054 * se)
    return ror, lo, hi, haldane


def fisher_exact_two_sided_decimal(a: int, b: int, c: int, d: int) -> decimal.Decimal:
    """Exact two-sided Fisher p-value in high-precision Decimal without float underflow.

    Uses exact hypergeometric log-pmf at observed a, then exact multiplicative
    recurrence across all tables with P(k) <= P(a) * (1 + 1e-12).
    """
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    k_min = max(0, c1 - r2)
    k_max = min(r1, c1)

    if k_min == k_max:
        return decimal.Decimal("1")

    def log_pmf(k: int) -> float:
        return (
            math.lgamma(r1 + 1)
            + math.lgamma(r2 + 1)
            + math.lgamma(c1 + 1)
            + math.lgamma(n - c1 + 1)
            - math.lgamma(n + 1)
            - math.lgamma(k + 1)
            - math.lgamma(r1 - k + 1)
            - math.lgamma(c1 - k + 1)
            - math.lgamma(r2 - c1 + k + 1)
        )

    lp_obs = log_pmf(a)
    # Convert log_pmf(a) to exact Decimal p_obs = exp(lp_obs)
    # Using exp(lp_obs) in Decimal avoids underflow for lp_obs < -709
    p_obs = decimal.Decimal(str(lp_obs)).exp()
    cutoff_lp = lp_obs + 1e-12

    # Compute exact tail sum in both directions from a (and check opposite tail via mode/bisection)
    # First find mode of hypergeometric distribution
    mode = int(((r1 + 1) * (c1 + 1)) // (n + 2))
    mode = max(k_min, min(k_max, mode))

    # Sum exact probabilities for k where log_pmf(k) <= cutoff_lp
    # Because hypergeometric pmf is unimodal, the set {k : pmf(k) <= pmf(a)} is a union of
    # [k_min, left_hi] and [right_lo, k_max] (or all k if a == mode).
    def sum_tail_down(start_k: int, p_start: decimal.Decimal) -> decimal.Decimal:
        total = p_start
        p_cur = p_start
        k = start_k
        while k > k_min:
            # P(k-1) = P(k) * k * (r2 - c1 + k) / ((r1 - k + 1) * (c1 - k + 1))
            num = decimal.Decimal(k) * decimal.Decimal(r2 - c1 + k)
            den = decimal.Decimal(r1 - k + 1) * decimal.Decimal(c1 - k + 1)
            p_cur = p_cur * num / den
            total += p_cur
            k -= 1
            if p_cur < total * decimal.Decimal("1e-50"):
                break
        return total

    def sum_tail_up(start_k: int, p_start: decimal.Decimal) -> decimal.Decimal:
        total = p_start
        p_cur = p_start
        k = start_k
        while k < k_max:
            # P(k+1) = P(k) * (r1 - k) * (c1 - k) / ((k + 1) * (r2 - c1 + k + 1))
            num = decimal.Decimal(r1 - k) * decimal.Decimal(c1 - k)
            den = decimal.Decimal(k + 1) * decimal.Decimal(r2 - c1 + k + 1)
            p_cur = p_cur * num / den
            total += p_cur
            k += 1
            if p_cur < total * decimal.Decimal("1e-50"):
                break
        return total

    if a == mode:
        return decimal.Decimal("1")

    if a > mode:
        # Upper tail: [a, k_max]
        p_total = sum_tail_up(a, p_obs)
        # Find largest k < mode with log_pmf(k) <= cutoff_lp via binary search
        if log_pmf(k_min) <= cutoff_lp:
            lo, hi = k_min, mode
            while lo < hi:
                mid = (lo + hi + 1) // 2
                if log_pmf(mid) <= cutoff_lp:
                    lo = mid
                else:
                    hi = mid - 1
            if lo < mode and log_pmf(lo) <= cutoff_lp:
                p_lo = decimal.Decimal(str(log_pmf(lo))).exp()
                p_total += sum_tail_down(lo, p_lo)
    else:
        # Lower tail: [k_min, a]
        p_total = sum_tail_down(a, p_obs)
        # Find smallest k > mode with log_pmf(k) <= cutoff_lp via binary search
        if log_pmf(k_max) <= cutoff_lp:
            lo, hi = mode, k_max
            while lo < hi:
                mid = (lo + hi) // 2
                if log_pmf(mid) <= cutoff_lp:
                    hi = mid
                else:
                    lo = mid + 1
            if lo > mode and log_pmf(lo) <= cutoff_lp:
                p_hi = decimal.Decimal(str(log_pmf(lo))).exp()
                p_total += sum_tail_up(lo, p_hi)

    return min(decimal.Decimal("1"), p_total)


def format_decimal_p(val: decimal.Decimal) -> str:
    if val >= decimal.Decimal("0.0001"):
        return f"{val:.4f}"
    # Exact scientific notation preserving tiny exponents (e.g., 1.42e-183)
    return f"{val:.2e}"


def bh_adjust_decimal(pvals: list[decimal.Decimal]) -> list[decimal.Decimal]:
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    qvals = [decimal.Decimal("1")] * m
    running = decimal.Decimal("1")
    for rank_rev, idx in enumerate(reversed(order)):
        rank = m - rank_rev
        cand = pvals[idx] * decimal.Decimal(m) / decimal.Decimal(rank)
        running = min(running, cand, decimal.Decimal("1"))
        qvals[idx] = running
    return qvals


def run_label_audit() -> list[dict[str, Any]]:
    """Query OpenFDA /drug/label.json for official warnings/REMS text on PKU therapies."""
    label_rows: list[dict[str, Any]] = []
    keywords = {
        "kw_anaphylaxis": r"\banaphylax|\banaphylact",
        "kw_hypersensitivity": r"\bhypersensitiv",
        "kw_rems": r"\brems\b|risk evaluation and mitigation",
        "kw_epinephrine": r"\bepinephrine\b",
        "kw_angioedema": r"\bangioedema\b",
        "kw_serum_sickness": r"\bserum sickness\b",
    }

    for drug in DRUGS:
        gname = drug["generic_exact"]
        q = urllib.parse.quote(f'openfda.generic_name.exact:"{gname}"', safe="")
        url = f"https://api.fda.gov/drug/label.json?search={q}&limit=20"
        payload = fetch_openfda_json(url)
        results = payload.get("results", [])
        n_labels = int(payload.get("meta", {}).get("results", {}).get("total", len(results)))
        if not results:
            label_rows.append(
                {
                    "drug_key": drug["key"],
                    "generic_name_exact": gname,
                    "brand_name": "",
                    "n_spl_records": 0,
                    "latest_effective_time": "",
                    "set_id": "",
                    "has_boxed_warning": False,
                    "boxed_warning_chars": 0,
                    "kw_anaphylaxis": 0,
                    "kw_hypersensitivity": 0,
                    "kw_rems": 0,
                    "kw_epinephrine": 0,
                    "kw_angioedema": 0,
                    "kw_serum_sickness": 0,
                    "boxed_warning_excerpt": "",
                }
            )
            continue

        # Select latest effective_time SPL label (preferring innovator/boxed-warning record if tied)
        results.sort(
            key=lambda r: (
                1 if r.get("boxed_warning") else 0,
                str(r.get("effective_time", "")),
            ),
            reverse=True,
        )
        rec = results[0]
        bw = " ".join(rec.get("boxed_warning", []))
        wc = " ".join(rec.get("warnings_and_cautions", []) + rec.get("warnings", []))
        ar = " ".join(rec.get("adverse_reactions", []))
        combined = "\n".join([bw, wc, ar])

        counts = {k: len(re.findall(pat, combined, flags=re.I)) for k, pat in keywords.items()}
        brands = rec.get("openfda", {}).get("brand_name", [])
        excerpt = re.sub(r"\s+", " ", bw).strip()[:260]
        label_rows.append(
            {
                "drug_key": drug["key"],
                "generic_name_exact": gname,
                "brand_name": "; ".join(sorted(set(brands))),
                "n_spl_records": n_labels,
                "latest_effective_time": str(rec.get("effective_time", "")),
                "set_id": str(rec.get("set_id", "")),
                "has_boxed_warning": bool(bw.strip()),
                "boxed_warning_chars": len(bw.strip()),
                **counts,
                "boxed_warning_excerpt": excerpt,
            }
        )
    return label_rows


def main() -> None:
    pku_clause = or_clause("patient.drug.drugindication.exact", PKU_INDICATION_TERMS)

    # 1. Fetch exact global, PKU-stratum, per-term casing audit, per-drug, and overlap denominators
    n_global = faers_total()
    n_pku = faers_total(pku_clause)

    pku_allcaps_terms = [t for t in PKU_INDICATION_TERMS if t.isupper()]
    pku_titlecase_terms = [t for t in PKU_INDICATION_TERMS if not t.isupper()]
    pku_allcaps_clause = or_clause("patient.drug.drugindication.exact", pku_allcaps_terms)
    pku_titlecase_clause = or_clause("patient.drug.drugindication.exact", pku_titlecase_terms)

    pku_indication_casing_audit: dict[str, Any] = {
        "case_complete_6term_union": n_pku,
        "all_caps_3term_union": faers_total(pku_allcaps_clause),
        "title_case_3term_union": faers_total(pku_titlecase_clause),
        "per_term_total_reports": {
            t: faers_total(f'patient.drug.drugindication.exact:"{t}"') for t in PKU_INDICATION_TERMS
        },
        "per_drug_casing_breakdown": {},
    }

    drug_global_n: dict[str, int] = {}
    drug_pku_n: dict[str, int] = {}
    for d in DRUGS:
        dc = drug_clause(d["generic_exact"])
        drug_global_n[d["key"]] = faers_total(dc)
        drug_pku_n[d["key"]] = faers_total(f"{dc} AND {pku_clause}")
        pku_indication_casing_audit["per_drug_casing_breakdown"][d["key"]] = {
            "case_complete_6term_union": drug_pku_n[d["key"]],
            "all_caps_3term_union": faers_total(f"{dc} AND {pku_allcaps_clause}"),
            "title_case_3term_union": faers_total(f"{dc} AND {pku_titlecase_clause}"),
            "per_term_reports": {
                t: faers_total(f'{dc} AND patient.drug.drugindication.exact:"{t}"') for t in PKU_INDICATION_TERMS
            },
        }

    # Check exact co-reporting overlap between PEGVALIASE and SAPROPTERIN in PKU stratum (and globally)
    peg_c = drug_clause("PEGVALIASE-PQPZ")
    sap_c = drug_clause("SAPROPTERIN DIHYDROCHLORIDE")
    n_both_pku = faers_total(f"{peg_c} AND {sap_c} AND {pku_clause}")
    n_both_global = faers_total(f"{peg_c} AND {sap_c}")

    # Mutually exclusive PKU head-to-head cohorts:
    # Pegvaliase-only in PKU = (Peg AND PKU) minus (Peg AND Sap AND PKU)
    # Sapropterin-only in PKU = (Sap AND PKU) minus (Peg AND Sap AND PKU)
    n_peg_only_pku = drug_pku_n["PEGVALIASE"] - n_both_pku
    n_sap_only_pku = drug_pku_n["SAPROPTERIN"] - n_both_pku

    # 2. Compute all MedDRA composite counts across all strata
    rows: list[dict[str, Any]] = []
    endpoint_meta: dict[str, dict[str, int]] = {}

    for ep_name, ep_spec in MEDDRA_COMPOSITES.items():
        rx_clause = or_clause("patient.reaction.reactionmeddrapt.exact", ep_spec["terms"])
        ep_global = faers_total(rx_clause)
        ep_pku = faers_total(f"{pku_clause} AND {rx_clause}")
        ep_both_pku = faers_total(f"{peg_c} AND {sap_c} AND {pku_clause} AND {rx_clause}")

        ep_drug_global: dict[str, int] = {}
        ep_drug_pku: dict[str, int] = {}
        for d in DRUGS:
            dc = drug_clause(d["generic_exact"])
            ep_drug_global[d["key"]] = faers_total(f"{dc} AND {rx_clause}")
            ep_drug_pku[d["key"]] = faers_total(f"{dc} AND {pku_clause} AND {rx_clause}")

        endpoint_meta[ep_name] = {
            "global_events": ep_global,
            "pku_stratum_events": ep_pku,
            "both_peg_sap_pku_events": ep_both_pku,
        }

        def add_row(stratum: str, family: str, drug_label: str, comparator: str, a: int, b: int, c: int, d_cell: int) -> None:
            assert min(a, b, c, d_cell) >= 0, f"Negative 2x2 cell in {stratum}/{drug_label}/{ep_name}: {(a,b,c,d_cell)}"
            ror, lo, hi, haldane = ror_wald_ci95(a, b, c, d_cell)
            p_dec = fisher_exact_two_sided_decimal(a, b, c, d_cell)
            rows.append(
                {
                    "stratum": stratum,
                    "bh_family": family,
                    "drug": drug_label,
                    "comparator": comparator,
                    "endpoint": ep_name,
                    "endpoint_role": ep_spec["role"],
                    "meddra_pt_terms": "; ".join(ep_spec["terms"]),
                    "a": a,
                    "b": b,
                    "c": c,
                    "d": d_cell,
                    "n_total": a + b + c + d_cell,
                    "event_rate_drug_pct": round(100.0 * a / max(1, a + b), 2),
                    "event_rate_comp_pct": round(100.0 * c / max(1, c + d_cell), 2),
                    "ror": round(ror, 3),
                    "ci95_low": round(lo, 3),
                    "ci95_high": round(hi, 3),
                    "haldane_applied": haldane,
                    "fisher_p_str": format_decimal_p(p_dec),
                    "_p_dec": p_dec,
                }
            )

        # Family A: Direct mutually exclusive PKU head-to-head (Pegvaliase-only vs Sapropterin-only in PKU stratum)
        a_h2h = ep_drug_pku["PEGVALIASE"] - ep_both_pku
        b_h2h = n_peg_only_pku - a_h2h
        c_h2h = ep_drug_pku["SAPROPTERIN"] - ep_both_pku
        d_h2h = n_sap_only_pku - c_h2h
        add_row(
            "PKU_HeadToHead_Exclusive",
            "PKU_HeadToHead_Exclusive",
            "PEGVALIASE-PQPZ",
            "SAPROPTERIN DIHYDROCHLORIDE (PKU-exclusive)",
            a_h2h, b_h2h, c_h2h, d_h2h,
        )

        # Family B: Within PKU indication stratum (each drug vs remaining PKU stratum)
        for d in DRUGS:
            dk = d["key"]
            a_p = ep_drug_pku[dk]
            b_p = drug_pku_n[dk] - a_p
            c_p = ep_pku - a_p
            d_p = (n_pku - drug_pku_n[dk]) - c_p
            add_row(
                "PKU_Indication_Stratum",
                f"PKU_Stratum_{dk}",
                d["generic_exact"],
                "Other_PKU_Stratum_Reports",
                a_p, b_p, c_p, d_p,
            )

        # Family C: Global FAERS (each drug vs all other FAERS reports)
        for d in DRUGS:
            dk = d["key"]
            a_g = ep_drug_global[dk]
            b_g = drug_global_n[dk] - a_g
            c_g = ep_global - a_g
            d_g = (n_global - drug_global_n[dk]) - c_g
            add_row(
                "Global_FAERS",
                f"Global_FAERS_{dk}",
                d["generic_exact"],
                "All_Other_Global_FAERS",
                a_g, b_g, c_g, d_g,
            )

    # 3. Apply Benjamini-Hochberg FDR separately across each bh_family
    families = sorted({r["bh_family"] for r in rows})
    for fam in families:
        idxs = [i for i, r in enumerate(rows) if r["bh_family"] == fam]
        q_decs = bh_adjust_decimal([rows[i]["_p_dec"] for i in idxs])
        for i, qd in zip(idxs, q_decs):
            rows[i]["bh_q_str"] = format_decimal_p(qd)

    for r in rows:
        del r["_p_dec"]

    # Sort cleanly by stratum, drug, endpoint order
    ep_order = {k: i for i, k in enumerate(MEDDRA_COMPOSITES.keys())}
    st_order = {"PKU_HeadToHead_Exclusive": 0, "PKU_Indication_Stratum": 1, "Global_FAERS": 2}
    rows.sort(key=lambda r: (st_order[r["stratum"]], r["drug"], ep_order[r["endpoint"]]))

    # 4. Temporal year-stratified reporting audit (2018-2026) for Weber/notoriety check
    yearly_audit: dict[str, dict[str, int]] = {}
    anaph_clause = or_clause("patient.reaction.reactionmeddrapt.exact", MEDDRA_COMPOSITES["Anaphylaxis_Strict"]["terms"])
    for yr in range(2018, 2027):
        dr = f"receivedate:[{yr}0101 TO {yr}1231]"
        yearly_audit[str(yr)] = {
            "pegvaliase_all": faers_total(f"{peg_c} AND {dr}"),
            "pegvaliase_anaphylaxis": faers_total(f"{peg_c} AND {anaph_clause} AND {dr}"),
            "sapropterin_all": faers_total(f"{sap_c} AND {dr}"),
            "sapropterin_anaphylaxis": faers_total(f"{sap_c} AND {anaph_clause} AND {dr}"),
            "sepiapterin_all": faers_total(f'{drug_clause("SEPIAPTERIN")} AND {dr}'),
        }

    # 5. Live OpenFDA Drug Label Audit
    label_rows = run_label_audit()

    # 6. Write outputs
    def write_csv(path: Path, data: list[dict[str, Any]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0].keys()))
            w.writeheader()
            w.writerows(data)

    write_csv(ROOT / "faers_pku_results.csv", rows)
    write_csv(ROOT / "faers_pku_label_audit.csv", label_rows)

    audit_obj = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": "OpenFDA /drug/event.json and /drug/label.json (live query)",
        "denominators": {
            "global_faers_total_reports": n_global,
            "pku_indication_stratum_total_reports": n_pku,
            "pku_indication_terms_exact": PKU_INDICATION_TERMS,
            "drug_global_reports": drug_global_n,
            "drug_pku_stratum_reports": drug_pku_n,
            "pegvaliase_sapropterin_co_reported_global": n_both_global,
            "pegvaliase_sapropterin_co_reported_pku": n_both_pku,
            "pegvaliase_exclusive_pku_n": n_peg_only_pku,
            "sapropterin_exclusive_pku_n": n_sap_only_pku,
        },
        "pku_indication_casing_audit": pku_indication_casing_audit,
        "endpoint_background_counts": endpoint_meta,
        "temporal_yearly_audit_2018_2026": yearly_audit,
        "epistemology_caveats": [
            "OpenFDA FAERS counts reflect spontaneous individual case safety reports (ICSRs), not deduplicated unique patients or clinical incidence.",
            "Case-complete PKU indication querying includes both Title Case and ALL-CAPS MedDRA indication strings observed in FAERS.",
            "Pegvaliase-pqpz carries an FDA Boxed Warning and mandatory REMS program for anaphylaxis, introducing notoriety and stimulated reporting bias.",
            "Sepiapterin (Sephience) reflects early post-marketing launch volume (Weber effect window); low counts preclude stable safety inference.",
            "Head-to-head PKU comparison excludes co-reported Pegvaliase + Sapropterin ICSRs to guarantee strict 2x2 mutual exclusivity.",
        ],
    }
    (ROOT / "faers_pku_audit.json").write_text(json.dumps(audit_obj, indent=2) + "\n", encoding="utf-8")

    print(f"[DONE] Global FAERS={n_global:,} | PKU stratum={n_pku:,} | Peg-only PKU={n_peg_only_pku:,} | Sap-only PKU={n_sap_only_pku:,} | Co-reported PKU={n_both_pku:,}")
    print("\n--- Head-to-Head Exclusive PKU Comparator (Pegvaliase vs Sapropterin) ---")
    for r in rows:
        if r["stratum"] == "PKU_HeadToHead_Exclusive":
            print(
                f"  {r['endpoint']:28s} | a={r['a']:4d} b={r['b']:4d} c={r['c']:4d} d={r['d']:4d} | "
                f"rate={r['event_rate_drug_pct']:5.2f}% vs {r['event_rate_comp_pct']:5.2f}% | "
                f"ROR={r['ror']:7.2f} ({r['ci95_low']:.2f}-{r['ci95_high']:.2f}) | p={r['fisher_p_str']} q={r['bh_q_str']}"
            )
    print("\n--- Global FAERS Summary (Anaphylaxis & Hypersensitivity) ---")
    for r in rows:
        if r["stratum"] == "Global_FAERS" and r["endpoint"] in ("Anaphylaxis_Strict", "Hypersensitivity_Angioedema", "Gastrointestinal_Common"):
            print(
                f"  {r['drug']:28s} | {r['endpoint']:27s} | a={r['a']:4d}/{r['a']+r['b']:5d} ({r['event_rate_drug_pct']:5.2f}%) | "
                f"ROR={r['ror']:7.2f} ({r['ci95_low']:.2f}-{r['ci95_high']:.2f}) | p={r['fisher_p_str']}"
            )
    print("\n--- FDA Label Audit ---")
    for lr in label_rows:
        print(f"  {lr['generic_name_exact']:28s} | brand={lr['brand_name']} | Boxed={lr['has_boxed_warning']} | anaph={lr['kw_anaphylaxis']} REMS={lr['kw_rems']} epi={lr['kw_epinephrine']}")


if __name__ == "__main__":
    main()
