#!/usr/bin/env python3
"""Generate 4 Publication-Grade 300-DPI Figures for the Human SLC6A19 Allosteric Study.

Reads strictly from tracked empirical CSV and JSON outputs, using
relative Path(__file__).resolve().parent resolution (zero hardcoded local paths).

Outputs (in figures/):
  - Figure1_SLC6A19_Allosteric_vs_Substrate_Geometry.png
  - Figure2_Hartnup_Variants_and_Partner_Interface_3D.png
  - Figure3_PKU_FAERS_Anaphylaxis_and_Pipeline.png
  - Figure4_SLC6A19_Allosteric_Analogs_RDKit.png
"""

from __future__ import annotations

import csv
import io
import json
from collections import Counter
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.ticker as mticker
import numpy as np
from PIL import Image
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT / "figures"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.color": "#1e293b",
        "ytick.color": "#1e293b",
        "text.color": "#0f172a",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.dpi": 300,
        "savefig.facecolor": "white",
    }
)


def read_csv(name: str) -> list[dict[str, str]]:
    with (ROOT / name).open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def read_json(name: str) -> dict[str, Any]:
    return json.loads((ROOT / name).read_text(encoding="utf-8"))


def make_figure1() -> None:
    """Figure 1: Ligand burial across 11 complexes (A) + gating-helix RMSD across states (B)."""
    rows = read_csv("slc6a19_sasa_summary.csv")
    lig_rows = [r for r in rows if r["ligand_id"]]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6), gridspec_kw={"width_ratios": [1.18, 1.0]})

    # --- Panel A: Ligand BSA and % Buried ---
    order_ids = ["36XI", "36XF", "36XH", "36XE", "9KXV", "9KXU", "9KXT", "34OH", "9VA2", "34OE", "34OD"]
    rmap = {r["pdb_id"]: r for r in lig_rows}
    ordered = [rmap[pid] for pid in order_ids]

    series_colors = {
        "Pfizer_Allosteric": "#0f766e",
        "Tokyo_MT_Allosteric": "#3730a3",
        "Aarhus_DANDRITE": "#d97706",
        "SUSTech_Yan": "#b45309",
    }
    labels = [f"{r['pdb_id']}  {r['ligand_name'].replace('_', ' ')} ({r['ligand_id']})" for r in ordered]
    bsas = [float(r["bsa_total_A2"]) for r in ordered]
    pcts = [float(r["pct_lig_buried"]) for r in ordered]
    frees = [float(r["sasa_lig_free_A2"]) for r in ordered]
    colors = [series_colors.get(r["series"], "#475569") for r in ordered]

    y = np.arange(len(ordered))[::-1]
    # Background free SASA outline bar (light gray) + foreground BSA bar
    ax1.barh(y, frees, height=0.66, color="#e2e8f0", edgecolor="#cbd5e1", linewidth=0.7, label="Free ligand SASA")
    ax1.barh(y, bsas, height=0.66, color=colors, edgecolor="#0f172a", linewidth=0.6, alpha=0.92)

    for yi, bsa, free, pct, r in zip(y, bsas, frees, pcts, ordered):
        d_phe = float(r["centroid_dist_to_PHE_9VA2_A"])
        suffix = f"{bsa:.1f} Å² ({pct:.1f}%)"
        if r["pdb_id"] == "9KXV":
            suffix += " · 31.3 Å² exposed"
        ax1.text(max(free, bsa) + 8, yi, suffix, va="center", ha="left", fontsize=8.0, fontweight="medium", color="#0f172a")

    ax1.axhline(3.5, color="#64748b", linestyle="--", linewidth=0.9, alpha=0.7)
    ax1.text(850, 8.8, "Allosteric Vestibule\n(12.7–13.8 Å from Phe)", ha="right", va="center", fontsize=8.0,
             color="#1e293b", bbox=dict(boxstyle="round,pad=0.32", facecolor="#f0fdfa", edgecolor="#0f766e", alpha=0.92))
    ax1.text(850, 2.2, "Orthosteric S1 Site\n(0.0–1.9 Å from Phe)", ha="right", va="center", fontsize=8.0,
             color="#78350f", bbox=dict(boxstyle="round,pad=0.32", facecolor="#fffbeb", edgecolor="#d97706", alpha=0.92))

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.4)
    ax1.set_xlim(0, 865)
    ax1.set_ylim(-0.65, len(ordered) - 0.35)
    ax1.set_xlabel("Solvent-Accessible / Buried Surface Area (Å², 160-pt Fibonacci SASA)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Allosteric Inhibitor vs. Orthosteric Substrate Burial", loc="left", fontsize=10.5, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5, color="#94a3b8")
    ax1.set_axisbelow(True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    leg_patches = [
        mpatches.Patch(color="#0f766e", label="Pfizer Allosteric (36XE–36XI)"),
        mpatches.Patch(color="#3730a3", label="Tokyo/MT Allosteric (9KXT–9KXV)"),
        mpatches.Patch(color="#d97706", label="Orthosteric Substrates (34OD–34OH, 9VA2)"),
        mpatches.Patch(facecolor="#e2e8f0", edgecolor="#cbd5e1", label="Unburied Free SASA"),
    ]
    ax1.legend(
        handles=leg_patches, loc="upper center", bbox_to_anchor=(0.48, -0.14),
        ncol=2, fontsize=7.8, frameon=True, framealpha=0.95, edgecolor="#cbd5e1",
    )

    # --- Panel B: Gating-Helix C-alpha RMSD Heatmap relative to 36XI ---
    state_specs = [
        ("36XF", "36XF (CB3, Allosteric)"),
        ("9KXT", "9KXT (MT Cpd1, Allosteric)"),
        ("9KXV", "9KXV (MT Cpd3, Allosteric)"),
        ("34OD", "34OD (Ala, Occluded)"),
        ("34OH", "34OH (Trp, Occluded)"),
        ("9VA2", "9VA2 (Phe, Occluded)"),
        ("34OA", "34OA (Apo–CLTRN)"),
        ("34OC", "34OC (Apo–ACE2)"),
        ("9LSZ", "9LSZ (Inward-Open Apo)"),
    ]
    all_map = {r["pdb_id"]: r for r in rows}
    cols = [
        ("scaffold_rmsd_vs_36XI_A", "Scaffold\n(TM3/4/8/9)"),
        ("tm1a_rmsd_vs_36XI_A", "TM1a\n(39–51)"),
        ("tm1b_rmsd_vs_36XI_A", "TM1b\n(56–68)"),
        ("tm6a_rmsd_vs_36XI_A", "TM6a\n(266–280)"),
        ("tm6b_rmsd_vs_36XI_A", "TM6b\n(287–298)"),
        ("tm10_rmsd_vs_36XI_A", "TM10\n(491–520)"),
    ]
    mat = np.array([[float(all_map[pid][c[0]]) for c in cols] for pid, _ in state_specs], dtype=np.float64)

    im = ax2.imshow(mat, cmap="YlOrRd", aspect="auto", vmin=0.0, vmax=6.2)
    ax2.set_xticks(np.arange(len(cols)))
    ax2.set_xticklabels([c[1] for c in cols], fontsize=8.3, fontweight="medium")
    ax2.set_yticks(np.arange(len(state_specs)))
    ax2.set_yticklabels([lbl for _, lbl in state_specs], fontsize=8.5)
    ax2.set_title("B. Gating-Helix Cα RMSD vs. 36XI (Scaffold-Aligned)", loc="left", fontsize=10.5, fontweight="bold", pad=10)

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt_c = "white" if val >= 3.6 else "#0f172a"
            ax2.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=8.3, fontweight="bold" if val >= 2.0 else "normal", color=txt_c)

    # Highlight state separators
    ax2.axhline(2.5, color="#334155", linewidth=1.0, linestyle="--", alpha=0.6)
    ax2.axhline(5.5, color="#334155", linewidth=1.0, linestyle="--", alpha=0.6)
    ax2.axhline(7.5, color="#991b1b", linewidth=1.2, linestyle="-", alpha=0.8)

    cbar = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.03)
    cbar.set_label("Cα RMSD relative to 36XI (Å)", fontsize=8.6)
    cbar.ax.tick_params(labelsize=8.0)

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "Figure1_SLC6A19_Allosteric_vs_Substrate_Geometry.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figure2() -> None:
    """Figure 2: ClinVar Hartnup 3D distances (A) + Collectrin vs ACE2 partner interface (B)."""
    h_rows = read_csv("slc6a19_hartnup_3d.csv")
    audit = read_json("slc6a19_forensics_audit.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 6.2), gridspec_kw={"width_ratios": [1.32, 1.0]})

    # --- Panel A: ClinVar Hartnup Missense Distances ---
    # Sort by tier (Strict first) then min distance across 36XI/9KXV/PHE
    strict = [r for r in h_rows if r["classification_tier"] == "Strict_P_LP"]
    confl = [r for r in h_rows if r["classification_tier"] != "Strict_P_LP"]
    strict.sort(key=lambda r: min(float(r["dist_A1DLZ_36XI_A"]), float(r["dist_A1L6W_9KXV_A"]), float(r["dist_PHE_9VA2_A"])))
    confl.sort(key=lambda r: min(float(r["dist_A1DLZ_36XI_A"]), float(r["dist_A1L6W_9KXV_A"]), float(r["dist_PHE_9VA2_A"])))
    ordered = strict + confl

    y = np.arange(len(ordered))[::-1]
    ylabels = [
        f"{r['hgvs_p']} ({r['tm_region']}){' *' if r['classification_tier'] != 'Strict_P_LP' else ''}"
        for r in ordered
    ]

    d_36xi = [float(r["dist_A1DLZ_36XI_A"]) for r in ordered]
    d_9kxv = [float(r["dist_A1L6W_9KXV_A"]) for r in ordered]
    d_phe = [float(r["dist_PHE_9VA2_A"]) for r in ordered]
    d_ace = [float(r["dist_ACE2_34OC_A"]) for r in ordered]

    for yi, v1, v2, v3, v4 in zip(y, d_36xi, d_9kxv, d_phe, d_ace):
        ax1.plot([min(v1, v2, v3, v4), max(v1, v2, v3, v4)], [yi, yi], color="#cbd5e1", linewidth=1.2, zorder=1)

    ax1.scatter(d_36xi, y, s=56, color="#0f766e", marker="o", edgecolor="white", linewidth=0.5, label="36XI Allosteric (A1DLZ)", zorder=4)
    ax1.scatter(d_9kxv, y, s=56, color="#3730a3", marker="D", edgecolor="white", linewidth=0.5, label="9KXV Allosteric (A1L6W)", zorder=4)
    ax1.scatter(d_phe, y, s=62, color="#d97706", marker="^", edgecolor="white", linewidth=0.5, label="9VA2 Orthosteric (PHE)", zorder=4)
    ax1.scatter(d_ace, y, s=46, color="#64748b", marker="s", edgecolor="white", linewidth=0.5, alpha=0.8, label="34OC Partner (ACE2)", zorder=3)

    ax1.axvline(6.0, color="#b91c1c", linestyle="--", linewidth=1.1, alpha=0.8)
    ax1.axvspan(0, 6.0, color="#fef2f2", alpha=0.55, zorder=0)
    ax1.text(0.5, 1.3, "≤6.0 Å\ndirect\ncontact", color="#991b1b", fontsize=7.5, fontweight="bold", va="center", ha="left")

    # Separate Strict P/LP (top 9) vs Conflicting with P/LP submission (bottom 7)
    sep_y = len(confl) - 0.5
    ax1.axhline(sep_y, color="#334155", linestyle=":", linewidth=1.0, alpha=0.8)
    ax1.text(0.6, sep_y + 0.18, "Strict Aggregate P/LP (n = 9)", ha="left", va="bottom", fontsize=7.4, color="#0f172a", fontweight="bold")
    ax1.text(44.2, sep_y - 0.22, "*Conflicting w/ ≥1 P/LP submission (n = 7)", ha="right", va="top", fontsize=7.4, color="#475569", style="italic")

    # Annotate Arg57 direct contact (3.45 A CA-O1 to 9KXV) with upward arc clearing 36XI/PHE markers
    ax1.annotate("Arg57: 3.45 Å (CA–O1) to 9KXV · 5.78 Å to 36XI", xy=(3.45, y[0]), xytext=(10.5, y[0] + 0.42),
                 arrowprops=dict(arrowstyle="->", color="#3730a3", lw=0.95, connectionstyle="arc3,rad=+0.12"),
                 fontsize=7.4, color="#1e1b4b", fontweight="bold", va="center")

    ax1.set_yticks(y)
    ax1.set_yticklabels(ylabels, fontsize=8.2)
    ax1.set_xlim(0, 45)
    ax1.set_ylim(-0.75, len(ordered) + 0.45)
    ax1.set_xlabel("Wild-Type Minimum Heavy-Atom Distance (Å)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. ClinVar Hartnup Disorder Missense Mapping (NM_001003841.3)", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.50, -0.15), ncol=2, fontsize=7.6, frameon=True, framealpha=0.96, edgecolor="#cbd5e1")

    # --- Panel B: Collectrin (34OA) vs ACE2 (34OC) Interface Comparison ---
    pc = audit["partner_interface_34OA_vs_34OC"]
    clt = pc["collectrin_34OA_AC"]
    ace = pc["ace2_34OC_AC"]

    # Regional contact count breakdown across SLC6A19 domains + clear top callout strip
    reg_order = ["TM3", "EL2", "TM4", "IL2", "EL4", "IL4"]
    clt_regs = Counter(r["region"] for r in clt["slc6a19_contact_residues"])
    ace_regs = Counter(r["region"] for r in ace["slc6a19_contact_residues"])

    x = np.arange(len(reg_order))
    w = 0.36
    b1 = ax2.bar(x - w / 2, [clt_regs.get(rg, 0) for rg in reg_order], width=w, color="#0f766e", edgecolor="#0f172a", linewidth=0.6, label=f"Collectrin (34OA, Renal): {clt['n_slc6a19_contact_res_4p5A']} res")
    b2 = ax2.bar(x + w / 2, [ace_regs.get(rg, 0) for rg in reg_order], width=w, color="#2563eb", edgecolor="#0f172a", linewidth=0.6, label=f"ACE2 (34OC, Intestinal): {ace['n_slc6a19_contact_res_4p5A']} res")

    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            if h > 0:
                ax2.text(bar.get_x() + bar.get_width() / 2, h + 0.25, f"{int(h)}", ha="center", va="bottom", fontsize=8.3, fontweight="bold")

    ax2.set_xticks(x)
    ax2.set_xticklabels(reg_order, fontsize=8.8, fontweight="medium")
    ax2.set_ylim(0, 17.5)
    ax2.set_yticks([0, 2, 4, 6, 8, 10, 12])
    ax2.set_ylabel("SLC6A19 Interface Contact Residues (≤4.5 Å)", fontsize=9.2, fontweight="bold")
    ax2.set_xlabel("SLC6A19 Structural Domain", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Renal Collectrin (34OA) vs. Intestinal ACE2 (34OC) Interface", loc="left", fontsize=10.3, fontweight="bold", pad=10)
    ax2.grid(axis="y", linestyle=":", alpha=0.5, color="#94a3b8")
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.50, -0.15), ncol=2, fontsize=7.6, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    # Summary quantitative callout box cleanly above ALL bars (max bar height = 10)
    summary_txt = (
        f"Mean Interface BSA (160-pt Fibonacci SASA):\n"
        f"  • Collectrin (34OA A–C): {clt['bsa_interface_mean_A2']:.1f} Å² (B–D: {pc['collectrin_34OA_BD_mean_bsa_A2']:.1f} Å²)\n"
        f"  • ACE2 (34OC A–C):       {ace['bsa_interface_mean_A2']:.1f} Å² (B–D: {pc['ace2_34OC_BD_mean_bsa_A2']:.1f} Å²)\n"
        f"  • ΔBSA (CLTRN vs ACE2): +{clt['bsa_interface_mean_A2'] - ace['bsa_interface_mean_A2']:.1f} Å² (+10.1%)\n"
        f"Conserved Footprint: 28/32 shared SLC6A19 res (Jaccard = {pc['jaccard_slc6a19_interface']:.3f})\n"
        f"  • CLTRN-only: 158, 353, 456   |   ACE2-only: 218"
    )
    ax2.text(
        0.50, 0.97, summary_txt, transform=ax2.transAxes, ha="center", va="top", fontsize=7.5,
        family="monospace", color="#0f172a",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#f8fafc", edgecolor="#64748b", linewidth=0.9),
    )

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "Figure2_Hartnup_Variants_and_Partner_Interface_3D.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figure3() -> None:
    """Figure 3: PKU FAERS disproportionality forest plot (A) + deduplicated clinical pipeline (B)."""
    f_rows = read_csv("faers_pku_results.csv")
    ct_rows = read_csv("slc6a19_clinical_trials.csv")
    ct_sum = read_json("slc6a19_clinical_trials_summary.json")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14.0, 5.5), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # --- Panel A: Log-scale Forest Plot ---
    endpoints = [
        ("Injection_Site_Reactions", "Injection-Site\nReactions"),
        ("Anaphylaxis_Strict", "Anaphylaxis\n(Strict)"),
        ("Arthralgia_Musculoskeletal", "Arthralgia /\nMusculoskeletal"),
        ("Hypersensitivity_Angioedema", "Hypersensitivity /\nAngioedema"),
        ("Gastrointestinal_Common", "GI Common\n(Neg. Control)"),
    ]
    h2h = {r["endpoint"]: r for r in f_rows if r["stratum"] == "PKU_HeadToHead_Exclusive"}
    gl_peg = {r["endpoint"]: r for r in f_rows if r["stratum"] == "Global_FAERS" and r["drug"] == "PEGVALIASE-PQPZ"}
    gl_sap = {r["endpoint"]: r for r in f_rows if r["stratum"] == "Global_FAERS" and r["drug"] == "SAPROPTERIN DIHYDROCHLORIDE"}

    y_base = np.arange(len(endpoints))[::-1] * 1.0
    offsets = [0.22, 0.0, -0.22]
    series_cfg = [
        (h2h, "#b91c1c", "o", "Pegvaliase vs. Sapropterin (PKU-Exclusive)"),
        (gl_peg, "#0f766e", "s", "Pegvaliase vs. Global FAERS (N = 21.05M)"),
        (gl_sap, "#2563eb", "^", "Sapropterin vs. Global FAERS (N = 21.05M)"),
    ]

    ax1.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, alpha=0.8)
    ax1.axhspan(-0.45, 0.45, color="#f1f5f9", alpha=0.7, zorder=0)

    for (dmap, col, mk, lbl), dy in zip(series_cfg, offsets):
        for yi, (ep_key, _) in zip(y_base, endpoints):
            r = dmap[ep_key]
            ror = float(r["ror"])
            lo = float(r["ci95_low"])
            hi = float(r["ci95_high"])
            ax1.errorbar(
                ror, yi + dy,
                xerr=[[max(1e-6, ror - lo)], [max(1e-6, hi - ror)]],
                fmt=mk, color=col, ecolor=col, elinewidth=1.4, capsize=2.8, markersize=5.8,
                label=lbl if yi == y_base[0] else None, zorder=4,
            )
            if col == "#b91c1c":
                ax1.text(
                    720, yi + 0.14,
                    f"H2H ROR {ror:.2f} ({lo:.2f}–{hi:.2f})",
                    ha="left", va="center", fontsize=7.4, fontweight="bold", color="#7f1d1d",
                )
            elif col == "#0f766e":
                ax1.text(
                    720, yi - 0.14,
                    f"Glob Peg {ror:.2f} | Sap {float(gl_sap[ep_key]['ror']):.2f}",
                    ha="left", va="center", fontsize=7.1, color="#1e293b",
                )

    ax1.set_xscale("log")
    ax1.set_xlim(0.25, 32000)
    ax1.set_ylim(-0.62, 4.55)
    ax1.set_xticks([0.5, 1, 2, 5, 10, 50, 200, 600])
    ax1.set_xticklabels(["0.5", "1", "2", "5", "10", "50", "200", "600"], fontsize=8.2)
    minor_ticks_le_600 = [
        0.3, 0.4, 0.6, 0.7, 0.8, 0.9,
        3, 4, 6, 7, 8, 9,
        20, 30, 40, 60, 70, 80, 90, 100,
        300, 400, 500,
    ]
    ax1.xaxis.set_minor_locator(mticker.FixedLocator(minor_ticks_le_600))
    ax1.xaxis.set_minor_formatter(mticker.NullFormatter())
    ax1.set_yticks(y_base)
    ax1.set_yticklabels([lbl for _, lbl in endpoints], fontsize=8.4, fontweight="medium")
    ax1.set_xlabel("Reporting Odds Ratio (ROR, log scale, 95% Wald CI)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Indication-Stratified & Global OpenFDA FAERS Disproportionality", loc="left", fontsize=10.2, fontweight="bold", pad=10)
    ax1.grid(axis="x", linestyle=":", alpha=0.5, color="#94a3b8")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=1, fontsize=7.6, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    # --- Panel B: Deduplicated PKU / SLC6A19 Clinical Trial Pipeline ---
    mech_specs = [
        ("SLC6A19_Allosteric_Inhibitor", "SLC6A19 Inhibitors\n(Repinatrabit, GenSci144)"),
        ("BH4_Precursor_Sepiapterin", "Sepiapterin\n(Dual-Action BH4 Precursor)"),
        ("Enzyme_Substitution_Pegvaliase", "Pegvaliase-pqpz\n(SC Enzyme Substitution)"),
        ("BH4_Cofactor_Sapropterin", "Sapropterin\n(Oral BH4 Cofactor)"),
    ]
    phase_buckets = [
        ("Phase 1 / 1–2", {"Phase 1", "Phase 1 / Phase 2"}, "#0ea5e9"),
        ("Phase 2 / 2–3", {"Phase 2", "Phase 2 / Phase 3"}, "#6366f1"),
        ("Phase 3", {"Phase 3"}, "#0f766e"),
        ("Phase 4 / Obs / N/A", {"Phase 4", "N/A", "NA_or_Observational"}, "#94a3b8"),
    ]

    yb = np.arange(len(mech_specs))[::-1]
    lefts = np.zeros(len(mech_specs), dtype=np.float64)
    for b_lbl, pset, bcol in phase_buckets:
        vals = []
        for mkey, _ in mech_specs:
            cnt = sum(1 for r in ct_rows if r["mechanism_class"] == mkey and r["phase"] in pset)
            vals.append(cnt)
        vals_arr = np.array(vals, dtype=np.float64)
        ax2.barh(yb, vals_arr, left=lefts, height=0.56, color=bcol, edgecolor="#0f172a", linewidth=0.5, label=b_lbl)
        for yi, v, lf in zip(yb, vals_arr, lefts):
            if v >= 2:
                ax2.text(lf + v / 2, yi, f"{int(v)}", ha="center", va="center", fontsize=8.0, fontweight="bold",
                         color="white" if bcol in ("#6366f1", "#0f766e") else "#0f172a")
        lefts += vals_arr

    bm = ct_sum["breakdown_by_mechanism"]
    for yi, (mkey, _) in zip(yb, mech_specs):
        info = bm[mkey]
        tot = info["n_trials"]
        act = info["enrollment_actual_sum"]
        est = info["enrollment_estimated_sum"]
        unspec = info.get("enrollment_unspecified_type_sum", 0)
        enr_str = (
            f"n={tot}  (Act: {act:,}; Est: {est:,}; Unspec: {unspec:,})"
            if unspec > 0
            else f"n={tot}  (Actual: {act:,}; Est: {est:,})"
        )
        ax2.text(tot + 0.8, yi, enr_str, va="center", ha="left", fontsize=7.5, fontweight="medium", color="#0f172a")

    ax2.set_yticks(yb)
    ax2.set_yticklabels([lbl for _, lbl in mech_specs], fontsize=8.4)
    ax2.set_xlim(0, 75)
    ax2.set_xlabel(f"Deduplicated ClinicalTrials.gov Studies (N = {ct_sum['total_verified_included_trials']} Verified)", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. PKU & SLC6A19 Clinical Trial Landscape by Mechanism & Phase", loc="left", fontsize=10.2, fontweight="bold", pad=10)
    ax2.grid(axis="x", linestyle=":", alpha=0.5, color="#94a3b8")
    ax2.set_axisbelow(True)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(loc="upper right", fontsize=7.6, frameon=True, framealpha=0.95, edgecolor="#cbd5e1")

    fig.tight_layout(w_pad=2.2)
    fig.savefig(FIG_DIR / "Figure3_PKU_FAERS_Anaphylaxis_and_Pipeline.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def render_mol_image(smiles: str, width: int = 560, height: int = 340) -> Image.Image:
    mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2.2
    opts.minFontSize = 15
    opts.padding = 0.08
    opts.updateAtomPalette({16: (0.72, 0.53, 0.04)})  # Dark goldenrod sulfur for crisp white-bg contrast
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText()))


def make_figure4() -> None:
    """Figure 4: 2x4 RDKit 2D structure grid of the 8 unassayed peripherally restricted analog hypotheses."""
    analogs = read_csv("slc6a19_analogs_rdkit.csv")
    assert len(analogs) == 8

    fig, axes = plt.subplots(2, 4, figsize=(16.4, 8.8))
    fig.suptitle(
        "Unassayed Peripherally Restricted SLC6A19 Allosteric Analog Hypotheses (0 PAINS · 0 Brenk · 0 Lipinski Violations)",
        fontsize=12.4, fontweight="bold", y=0.985, color="#0f172a",
    )

    for idx, r in enumerate(analogs):
        ax = axes[idx // 4, idx % 4]
        img = render_mol_image(r["canonical_isomeric_smiles"], width=580, height=350)
        ax.imshow(img)
        ax.set_xticks([])
        ax.set_yticks([])

        is_a = r["parent_pdb"] == "36XI"
        border_col = "#0f766e" if is_a else "#3730a3"
        bg_hdr = "#f0fdfa" if is_a else "#eef2ff"
        for sp in ax.spines.values():
            sp.set_edgecolor(border_col)
            sp.set_linewidth(1.3)

        ser_tag = "Series A (36XI / A1DLZ)" if is_a else "Series B (9KXT / A1L6U)"
        ax.set_title(
            f"{r['analog_id']}  ·  {ser_tag}",
            fontsize=9.6, fontweight="bold", color=border_col, pad=7,
            bbox=dict(boxstyle="round,pad=0.25", facecolor=bg_hdr, edgecolor=border_col, linewidth=0.8),
        )

        # Clean data badge below molecule (8.6 pt crisp monospace)
        cip = r["cip_stereocenters"]
        cip_lbl = "Chiral (S)" if ":S" in cip else ("Chiral (R)" if ":R" in cip else "Achiral")
        badge = (
            f"MW {float(r['mw']):.1f} | cLogP {float(r['clogp']):.2f} | QED {float(r['qed']):.2f}\n"
            f"TPSA {float(r['tpsa']):.1f} Å² | HBD {r['hbd']} | MPO {float(r['cns_mpo']):.2f}\n"
            f"Dir/Refit: {r['direct_clashes_2p5A']}/{r['refit_clashes_2p5A']} | 9LSZ: {r['inward_9LSZ_clashes_2p5A']} | {cip_lbl}"
        )
        ax.set_xlabel(badge, fontsize=8.6, family="monospace", labelpad=7, color="#0f172a")

    fig.text(
        0.5, 0.01,
        "Note: All 8 compounds are unsynthesized, unassayed in silico hypotheses superposed via 200-conformer ETKDGv3 + MMFF94 + Kabsch fit; Clashes = heavy-atom contacts <2.50 Å (parent vs. inward-open 9LSZ).",
        ha="center", va="bottom", fontsize=8.5, style="italic", color="#475569",
    )
    fig.tight_layout(rect=[0.0, 0.035, 1.0, 0.948], h_pad=2.0, w_pad=1.2)
    fig.savefig(FIG_DIR / "Figure4_SLC6A19_Allosteric_Analogs_RDKit.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_figure1()
    make_figure2()
    make_figure3()
    make_figure4()
    print("[DONE] Generated 4 300-DPI figures in figures/:")
    for p in sorted(FIG_DIR.glob("Figure*.png")):
        print(f"  {p.name}: {p.stat().st_size:,} bytes")


if __name__ == "__main__":
    main()
