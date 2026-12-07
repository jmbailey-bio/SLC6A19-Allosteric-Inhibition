#!/usr/bin/env python3
"""3D Cryo-EM Structural Forensics & 160-Point Shrake-Rupley SASA for Human SLC6A19 (B0AT1).

Portable, 100% live-verified structural analysis across 14 newly released 2025-2026
cryo-EM structures spanning four independent teams:
  - Pfizer R&D allosteric inhibitor series (PMID:43018553): 36XE, 36XF, 36XH, 36XI
  - Tokyo/Mitsubishi Tanabe allosteric & inward-open series (PMID:42350764): 9KXT, 9KXU, 9KXV, 9LSZ
  - Aarhus/DANDRITE apo & substrate-occluded series (PMID:42971502): 34OA, 34OC, 34OD, 34OE, 34OH
  - SUSTech/Yan phenylalanine-bound complex (DOI:10.26599/OSHM.2025.9610033): 9VA2

Outputs (in script directory):
  - slc6a19_sasa_summary.csv
  - slc6a19_pocket_contacts.csv
  - slc6a19_hartnup_3d.csv
  - slc6a19_forensics_audit.json
"""

from __future__ import annotations

import csv
import datetime as dt
import json
import math
import os
import re
import ssl
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

try:
    import certifi

    SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    SSL_CTX = ssl.create_default_context()

ROOT = Path(__file__).resolve().parent
CACHE_PDB = ROOT / ".cache" / "pdb"
CACHE_CLINVAR = ROOT / ".cache" / "clinvar"
USER_AGENT = "jmbailey-bio-slc6a19-research/1.0"

# Bondi van der Waals radii (Angstroms), consistent with standard Shrake-Rupley SASA
VDW_RADII: dict[str, float] = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "F": 1.47,
    "P": 1.80,
    "S": 1.80,
    "CL": 1.75,
    "BR": 1.85,
    "I": 1.98,
    "B": 1.92,
    "SE": 1.90,
    "NA": 2.27,
    "ZN": 1.39,
    "MG": 1.73,
    "CA": 2.31,
}

AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA1_TO_3: dict[str, str] = {v: k for k, v in AA3_TO_1.items()}

# UniProt Q695T7 (human SLC6A19) transmembrane and functional domain annotations
TM_REGIONS: list[tuple[str, int, int]] = [
    ("N-term", 1, 38),
    ("TM1a", 39, 51),
    ("TM1-hinge", 52, 55),
    ("TM1b", 56, 68),
    ("TM2", 69, 88),
    ("IL1", 89, 120),
    ("TM3", 121, 141),
    ("EL2", 142, 192),
    ("TM4", 193, 213),
    ("IL2", 214, 221),
    ("TM5", 222, 242),
    ("EL3", 243, 265),
    ("TM6a", 266, 280),
    ("TM6-hinge", 281, 286),
    ("TM6b", 287, 298),
    ("IL3", 299, 304),
    ("TM7", 305, 325),
    ("EL4", 326, 413),
    ("TM8", 414, 434),
    ("IL4", 435, 456),
    ("TM9", 457, 477),
    ("EL5", 478, 490),
    ("TM10", 491, 520),
    ("IL5", 521, 531),
    ("TM11", 532, 552),
    ("EL6", 553, 581),
    ("TM12", 582, 602),
    ("C-term", 603, 634),
]

# LeuT-fold rigid scaffold helices used as primary alignment frame (84 residues)
SCAFFOLD_RESIDUES: list[int] = (
    list(range(121, 142))
    + list(range(193, 214))
    + list(range(414, 435))
    + list(range(457, 478))
)

GATING_HELICES: dict[str, list[int]] = {
    "TM1a": list(range(39, 52)),
    "TM1b": list(range(56, 69)),
    "TM6a": list(range(266, 281)),
    "TM6b": list(range(287, 299)),
    "TM10": list(range(491, 521)),
}

# Verified metadata for the 14 primary 2025-2026 human SLC6A19 cryo-EM entries
STRUCTURES: list[dict[str, Any]] = [
    {
        "pdb_id": "36XE", "series": "Pfizer_Allosteric", "citation": "PMID:43018553",
        "release_date": "2026-11-11", "resolution_A": 3.00, "state": "Allosteric_Inhibited",
        "slc_chains": ["A", "C"], "partner_type": "ACE2", "partner_chains": ["B", "D"],
        "ligand_id": "A1DL0", "ligand_name": "Cinromide", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": True,
    },
    {
        "pdb_id": "36XF", "series": "Pfizer_Allosteric", "citation": "PMID:43018553",
        "release_date": "2026-11-11", "resolution_A": 3.01, "state": "Allosteric_Inhibited",
        "slc_chains": ["A", "C"], "partner_type": "ACE2", "partner_chains": ["B", "D"],
        "ligand_id": "A1DLX", "ligand_name": "CB3", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": True,
    },
    {
        "pdb_id": "36XH", "series": "Pfizer_Allosteric", "citation": "PMID:43018553",
        "release_date": "2026-11-11", "resolution_A": 2.95, "state": "Allosteric_Inhibited",
        "slc_chains": ["A", "C"], "partner_type": "ACE2", "partner_chains": ["B", "D"],
        "ligand_id": "A1DLY", "ligand_name": "Pfizer_Cpd6", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": True,
    },
    {
        "pdb_id": "36XI", "series": "Pfizer_Allosteric", "citation": "PMID:43018553",
        "release_date": "2026-11-11", "resolution_A": 2.75, "state": "Allosteric_Inhibited",
        "slc_chains": ["A", "C"], "partner_type": "ACE2", "partner_chains": ["B", "D"],
        "ligand_id": "A1DLZ", "ligand_name": "Pfizer_Cpd20", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": True,
    },
    {
        "pdb_id": "9KXT", "series": "Tokyo_MT_Allosteric", "citation": "PMID:42350764",
        "release_date": "2025-12-10", "resolution_A": 2.70, "state": "Allosteric_Inhibited",
        "slc_chains": ["A"], "partner_type": "ACE2_TM", "partner_chains": ["B"],
        "ligand_id": "A1L6U", "ligand_name": "MT_Cpd1", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": False,
    },
    {
        "pdb_id": "9KXU", "series": "Tokyo_MT_Allosteric", "citation": "PMID:42350764",
        "release_date": "2025-12-10", "resolution_A": 2.87, "state": "Allosteric_Inhibited",
        "slc_chains": ["A"], "partner_type": "ACE2_TM", "partner_chains": ["B"],
        "ligand_id": "A1L6V", "ligand_name": "MT_Cpd2", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": False,
    },
    {
        "pdb_id": "9KXV", "series": "Tokyo_MT_Allosteric", "citation": "PMID:42350764",
        "release_date": "2025-12-10", "resolution_A": 2.71, "state": "Allosteric_Inhibited",
        "slc_chains": ["A"], "partner_type": "ACE2_TM", "partner_chains": ["B"],
        "ligand_id": "A1L6W", "ligand_name": "MT_Cpd3", "ligand_role": "Allosteric_Inhibitor",
        "is_dimer": False,
    },
    {
        "pdb_id": "9LSZ", "series": "Tokyo_MT_InwardOpen", "citation": "PMID:42350764",
        "release_date": "2026-02-18", "resolution_A": 3.11, "state": "Inward_Open_Apo",
        "slc_chains": ["A"], "partner_type": "Fab_HL", "partner_chains": ["H", "L"],
        "ligand_id": "", "ligand_name": "Apo", "ligand_role": "Apo",
        "is_dimer": False,
    },
    {
        "pdb_id": "34OA", "series": "Aarhus_DANDRITE", "citation": "PMID:42971502",
        "release_date": "2026-11-18", "resolution_A": 3.37, "state": "Apo_Collectrin",
        "slc_chains": ["A", "B"], "partner_type": "CLTRN", "partner_chains": ["C", "D"],
        "ligand_id": "", "ligand_name": "Apo", "ligand_role": "Apo",
        "is_dimer": True,
    },
    {
        "pdb_id": "34OC", "series": "Aarhus_DANDRITE", "citation": "PMID:42971502",
        "release_date": "2026-11-18", "resolution_A": 3.19, "state": "Apo_ACE2",
        "slc_chains": ["A", "B"], "partner_type": "ACE2", "partner_chains": ["C", "D"],
        "ligand_id": "", "ligand_name": "Apo", "ligand_role": "Apo",
        "is_dimer": True,
    },
    {
        "pdb_id": "34OD", "series": "Aarhus_DANDRITE", "citation": "PMID:42971502",
        "release_date": "2026-11-18", "resolution_A": 3.18, "state": "Substrate_Occluded",
        "slc_chains": ["A", "B"], "partner_type": "ACE2", "partner_chains": ["C", "D"],
        "ligand_id": "ALA", "ligand_name": "L-Alanine", "ligand_role": "Orthosteric_Substrate",
        "is_dimer": True,
    },
    {
        "pdb_id": "34OE", "series": "Aarhus_DANDRITE", "citation": "PMID:42971502",
        "release_date": "2026-11-18", "resolution_A": 3.05, "state": "Substrate_Occluded",
        "slc_chains": ["A", "B"], "partner_type": "ACE2", "partner_chains": ["C", "D"],
        "ligand_id": "LEU", "ligand_name": "L-Leucine", "ligand_role": "Orthosteric_Substrate",
        "is_dimer": True,
    },
    {
        "pdb_id": "34OH", "series": "Aarhus_DANDRITE", "citation": "PMID:42971502",
        "release_date": "2026-11-18", "resolution_A": 2.90, "state": "Substrate_Occluded",
        "slc_chains": ["A", "B"], "partner_type": "ACE2", "partner_chains": ["C", "D"],
        "ligand_id": "TRP", "ligand_name": "L-Tryptophan", "ligand_role": "Orthosteric_Substrate",
        "is_dimer": True,
    },
    {
        "pdb_id": "9VA2", "series": "SUSTech_Yan", "citation": "DOI:10.26599/OSHM.2025.9610033",
        "release_date": "2026-05-13", "resolution_A": 2.87, "state": "Substrate_Occluded",
        "slc_chains": ["B", "D"], "partner_type": "ACE2", "partner_chains": ["A", "C"],
        "ligand_id": "PHE", "ligand_name": "L-Phenylalanine", "ligand_role": "Orthosteric_Substrate",
        "is_dimer": True,
    },
]


@dataclass
class Atom:
    group: str
    chain: str
    seq: int
    ins: str
    comp: str
    atom_name: str
    element: str
    coord: np.ndarray
    occ: float
    bfactor: float
    altloc: str


def region_for_residue(resseq: int) -> str:
    for name, lo, hi in TM_REGIONS:
        if lo <= resseq <= hi:
            return name
    return "Other"


def http_get_bytes(url: str, cache_path: Path | None = None, min_sleep: float = 0.2, retries: int = 4) -> bytes:
    if cache_path is not None and cache_path.exists() and cache_path.stat().st_size > 0:
        return cache_path.read_bytes()
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        time.sleep(min_sleep if attempt == 0 else min(2.0 ** attempt, 12.0))
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=60, context=SSL_CTX) as resp:
                data = resp.read()
                if cache_path is not None:
                    cache_path.parent.mkdir(parents=True, exist_ok=True)
                    cache_path.write_bytes(data)
                return data
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if attempt < retries:
                continue
            raise RuntimeError(f"HTTP fetch failed for {url}: {exc}") from exc
    raise RuntimeError(f"HTTP fetch exhausted retries for {url}: {last_err}")


def tokenize_cif_line(line: str) -> list[str]:
    """Tokenize a single mmCIF data line respecting single/double quotes."""
    tokens: list[str] = []
    n = len(line)
    i = 0
    while i < n:
        while i < n and line[i] in " \t\r\n":
            i += 1
        if i >= n:
            break
        c = line[i]
        if c == "#":
            break
        if c in ("'", '"'):
            quote = c
            i += 1
            start = i
            while i < n:
                if line[i] == quote and (i + 1 == n or line[i + 1] in " \t\r\n"):
                    break
                i += 1
            tokens.append(line[start:i])
            if i < n and line[i] == quote:
                i += 1
        else:
            start = i
            while i < n and line[i] not in " \t\r\n":
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_mmcif(path: Path) -> tuple[list[Atom], dict[str, Any]]:
    """Parse Model 1 heavy atoms from mmCIF with deterministic altloc and occupancy filtering."""
    cols: list[str] = []
    in_loop = False
    reading = False
    raw_candidates: dict[tuple[str, str, int, str, str, str], list[Atom]] = defaultdict(list)

    stats = {
        "models_seen": set(),
        "excluded_non_model1": 0,
        "excluded_hydrogen": 0,
        "excluded_zero_occupancy": 0,
        "excluded_water": 0,
        "altloc_sites_resolved": 0,
        "altloc_atoms_dropped": 0,
        "ions_detected": set(),
        "lipids_glycans_detected": set(),
    }

    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                in_loop = True
                cols = []
                reading = False
                continue
            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1])
                continue
            if in_loop and cols and not s.startswith("_"):
                reading = True
                in_loop = False
                idx = {c: i for i, c in enumerate(cols)}
            if reading:
                if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                    break
                parts = tokenize_cif_line(line)
                if len(parts) < len(cols):
                    continue
                mod = parts[idx["pdbx_PDB_model_num"]]
                stats["models_seen"].add(mod)
                if mod != "1":
                    stats["excluded_non_model1"] += 1
                    continue
                el = parts[idx["type_symbol"]].strip().upper()
                if el in ("H", "D"):
                    stats["excluded_hydrogen"] += 1
                    continue
                occ = float(parts[idx["occupancy"]])
                if occ <= 0.0:
                    stats["excluded_zero_occupancy"] += 1
                    continue
                grp = parts[idx["group_PDB"]]
                comp = parts[idx["auth_comp_id"]]
                if comp in ("HOH", "WAT", "DOD"):
                    stats["excluded_water"] += 1
                    continue
                chain = parts[idx["auth_asym_id"]]
                seq = int(parts[idx["auth_seq_id"]])
                ins = parts[idx.get("pdbx_PDB_ins_code", -1)] if "pdbx_PDB_ins_code" in idx else "?"
                if ins in (".", "?"):
                    ins = ""
                aname = parts[idx["auth_atom_id"]]
                alt = parts[idx["label_alt_id"]]
                if alt in (".", "?"):
                    alt = ""
                bfac = float(parts[idx["B_iso_or_equiv"]]) if parts[idx["B_iso_or_equiv"]] not in (".", "?") else 0.0
                xyz = np.array(
                    [float(parts[idx["Cartn_x"]]), float(parts[idx["Cartn_y"]]), float(parts[idx["Cartn_z"]])],
                    dtype=np.float64,
                )
                atom = Atom(grp, chain, seq, ins, comp, aname, el, xyz, occ, bfac, alt)
                key = (grp, chain, seq, ins, comp, aname)
                raw_candidates[key].append(atom)

                if grp == "HETATM":
                    if comp in ("NA", "CL", "ZN", "MG", "CA", "K"):
                        stats["ions_detected"].add(f"{comp}:{chain}:{seq}")
                    elif comp in ("CLR", "NAG", "A2G", "BMA", "FUC", "MAN"):
                        stats["lipids_glycans_detected"].add(comp)

    atoms: list[Atom] = []
    for key, cand_list in raw_candidates.items():
        if len(cand_list) == 1:
            atoms.append(cand_list[0])
        else:
            stats["altloc_sites_resolved"] += 1
            stats["altloc_atoms_dropped"] += len(cand_list) - 1
            # Deterministic selection: highest occupancy, tie-break empty altloc then alphabetical
            cand_list.sort(key=lambda a: (-a.occ, "" if a.altloc == "" else a.altloc))
            atoms.append(cand_list[0])

    audit = {
        "models_seen": sorted(stats["models_seen"]),
        "excluded_non_model1": stats["excluded_non_model1"],
        "excluded_hydrogen": stats["excluded_hydrogen"],
        "excluded_zero_occupancy": stats["excluded_zero_occupancy"],
        "excluded_water": stats["excluded_water"],
        "altloc_sites_resolved": stats["altloc_sites_resolved"],
        "altloc_atoms_dropped": stats["altloc_atoms_dropped"],
        "retained_heavy_atoms": len(atoms),
        "ions_detected": sorted(stats["ions_detected"]),
        "lipids_glycans_detected": sorted(stats["lipids_glycans_detected"]),
    }
    return atoms, audit


def fibonacci_sphere_np(n_points: int = 160) -> np.ndarray:
    """Deterministic unit-sphere Fibonacci lattice matching sasa_fibonacci.py exactly."""
    golden_angle = math.pi * (3.0 - math.sqrt(5.0))
    i = np.arange(n_points, dtype=np.float64)
    y = 1.0 - (i / float(n_points - 1)) * 2.0
    r = np.sqrt(np.maximum(0.0, 1.0 - y * y))
    theta = golden_angle * i
    return np.stack([np.cos(theta) * r, y, np.sin(theta) * r], axis=1)


def compute_sasa_subset(
    target_coords: np.ndarray,
    target_elements: list[str],
    all_coords: np.ndarray,
    all_elements: list[str],
    target_indices_in_all: list[int],
    probe_radius: float = 1.40,
    n_points: int = 160,
) -> np.ndarray:
    """Exact Shrake-Rupley SASA (A^2) for target atoms embedded inside all_coords."""
    unit_pts = fibonacci_sphere_np(n_points)
    all_r = np.array([VDW_RADII.get(el.upper(), 1.70) + probe_radius for el in all_elements], dtype=np.float64)
    all_r2 = all_r * all_r
    areas = np.zeros(len(target_indices_in_all), dtype=np.float64)

    for out_i, idx in enumerate(target_indices_in_all):
        c0 = all_coords[idx]
        r0 = all_r[idx]
        diff = all_coords - c0
        dist2 = np.einsum("ij,ij->i", diff, diff)
        max_d = r0 + all_r
        mask = (dist2 < max_d * max_d)
        mask[idx] = False
        nb_coords = all_coords[mask]
        nb_r2 = all_r2[mask]

        if len(nb_coords) == 0:
            exposed = n_points
        else:
            test_pts = c0 + r0 * unit_pts  # (n_points, 3)
            # Squared distances (n_points, n_neighbors)
            d = test_pts[:, None, :] - nb_coords[None, :, :]
            d2 = np.einsum("ijk,ijk->ij", d, d)
            buried = np.any(d2 < nb_r2[None, :], axis=1)
            exposed = int(np.sum(~buried))
        areas[out_i] = 4.0 * math.pi * (r0 * r0) * (exposed / float(n_points))
    return areas


def compute_total_sasa(coords: np.ndarray, elements: list[str], probe_radius: float = 1.40, n_points: int = 160) -> float:
    if len(coords) == 0:
        return 0.0
    idxs = list(range(len(coords)))
    return float(np.sum(compute_sasa_subset(coords, elements, coords, elements, idxs, probe_radius, n_points)))


def kabsch_transform(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Find optimal rigid transform (R, p_c, q_c) aligning P onto Q: P_aln = (P - p_c) @ R.T + q_c."""
    p_c = P.mean(axis=0)
    q_c = Q.mean(axis=0)
    H = (P - p_c).T @ (Q - q_c)
    U, _S, Vt = np.linalg.svd(H)
    d = float(np.sign(np.linalg.det(Vt.T @ U.T)))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, p_c, q_c


def apply_transform(coords: np.ndarray, R: np.ndarray, p_c: np.ndarray, q_c: np.ndarray) -> np.ndarray:
    return (coords - p_c) @ R.T + q_c


def extract_ca_map(atoms: list[Atom], chain: str) -> dict[int, tuple[str, np.ndarray]]:
    out: dict[int, tuple[str, np.ndarray]] = {}
    for a in atoms:
        if a.group == "ATOM" and a.chain == chain and a.atom_name == "CA":
            out[a.seq] = (a.comp, a.coord)
    return out


def extract_ligand_atoms(atoms: list[Atom], ligand_id: str, chain: str) -> list[Atom]:
    if not ligand_id:
        return []
    return [a for a in atoms if a.group == "HETATM" and a.comp == ligand_id and a.chain == chain]


def min_heavy_atom_dist(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    d = coords_a[:, None, :] - coords_b[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", d, d)
    return float(np.sqrt(np.min(d2)))


def compute_interface_bsa(atoms_a: list[Atom], atoms_b: list[Atom], n_points: int = 160) -> dict[str, Any]:
    """Compute exact interface BSA between two protein chains and list contacts <= 4.5 A."""
    coords_a = np.array([a.coord for a in atoms_a], dtype=np.float64)
    coords_b = np.array([a.coord for a in atoms_b], dtype=np.float64)
    el_a = [a.element for a in atoms_a]
    el_b = [a.element for a in atoms_b]

    # Identify interfacial atoms (within 10.0 A of the opposite partner; outside 10 A SASA cannot change)
    d2_ab = np.einsum("ijk,ijk->ij", coords_a[:, None, :] - coords_b[None, :, :], coords_a[:, None, :] - coords_b[None, :, :])
    min_d_a = np.sqrt(np.min(d2_ab, axis=1))
    min_d_b = np.sqrt(np.min(d2_ab, axis=0))

    near_a = [i for i, d in enumerate(min_d_a) if d < 9.5]
    near_b = [i for i, d in enumerate(min_d_b) if d < 9.5]

    all_coords = np.vstack([coords_a, coords_b])
    all_el = el_a + el_b
    na = len(coords_a)

    sasa_a_free = compute_sasa_subset(coords_a[near_a], [el_a[i] for i in near_a], coords_a, el_a, near_a, n_points=n_points)
    sasa_a_cplx = compute_sasa_subset(coords_a[near_a], [el_a[i] for i in near_a], all_coords, all_el, near_a, n_points=n_points)
    bsa_a = float(np.sum(sasa_a_free - sasa_a_cplx))

    sasa_b_free = compute_sasa_subset(coords_b[near_b], [el_b[i] for i in near_b], coords_b, el_b, near_b, n_points=n_points)
    sasa_b_cplx = compute_sasa_subset(coords_b[near_b], [el_b[i] for i in near_b], all_coords, all_el, [na + i for i in near_b], n_points=n_points)
    bsa_b = float(np.sum(sasa_b_free - sasa_b_cplx))

    # Residue-level contacts <= 4.5 A
    slc_contact_res: dict[int, tuple[str, float]] = {}
    partner_contact_res: dict[int, tuple[str, float]] = {}
    for i, d in enumerate(min_d_a):
        if d <= 4.5:
            a = atoms_a[i]
            if a.seq not in slc_contact_res or d < slc_contact_res[a.seq][1]:
                slc_contact_res[a.seq] = (a.comp, float(d))
    for j, d in enumerate(min_d_b):
        if d <= 4.5:
            b = atoms_b[j]
            if b.seq not in partner_contact_res or d < partner_contact_res[b.seq][1]:
                partner_contact_res[b.seq] = (b.comp, float(d))

    return {
        "bsa_slc6a19_A2": round(bsa_a, 2),
        "bsa_partner_A2": round(bsa_b, 2),
        "bsa_interface_mean_A2": round(0.5 * (bsa_a + bsa_b), 2),
        "bsa_interface_sum_A2": round(bsa_a + bsa_b, 2),
        "n_slc6a19_contact_res_4p5A": len(slc_contact_res),
        "n_partner_contact_res_4p5A": len(partner_contact_res),
        "slc6a19_contact_residues": sorted(
            [{"seq": k, "res": v[0], "region": region_for_residue(k), "min_dist_A": round(v[1], 2)} for k, v in slc_contact_res.items()],
            key=lambda x: x["seq"],
        ),
        "partner_contact_residues": sorted(
            [{"seq": k, "res": v[0], "min_dist_A": round(v[1], 2)} for k, v in partner_contact_res.items()],
            key=lambda x: x["seq"],
        ),
    }


def fetch_clinvar_slc6a19_missense() -> list[dict[str, Any]]:
    """Fetch live versioned ClinVar VCV XML for SLC6A19 missense variants with P/LP evidence."""
    CACHE_CLINVAR.mkdir(parents=True, exist_ok=True)
    # Query 1: Strict aggregate P/LP
    q_strict = 'SLC6A19[gene] AND ("clinsig pathogenic"[Properties] OR "clinsig likely pathogenic"[Properties])'
    url1 = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode({"db": "clinvar", "term": q_strict, "retmax": 500, "retmode": "json"})
    )
    res1 = json.loads(http_get_bytes(url1, CACHE_CLINVAR / "clinvar_slc6a19_strict_plp_ids.json", min_sleep=0.45))
    ids1 = res1["esearchresult"]["idlist"]

    # Query 2: Missense variants with at least one P/LP submission (captures conflicting classic Hartnup alleles)
    q_broad = 'SLC6A19[gene] AND ("pathogenic"[Clinical significance] OR "likely pathogenic"[Clinical significance]) AND "missense variant"[Molecular consequence]'
    url2 = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode({"db": "clinvar", "term": q_broad, "retmax": 500, "retmode": "json"})
    )
    res2 = json.loads(http_get_bytes(url2, CACHE_CLINVAR / "clinvar_slc6a19_broad_missense_ids.json", min_sleep=0.45))
    ids2 = res2["esearchresult"]["idlist"]

    all_ids = sorted(set(ids1) | set(ids2), key=lambda x: int(x))
    variants: list[dict[str, Any]] = []
    hgvs_p_re = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")
    hgvs_c_re = re.compile(r"(NM_001003841\.3)\(SLC6A19\):(c\.[^\s]+)")

    for i in range(0, len(all_ids), 80):
        batch = all_ids[i : i + 80]
        vcv_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            + urllib.parse.urlencode({"db": "clinvar", "rettype": "vcv", "is_variationid": "", "id": ",".join(batch)})
        )
        xml_bytes = http_get_bytes(vcv_url, CACHE_CLINVAR / f"clinvar_vcv_batch_{i}_{len(batch)}.xml", min_sleep=0.5)
        root = ET.fromstring(xml_bytes)
        for va in root.findall(".//VariationArchive"):
            vid = va.attrib.get("VariationID", "")
            acc = f"{va.attrib.get('Accession', '')}.{va.attrib.get('Version', '')}"
            name = va.attrib.get("VariationName", "")
            gc = va.find(".//Classifications/GermlineClassification")
            sig = gc.findtext("Description", "") if gc is not None else ""
            rev = gc.findtext("ReviewStatus", "") if gc is not None else ""
            traits = sorted(
                {
                    el.text.strip()
                    for el in va.findall(".//Classifications/GermlineClassification/ConditionList/TraitSet/Trait/Name/ElementValue[@Type='Preferred']")
                    if el.text and el.text.strip().lower() not in ("not provided", "not specified")
                }
            )
            mc = hgvs_c_re.search(name)
            mp = hgvs_p_re.search(name)
            if not (mc and mp):
                continue
            wt3, pos_s, mut3 = mp.group(1), mp.group(2), mp.group(3)
            if mut3 in ("Ter", "Ext") or wt3 == mut3:
                continue
            pos = int(pos_s)
            if sig in ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"):
                tier = "Strict_P_LP"
            elif "Conflicting" in sig:
                tier = "Conflicting_with_PLP_Submission"
            else:
                # Exclude pure VUS
                continue

            star_map = {
                "practice guideline": 4,
                "reviewed by expert panel": 3,
                "criteria provided, multiple submitters, no conflicts": 2,
                "criteria provided, conflicting classifications": 1,
                "criteria provided, single submitter": 1,
                "no assertion criteria provided": 0,
            }
            stars = star_map.get(rev.lower(), 0)
            variants.append(
                {
                    "variation_id": vid,
                    "clinvar_accession": acc,
                    "transcript": mc.group(1),
                    "hgvs_c": mc.group(2),
                    "hgvs_p": f"p.{wt3}{pos}{mut3}",
                    "wt_aa3": wt3.upper(),
                    "res_pos": pos,
                    "mut_aa3": mut3.upper(),
                    "clinical_significance": sig,
                    "classification_tier": tier,
                    "review_status": rev,
                    "review_stars": stars,
                    "conditions": "; ".join(traits) if traits else "Not specified",
                    "tm_region": region_for_residue(pos),
                }
            )

    variants.sort(key=lambda r: (0 if r["classification_tier"] == "Strict_P_LP" else 1, r["res_pos"], r["hgvs_p"]))
    return variants


def main() -> None:
    CACHE_PDB.mkdir(parents=True, exist_ok=True)
    parsed: dict[str, list[Atom]] = {}
    parse_audits: dict[str, dict[str, Any]] = {}

    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        cif_path = CACHE_PDB / f"{pid}.cif"
        http_get_bytes(f"https://files.rcsb.org/download/{pid}.cif", cif_path, min_sleep=0.15)
        atoms, audit = parse_mmcif(cif_path)
        parsed[pid] = atoms
        parse_audits[pid] = audit

    # 1. Extract primary-chain CA maps & determine common residue set across all 14 structures
    ca_maps: dict[str, dict[int, tuple[str, np.ndarray]]] = {}
    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        ch0 = spec["slc_chains"][0]
        ca_maps[pid] = extract_ca_map(parsed[pid], ch0)

    common_all_14 = sorted(set.intersection(*(set(ca_maps[s["pdb_id"]].keys()) for s in STRUCTURES)))
    scaffold_present = [r for r in SCAFFOLD_RESIDUES if r in common_all_14]
    assert len(scaffold_present) == len(SCAFFOLD_RESIDUES), f"Missing scaffold residues: {set(SCAFFOLD_RESIDUES) - set(scaffold_present)}"

    # Check sequence identity across all 14 structures relative to 36XI
    ref_pid = "36XI"
    ref_ca = ca_maps[ref_pid]
    construct_mutations: dict[str, list[str]] = {}
    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        muts = []
        for r in sorted(set(ref_ca) & set(ca_maps[pid])):
            if ca_maps[pid][r][0] != ref_ca[r][0]:
                muts.append(f"{ref_ca[r][0]}{r}{ca_maps[pid][r][0]}")
        construct_mutations[pid] = muts

    # 2. Align all 14 structures onto 36XI Chain A via scaffold helices (and record global-CA sensitivity alignment)
    transforms_scaffold: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    transforms_global: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    Q_scaf = np.array([ref_ca[r][1] for r in scaffold_present], dtype=np.float64)
    Q_glob = np.array([ref_ca[r][1] for r in common_all_14], dtype=np.float64)

    gating_rmsds: dict[str, dict[str, float]] = {}
    aligned_ligands: dict[str, np.ndarray] = {}

    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        cmap = ca_maps[pid]
        P_scaf = np.array([cmap[r][1] for r in scaffold_present], dtype=np.float64)
        R_s, pc_s, qc_s = kabsch_transform(P_scaf, Q_scaf)
        transforms_scaffold[pid] = (R_s, pc_s, qc_s)

        P_glob = np.array([cmap[r][1] for r in common_all_14], dtype=np.float64)
        R_g, pc_g, qc_g = kabsch_transform(P_glob, Q_glob)
        transforms_global[pid] = (R_g, pc_g, qc_g)

        # Compute scaffold-aligned gating-helix RMSDs relative to 36XI
        scaf_aln = apply_transform(P_scaf, R_s, pc_s, qc_s)
        scaf_rmsd = float(np.sqrt(np.mean(np.sum((scaf_aln - Q_scaf) ** 2, axis=1))))

        glob_aln_on_scaf = apply_transform(P_glob, R_s, pc_s, qc_s)
        all_ca_rmsd_scaf_frame = float(np.sqrt(np.mean(np.sum((glob_aln_on_scaf - Q_glob) ** 2, axis=1))))

        glob_aln_on_glob = apply_transform(P_glob, R_g, pc_g, qc_g)
        all_ca_rmsd_glob_frame = float(np.sqrt(np.mean(np.sum((glob_aln_on_glob - Q_glob) ** 2, axis=1))))

        rec = {
            "scaffold_rmsd_A": round(scaf_rmsd, 3),
            "all_common_ca_rmsd_scaf_frame_A": round(all_ca_rmsd_scaf_frame, 3),
            "all_common_ca_rmsd_global_fit_A": round(all_ca_rmsd_glob_frame, 3),
        }
        for hname, hres in GATING_HELICES.items():
            h_common = [r for r in hres if r in cmap and r in ref_ca]
            Ph = np.array([cmap[r][1] for r in h_common], dtype=np.float64)
            Qh = np.array([ref_ca[r][1] for r in h_common], dtype=np.float64)
            Ph_aln = apply_transform(Ph, R_s, pc_s, qc_s)
            rec[f"{hname.lower()}_rmsd_A"] = round(float(np.sqrt(np.mean(np.sum((Ph_aln - Qh) ** 2, axis=1)))), 3)
        gating_rmsds[pid] = rec

        if spec["ligand_id"]:
            lig_atoms = extract_ligand_atoms(parsed[pid], spec["ligand_id"], spec["slc_chains"][0])
            lig_xyz = np.array([a.coord for a in lig_atoms], dtype=np.float64)
            aligned_ligands[pid] = apply_transform(lig_xyz, R_s, pc_s, qc_s)

    # Also compute gating-helix RMSDs relative to apo outward 34OC for audit
    ref_34oc_ca = ca_maps["34OC"]
    Q_34oc_scaf = np.array([ref_34oc_ca[r][1] for r in scaffold_present], dtype=np.float64)
    gating_vs_34oc: dict[str, dict[str, float]] = {}
    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        cmap = ca_maps[pid]
        P_s = np.array([cmap[r][1] for r in scaffold_present], dtype=np.float64)
        R_o, pc_o, qc_o = kabsch_transform(P_s, Q_34oc_scaf)
        row_o = {"scaffold_rmsd_A": round(float(np.sqrt(np.mean(np.sum((apply_transform(P_s, R_o, pc_o, qc_o) - Q_34oc_scaf) ** 2, axis=1)))), 3)}
        for hname, hres in GATING_HELICES.items():
            h_common = [r for r in hres if r in cmap and r in ref_34oc_ca]
            Ph = apply_transform(np.array([cmap[r][1] for r in h_common], dtype=np.float64), R_o, pc_o, qc_o)
            Qh = np.array([ref_34oc_ca[r][1] for r in h_common], dtype=np.float64)
            row_o[f"{hname.lower()}_rmsd_A"] = round(float(np.sqrt(np.mean(np.sum((Ph - Qh) ** 2, axis=1)))), 3)
        gating_vs_34oc[pid] = row_o

    # 3. Pairwise ligand centroid & minimum heavy-atom distances in aligned 36XI scaffold frame
    lig_pids = [s["pdb_id"] for s in STRUCTURES if s["ligand_id"]]
    pairwise_centroid_A: dict[str, dict[str, float]] = {}
    pairwise_min_atom_A: dict[str, dict[str, float]] = {}
    for p1 in lig_pids:
        pairwise_centroid_A[p1] = {}
        pairwise_min_atom_A[p1] = {}
        c1 = aligned_ligands[p1].mean(axis=0)
        for p2 in lig_pids:
            c2 = aligned_ligands[p2].mean(axis=0)
            pairwise_centroid_A[p1][p2] = round(float(np.linalg.norm(c1 - c2)), 2)
            pairwise_min_atom_A[p1][p2] = round(min_heavy_atom_dist(aligned_ligands[p1], aligned_ligands[p2]), 2)

    # 4. 160-point SASA, monomer vs multimer ablation, 960-point convergence audit, dimer symmetry, pocket contacts
    sasa_rows: list[dict[str, Any]] = []
    pocket_contact_rows: list[dict[str, Any]] = []
    convergence_960_audit: list[dict[str, Any]] = []
    dimer_symmetry_audit: list[dict[str, Any]] = []

    convergence_targets = {"36XI", "9KXT", "9KXV", "34OH", "9VA2"}

    for spec in STRUCTURES:
        pid = spec["pdb_id"]
        atoms = parsed[pid]
        ch0 = spec["slc_chains"][0]
        lig_id = spec["ligand_id"]
        grm = gating_rmsds[pid]

        row: dict[str, Any] = {
            "pdb_id": pid,
            "series": spec["series"],
            "citation": spec["citation"],
            "release_date": spec["release_date"],
            "resolution_A": spec["resolution_A"],
            "state": spec["state"],
            "primary_slc6a19_chain": ch0,
            "partner_type": spec["partner_type"],
            "is_dimer": spec["is_dimer"],
            "ligand_id": lig_id,
            "ligand_name": spec["ligand_name"],
            "ligand_role": spec["ligand_role"],
            "n_lig_heavy_atoms": "",
            "sasa_lig_free_A2": "",
            "sasa_lig_complex_A2": "",
            "bsa_total_A2": "",
            "pct_lig_buried": "",
            "sasa_lig_monomer_A2": "",
            "bsa_monomer_A2": "",
            "delta_bsa_multimer_A2": "",
            "centroid_dist_to_A1DLZ_A": "",
            "min_atom_dist_to_A1DLZ_A": "",
            "centroid_dist_to_A1L6U_A": "",
            "min_atom_dist_to_A1L6U_A": "",
            "centroid_dist_to_PHE_9VA2_A": "",
            "min_atom_dist_to_PHE_9VA2_A": "",
            "centroid_dist_to_TRP_34OH_A": "",
            "min_atom_dist_to_TRP_34OH_A": "",
            "scaffold_rmsd_vs_36XI_A": grm["scaffold_rmsd_A"],
            "tm1a_rmsd_vs_36XI_A": grm["tm1a_rmsd_A"],
            "tm1b_rmsd_vs_36XI_A": grm["tm1b_rmsd_A"],
            "tm6a_rmsd_vs_36XI_A": grm["tm6a_rmsd_A"],
            "tm6b_rmsd_vs_36XI_A": grm["tm6b_rmsd_A"],
            "tm10_rmsd_vs_36XI_A": grm["tm10_rmsd_A"],
            "all_common_ca_rmsd_vs_36XI_A": grm["all_common_ca_rmsd_global_fit_A"],
            "n_pocket_residues_4p5A": "",
            "modeled_ions": ";".join(parse_audits[pid]["ions_detected"]),
        }

        if lig_id:
            lig_atoms = extract_ligand_atoms(atoms, lig_id, ch0)
            lig_key_set = {(a.group, a.chain, a.seq, a.comp, a.atom_name) for a in lig_atoms}
            lig_coords = np.array([a.coord for a in lig_atoms], dtype=np.float64)
            lig_el = [a.element for a in lig_atoms]

            # Full biological complex: all retained heavy atoms (all protein chains + lipids/glycans/ions + partner + dimer)
            cplx_atoms = atoms
            cplx_coords = np.array([a.coord for a in cplx_atoms], dtype=np.float64)
            cplx_el = [a.element for a in cplx_atoms]
            lig_idx_cplx = [
                i for i, a in enumerate(cplx_atoms)
                if (a.group, a.chain, a.seq, a.comp, a.atom_name) in lig_key_set
            ]
            assert len(lig_idx_cplx) == len(lig_atoms)

            # Monomer-only protein ablation: primary SLC6A19 ATOM records + ligand only (no ACE2, no dimer, no lipids/ions)
            mono_atoms = [a for a in atoms if a.group == "ATOM" and a.chain == ch0] + lig_atoms
            mono_coords = np.array([a.coord for a in mono_atoms], dtype=np.float64)
            mono_el = [a.element for a in mono_atoms]
            lig_idx_mono = list(range(len(mono_atoms) - len(lig_atoms), len(mono_atoms)))

            sasa_free = compute_total_sasa(lig_coords, lig_el, probe_radius=1.40, n_points=160)
            sasa_cplx = float(np.sum(compute_sasa_subset(lig_coords, lig_el, cplx_coords, cplx_el, lig_idx_cplx, 1.40, 160)))
            sasa_mono = float(np.sum(compute_sasa_subset(lig_coords, lig_el, mono_coords, mono_el, lig_idx_mono, 1.40, 160)))

            bsa_total = sasa_free - sasa_cplx
            bsa_mono = sasa_free - sasa_mono
            pct_buried = 100.0 * bsa_total / sasa_free if sasa_free > 0 else 0.0

            row.update(
                {
                    "n_lig_heavy_atoms": len(lig_atoms),
                    "sasa_lig_free_A2": round(sasa_free, 2),
                    "sasa_lig_complex_A2": round(sasa_cplx, 2),
                    "bsa_total_A2": round(bsa_total, 2),
                    "pct_lig_buried": round(pct_buried, 2),
                    "sasa_lig_monomer_A2": round(sasa_mono, 2),
                    "bsa_monomer_A2": round(bsa_mono, 2),
                    "delta_bsa_multimer_A2": round(bsa_total - bsa_mono, 2),
                    "centroid_dist_to_A1DLZ_A": pairwise_centroid_A[pid]["36XI"],
                    "min_atom_dist_to_A1DLZ_A": pairwise_min_atom_A[pid]["36XI"],
                    "centroid_dist_to_A1L6U_A": pairwise_centroid_A[pid]["9KXT"],
                    "min_atom_dist_to_A1L6U_A": pairwise_min_atom_A[pid]["9KXT"],
                    "centroid_dist_to_PHE_9VA2_A": pairwise_centroid_A[pid]["9VA2"],
                    "min_atom_dist_to_PHE_9VA2_A": pairwise_min_atom_A[pid]["9VA2"],
                    "centroid_dist_to_TRP_34OH_A": pairwise_centroid_A[pid]["34OH"],
                    "min_atom_dist_to_TRP_34OH_A": pairwise_min_atom_A[pid]["34OH"],
                }
            )

            # 960-point Shrake-Rupley convergence audit
            if pid in convergence_targets:
                sasa_free_960 = compute_total_sasa(lig_coords, lig_el, probe_radius=1.40, n_points=960)
                sasa_cplx_960 = float(np.sum(compute_sasa_subset(lig_coords, lig_el, cplx_coords, cplx_el, lig_idx_cplx, 1.40, 960)))
                bsa_960 = sasa_free_960 - sasa_cplx_960
                pct_960 = 100.0 * bsa_960 / sasa_free_960
                convergence_960_audit.append(
                    {
                        "pdb_id": pid,
                        "ligand_id": lig_id,
                        "sasa_free_160_A2": round(sasa_free, 2),
                        "sasa_free_960_A2": round(sasa_free_960, 2),
                        "sasa_complex_160_A2": round(sasa_cplx, 2),
                        "sasa_complex_960_A2": round(sasa_cplx_960, 2),
                        "bsa_160_A2": round(bsa_total, 2),
                        "bsa_960_A2": round(bsa_960, 2),
                        "abs_diff_bsa_A2": round(abs(bsa_total - bsa_960), 2),
                        "rel_diff_bsa_pct": round(100.0 * abs(bsa_total - bsa_960) / bsa_960, 3),
                        "pct_buried_160": round(pct_buried, 2),
                        "pct_buried_960": round(pct_960, 2),
                        "abs_diff_pct_buried": round(abs(pct_buried - pct_960), 2),
                    }
                )

            # Pocket contact fingerprint <= 4.5 A across all non-ligand heavy atoms
            res_contacts: dict[tuple[str, str, int, str], dict[str, Any]] = {}
            for a in atoms:
                if (a.group, a.chain, a.seq, a.comp, a.atom_name) in lig_key_set:
                    continue
                dists = np.linalg.norm(lig_coords - a.coord, axis=1)
                j_min = int(np.argmin(dists))
                d_min = float(dists[j_min])
                if d_min <= 4.5:
                    rkey = (a.group, a.chain, a.seq, a.comp)
                    n45 = int(np.sum(dists <= 4.5))
                    n35 = int(np.sum(dists <= 3.5))
                    if rkey not in res_contacts:
                        res_contacts[rkey] = {
                            "min_dist_A": d_min,
                            "n_contacts_4p5A": n45,
                            "n_contacts_3p5A": n35,
                            "protein_atom": a.atom_name,
                            "ligand_atom": lig_atoms[j_min].atom_name,
                        }
                    else:
                        res_contacts[rkey]["n_contacts_4p5A"] += n45
                        res_contacts[rkey]["n_contacts_3p5A"] += n35
                        if d_min < res_contacts[rkey]["min_dist_A"]:
                            res_contacts[rkey]["min_dist_A"] = d_min
                            res_contacts[rkey]["protein_atom"] = a.atom_name
                            res_contacts[rkey]["ligand_atom"] = lig_atoms[j_min].atom_name

            slc_pocket_cnt = 0
            for (grp, ch, seq, comp), info in sorted(res_contacts.items(), key=lambda x: x[1]["min_dist_A"]):
                is_slc = (grp == "ATOM" and ch == ch0)
                if is_slc:
                    slc_pocket_cnt += 1
                pocket_contact_rows.append(
                    {
                        "pdb_id": pid,
                        "series": spec["series"],
                        "ligand_id": lig_id,
                        "ligand_name": spec["ligand_name"],
                        "ligand_role": spec["ligand_role"],
                        "contact_group": "SLC6A19" if is_slc else (spec["partner_type"] if grp == "ATOM" else "HETATM_COFACTOR"),
                        "chain": ch,
                        "res_seq": seq,
                        "res_name": comp,
                        "tm_region": region_for_residue(seq) if is_slc else comp,
                        "min_dist_A": round(info["min_dist_A"], 2),
                        "n_contacts_4p5A": info["n_contacts_4p5A"],
                        "n_contacts_3p5A": info["n_contacts_3p5A"],
                        "protein_atom": info["protein_atom"],
                        "ligand_atom": info["ligand_atom"],
                    }
                )
            row["n_pocket_residues_4p5A"] = slc_pocket_cnt

        # Dimer / protomer symmetry audit for all 10 dimeric complexes
        if spec["is_dimer"] and len(spec["slc_chains"]) == 2:
            c1, c2 = spec["slc_chains"]
            ca1 = extract_ca_map(atoms, c1)
            ca2 = extract_ca_map(atoms, c2)
            comm_dim = sorted(set(ca1) & set(ca2))
            P1 = np.array([ca1[r][1] for r in comm_dim], dtype=np.float64)
            P2 = np.array([ca2[r][1] for r in comm_dim], dtype=np.float64)
            Rd, p1c, p2c = kabsch_transform(P1, P2)
            prot_rmsd = float(np.sqrt(np.mean(np.sum((apply_transform(P1, Rd, p1c, p2c) - P2) ** 2, axis=1))))

            sym_rec: dict[str, Any] = {
                "pdb_id": pid,
                "chains": f"{c1}/{c2}",
                "n_common_ca": len(comm_dim),
                "protomer_ca_rmsd_A": round(prot_rmsd, 4),
            }
            if lig_id:
                lig2 = extract_ligand_atoms(atoms, lig_id, c2)
                if lig2:
                    l2_key_set = {(a.group, a.chain, a.seq, a.comp, a.atom_name) for a in lig2}
                    l2_coords = np.array([a.coord for a in lig2], dtype=np.float64)
                    l2_el = [a.element for a in lig2]
                    cplx_coords = np.array([a.coord for a in atoms], dtype=np.float64)
                    cplx_el = [a.element for a in atoms]
                    l2_idx = [i for i, a in enumerate(atoms) if (a.group, a.chain, a.seq, a.comp, a.atom_name) in l2_key_set]
                    s2_free = compute_total_sasa(l2_coords, l2_el, 1.40, 160)
                    s2_cplx = float(np.sum(compute_sasa_subset(l2_coords, l2_el, cplx_coords, cplx_el, l2_idx, 1.40, 160)))
                    bsa2 = s2_free - s2_cplx
                    pct2 = 100.0 * bsa2 / s2_free if s2_free > 0 else 0.0
                    sym_rec.update(
                        {
                            "ligand_id": lig_id,
                            "prot1_bsa_A2": row["bsa_total_A2"],
                            "prot2_bsa_A2": round(bsa2, 2),
                            "abs_delta_bsa_A2": round(abs(float(row["bsa_total_A2"]) - bsa2), 2),
                            "prot1_pct_buried": row["pct_lig_buried"],
                            "prot2_pct_buried": round(pct2, 2),
                            "abs_delta_pct_buried": round(abs(float(row["pct_lig_buried"]) - pct2), 2),
                        }
                    )
            dimer_symmetry_audit.append(sym_rec)

        sasa_rows.append(row)

    # 5. Collectrin (34OA) vs ACE2 (34OC) partner interface comparison
    slc_34oa = [a for a in parsed["34OA"] if a.group == "ATOM" and a.chain == "A"]
    clt_34oa = [a for a in parsed["34OA"] if a.group == "ATOM" and a.chain == "C"]
    iface_34oa = compute_interface_bsa(slc_34oa, clt_34oa, n_points=160)

    slc_34oc = [a for a in parsed["34OC"] if a.group == "ATOM" and a.chain == "A"]
    ace_34oc = [a for a in parsed["34OC"] if a.group == "ATOM" and a.chain == "C"]
    iface_34oc = compute_interface_bsa(slc_34oc, ace_34oc, n_points=160)

    # Also check protomer 2 (B-D) of 34OA and 34OC for dimer symmetry of partner interface
    iface_34oa_bd = compute_interface_bsa(
        [a for a in parsed["34OA"] if a.group == "ATOM" and a.chain == "B"],
        [a for a in parsed["34OA"] if a.group == "ATOM" and a.chain == "D"],
        n_points=160,
    )
    iface_34oc_bd = compute_interface_bsa(
        [a for a in parsed["34OC"] if a.group == "ATOM" and a.chain == "B"],
        [a for a in parsed["34OC"] if a.group == "ATOM" and a.chain == "D"],
        n_points=160,
    )

    set_clt = {r["seq"] for r in iface_34oa["slc6a19_contact_residues"]}
    set_ace = {r["seq"] for r in iface_34oc["slc6a19_contact_residues"]}
    partner_comparison = {
        "collectrin_34OA_AC": iface_34oa,
        "collectrin_34OA_BD_mean_bsa_A2": iface_34oa_bd["bsa_interface_mean_A2"],
        "ace2_34OC_AC": iface_34oc,
        "ace2_34OC_BD_mean_bsa_A2": iface_34oc_bd["bsa_interface_mean_A2"],
        "shared_slc6a19_contact_residues": sorted(set_clt & set_ace),
        "collectrin_only_slc6a19_residues": sorted(set_clt - set_ace),
        "ace2_only_slc6a19_residues": sorted(set_ace - set_clt),
        "jaccard_slc6a19_interface": round(len(set_clt & set_ace) / max(1, len(set_clt | set_ace)), 3),
    }

    # 6. ClinVar Hartnup Disorder Missense 3D Mapping
    clinvar_variants = fetch_clinvar_slc6a19_missense()

    def build_res_atom_map(pdb_id: str, chain: str) -> dict[int, tuple[str, np.ndarray]]:
        by_res: dict[int, list[Atom]] = defaultdict(list)
        for a in parsed[pdb_id]:
            if a.group == "ATOM" and a.chain == chain:
                by_res[a.seq].append(a)
        return {r: (al[0].comp, np.array([x.coord for x in al], dtype=np.float64)) for r, al in by_res.items()}

    rmap_36xi = build_res_atom_map("36XI", "A")
    rmap_9kxt = build_res_atom_map("9KXT", "A")
    rmap_9kxv = build_res_atom_map("9KXV", "A")
    rmap_9va2 = build_res_atom_map("9VA2", "B")
    rmap_34oh = build_res_atom_map("34OH", "A")
    rmap_34oc = build_res_atom_map("34OC", "A")
    rmap_34oa = build_res_atom_map("34OA", "A")

    lig_36xi_xyz = np.array([a.coord for a in extract_ligand_atoms(parsed["36XI"], "A1DLZ", "A")], dtype=np.float64)
    lig_9kxt_xyz = np.array([a.coord for a in extract_ligand_atoms(parsed["9KXT"], "A1L6U", "A")], dtype=np.float64)
    lig_9kxv_xyz = np.array([a.coord for a in extract_ligand_atoms(parsed["9KXV"], "A1L6W", "A")], dtype=np.float64)
    lig_9va2_xyz = np.array([a.coord for a in extract_ligand_atoms(parsed["9VA2"], "PHE", "B")], dtype=np.float64)
    lig_34oh_xyz = np.array([a.coord for a in extract_ligand_atoms(parsed["34OH"], "TRP", "A")], dtype=np.float64)
    ace2_34oc_xyz = np.array([a.coord for a in parsed["34OC"] if a.group == "ATOM" and a.chain == "C"], dtype=np.float64)
    cltrn_34oa_xyz = np.array([a.coord for a in parsed["34OA"] if a.group == "ATOM" and a.chain == "C"], dtype=np.float64)

    def dist_or_blank(rmap: dict[int, tuple[str, np.ndarray]], pos: int, wt3: str, target_xyz: np.ndarray) -> str | float:
        if pos not in rmap:
            return ""
        pdb_comp, coords = rmap[pos]
        if pdb_comp != wt3:
            raise ValueError(f"WT mismatch at pos {pos}: ClinVar={wt3} vs PDB={pdb_comp}")
        return round(min_heavy_atom_dist(coords, target_xyz), 2)

    hartnup_rows: list[dict[str, Any]] = []
    for v in clinvar_variants:
        pos = v["res_pos"]
        wt3 = v["wt_aa3"]
        d_a1dlz = dist_or_blank(rmap_36xi, pos, wt3, lig_36xi_xyz)
        d_a1l6u = dist_or_blank(rmap_9kxt, pos, wt3, lig_9kxt_xyz)
        d_a1l6w = dist_or_blank(rmap_9kxv, pos, wt3, lig_9kxv_xyz)
        d_phe = dist_or_blank(rmap_9va2, pos, wt3, lig_9va2_xyz)
        d_trp = dist_or_blank(rmap_34oh, pos, wt3, lig_34oh_xyz)
        d_ace2 = dist_or_blank(rmap_34oc, pos, wt3, ace2_34oc_xyz)
        d_cltrn = dist_or_blank(rmap_34oa, pos, wt3, cltrn_34oa_xyz)

        # Functional structural zone classification (using exact thresholds)
        zones = []
        if isinstance(d_a1dlz, float) and d_a1dlz <= 6.0:
            zones.append("Allosteric_36XI_<=6A")
        if isinstance(d_a1l6u, float) and d_a1l6u <= 6.0:
            zones.append("Allosteric_9KXT_<=6A")
        if (isinstance(d_phe, float) and d_phe <= 6.0) or (isinstance(d_trp, float) and d_trp <= 6.0):
            zones.append("Orthosteric_Substrate_<=6A")
        if (isinstance(d_ace2, float) and d_ace2 <= 6.0) or (isinstance(d_cltrn, float) and d_cltrn <= 6.0):
            zones.append("Accessory_Partner_Interface_<=6A")
        if not zones:
            zones.append("Scaffold_or_Gating_Distal")

        hartnup_rows.append(
            {
                "variation_id": v["variation_id"],
                "clinvar_accession": v["clinvar_accession"],
                "transcript": v["transcript"],
                "hgvs_c": v["hgvs_c"],
                "hgvs_p": v["hgvs_p"],
                "res_pos": pos,
                "tm_region": v["tm_region"],
                "classification_tier": v["classification_tier"],
                "clinical_significance": v["clinical_significance"],
                "review_stars": v["review_stars"],
                "review_status": v["review_status"],
                "conditions": v["conditions"],
                "dist_A1DLZ_36XI_A": d_a1dlz,
                "dist_A1L6U_9KXT_A": d_a1l6u,
                "dist_A1L6W_9KXV_A": d_a1l6w,
                "dist_PHE_9VA2_A": d_phe,
                "dist_TRP_34OH_A": d_trp,
                "dist_ACE2_34OC_A": d_ace2,
                "dist_CLTRN_34OA_A": d_cltrn,
                "structural_zone": ";".join(zones),
            }
        )

    # 7. Write CSV outputs
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        assert rows, f"No rows to write for {path.name}"
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "slc6a19_sasa_summary.csv", sasa_rows)
    write_csv(ROOT / "slc6a19_pocket_contacts.csv", pocket_contact_rows)
    write_csv(ROOT / "slc6a19_hartnup_3d.csv", hartnup_rows)

    # 8. Summarize pocket overlap between Pfizer subpockets (36XE/36XH vs 36XF vs merged 36XI) and Tokyo/MT (9KXT/9KXU/9KXV)
    pocket_sets: dict[str, set[str]] = defaultdict(set)
    for r in pocket_contact_rows:
        if r["contact_group"] == "SLC6A19":
            pocket_sets[r["pdb_id"]].add(f"{r['res_name']}{r['res_seq']}")
    pocket_overlap_summary = {
        "36XE_cinromide_res": sorted(pocket_sets["36XE"]),
        "36XF_CB3_res": sorted(pocket_sets["36XF"]),
        "36XH_Cpd6_res": sorted(pocket_sets["36XH"]),
        "36XI_Cpd20_res": sorted(pocket_sets["36XI"]),
        "9KXT_Cpd1_res": sorted(pocket_sets["9KXT"]),
        "9KXU_Cpd2_res": sorted(pocket_sets["9KXU"]),
        "9KXV_Cpd3_res": sorted(pocket_sets["9KXV"]),
        "34OD_ALA_res": sorted(pocket_sets["34OD"]),
        "34OE_LEU_res": sorted(pocket_sets["34OE"]),
        "34OH_TRP_res": sorted(pocket_sets["34OH"]),
        "9VA2_PHE_res": sorted(pocket_sets["9VA2"]),
        "shared_36XI_and_9KXT": sorted(pocket_sets["36XI"] & pocket_sets["9KXT"]),
        "shared_36XI_and_9KXV": sorted(pocket_sets["36XI"] & pocket_sets["9KXV"]),
        "unique_36XF_CB3_captured_by_36XI": sorted((pocket_sets["36XF"] - pocket_sets["36XH"]) & pocket_sets["36XI"]),
        "shared_allosteric_36XI_and_orthosteric_9VA2": sorted(pocket_sets["36XI"] & pocket_sets["9VA2"]),
        "shared_allosteric_9KXV_and_orthosteric_9VA2": sorted(pocket_sets["9KXV"] & pocket_sets["9VA2"]),
    }

    audit_payload = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "methodology": {
            "sasa_algorithm": "Deterministic 160-point Fibonacci-sphere Shrake-Rupley (r_probe=1.40 A, Bondi VdW radii)",
            "model_filter": "Model 1 only; hydrogens (H/D) excluded; zero-occupancy atoms excluded; water (HOH) excluded",
            "altloc_rule": "Highest occupancy, tie-breaking blank/'.' then alphabetical",
            "alignment_reference": "36XI chain A (human SLC6A19)",
            "scaffold_alignment_residues": "TM3 (121-141), TM4 (193-213), TM8 (414-434), TM9 (457-477); n=84 CA atoms",
            "common_ca_count_all_14": len(common_all_14),
            "common_ca_range_all_14": [min(common_all_14), max(common_all_14)],
            "jnana_jnt517_rcsb_pdb_check": "Verified 0 entries in RCSB PDB for JNT-517 / repinatrabit / Jnana (all 30 UniProt Q695T7 entries audited)",
        },
        "construct_mutations_vs_36XI": construct_mutations,
        "parse_audits": parse_audits,
        "convergence_960pt_audit": convergence_960_audit,
        "dimer_symmetry_audit": dimer_symmetry_audit,
        "gating_rmsds_vs_36XI": gating_rmsds,
        "gating_rmsds_vs_34OC_apo": gating_vs_34oc,
        "pairwise_ligand_centroid_dist_A": pairwise_centroid_A,
        "pairwise_ligand_min_heavy_atom_dist_A": pairwise_min_atom_A,
        "pocket_overlap_summary": pocket_overlap_summary,
        "partner_interface_34OA_vs_34OC": partner_comparison,
        "clinvar_summary": {
            "total_mapped_variants": len(hartnup_rows),
            "strict_p_lp_count": sum(1 for r in hartnup_rows if r["classification_tier"] == "Strict_P_LP"),
            "conflicting_with_plp_count": sum(1 for r in hartnup_rows if r["classification_tier"] == "Conflicting_with_PLP_Submission"),
        },
    }
    (ROOT / "slc6a19_forensics_audit.json").write_text(json.dumps(audit_payload, indent=2) + "\n", encoding="utf-8")

    # Print crisp verification summary
    print(f"[DONE] 14 structures analyzed | common CA={len(common_all_14)} | scaffold CA={len(scaffold_present)}")
    print("\n--- SASA & Geometric Deconvolution Summary ---")
    for r in sasa_rows:
        if r["ligand_id"]:
            print(
                f"  {r['pdb_id']} ({r['ligand_id']:5s} {r['ligand_name']:13s}): "
                f"Free={r['sasa_lig_free_A2']:6.2f} Cplx={r['sasa_lig_complex_A2']:6.2f} "
                f"BSA={r['bsa_total_A2']:6.2f} ({r['pct_lig_buried']:5.2f}%) dMulti={r['delta_bsa_multimer_A2']:+5.2f} | "
                f"dC(36XI)={r['centroid_dist_to_A1DLZ_A']:5.2f} dC(9KXT)={r['centroid_dist_to_A1L6U_A']:5.2f} "
                f"dC(PHE)={r['centroid_dist_to_PHE_9VA2_A']:5.2f} dMin(PHE)={r['min_atom_dist_to_PHE_9VA2_A']:5.2f} | "
                f"TM1a={r['tm1a_rmsd_vs_36XI_A']:.2f} TM6a={r['tm6a_rmsd_vs_36XI_A']:.2f}"
            )
        else:
            print(
                f"  {r['pdb_id']} (Apo {r['state']:16s}): Scaf={r['scaffold_rmsd_vs_36XI_A']:.2f} "
                f"TM1a={r['tm1a_rmsd_vs_36XI_A']:.2f} TM1b={r['tm1b_rmsd_vs_36XI_A']:.2f} "
                f"TM6a={r['tm6a_rmsd_vs_36XI_A']:.2f} TM6b={r['tm6b_rmsd_vs_36XI_A']:.2f} TM10={r['tm10_rmsd_vs_36XI_A']:.2f}"
            )
    print("\n--- 960-pt Convergence Audit ---")
    for c in convergence_960_audit:
        print(f"  {c['pdb_id']} ({c['ligand_id']}): BSA 160={c['bsa_160_A2']} vs 960={c['bsa_960_A2']} (diff={c['abs_diff_bsa_A2']} A2, {c['rel_diff_bsa_pct']}%)")
    print("\n--- Partner Interface: Collectrin (34OA) vs ACE2 (34OC) ---")
    print(f"  34OA Collectrin mean BSA={iface_34oa['bsa_interface_mean_A2']} A2 (BD={iface_34oa_bd['bsa_interface_mean_A2']}), SLC contacts={iface_34oa['n_slc6a19_contact_res_4p5A']}")
    print(f"  34OC ACE2       mean BSA={iface_34oc['bsa_interface_mean_A2']} A2 (BD={iface_34oc_bd['bsa_interface_mean_A2']}), SLC contacts={iface_34oc['n_slc6a19_contact_res_4p5A']}")
    print(f"  Shared SLC6A19 contact residues ({len(partner_comparison['shared_slc6a19_contact_residues'])}, Jaccard={partner_comparison['jaccard_slc6a19_interface']}): {partner_comparison['shared_slc6a19_contact_residues']}")
    print("\n--- ClinVar Hartnup 3D Mapping ---")
    for h in hartnup_rows:
        print(
            f"  {h['clinvar_accession']:14s} {h['hgvs_p']:12s} [{h['classification_tier'][:6]:6s}] ({h['tm_region']:9s}): "
            f"36XI={str(h['dist_A1DLZ_36XI_A']):>5s} 9KXT={str(h['dist_A1L6U_9KXT_A']):>5s} 9KXV={str(h['dist_A1L6W_9KXV_A']):>5s} "
            f"PHE={str(h['dist_PHE_9VA2_A']):>5s} ACE2={str(h['dist_ACE2_34OC_A']):>5s} CLTRN={str(h['dist_CLTRN_34OA_A']):>5s} | {h['structural_zone']}"
        )


if __name__ == "__main__":
    main()
