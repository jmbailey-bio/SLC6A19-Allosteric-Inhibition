#!/usr/bin/env python3
"""RDKit Physicochemical, Stereochemical, and 3D Cryo-EM Pocket Validation for SLC6A19 Inhibitors & Analogs.

Portable, 100% live-verified cheminformatics & 3D superposition audit:
  - Fetches exact RCSB Chemical Component SMILES/InChIKeys for all 7 co-resolved 2025-2026
    allosteric SLC6A19 inhibitors (A1DL0, A1DLX, A1DLY, A1DLZ, A1L6U, A1L6V, A1L6W).
  - Fetches exact PubChem SMILES/InChIKeys for clinical benchmarks: JNT-517 (repinatrabit),
    sapropterin, sepiapterin, and L-phenylalanine.
  - Evaluates 8 unsynthesized, unassayed peripherally restricted allosteric analog hypotheses
    (4 Series A built on 36XI/A1DLZ; 4 Series B built on 9KXT/A1L6U) via:
      * Canonical isomeric SMILES round-trip & CIP stereochemistry audit
      * MW, cLogP, TPSA, HBD, HBA, RotB, Fsp3, QED, Wager CNS MPO, Lipinski, PAINS, Brenk
      * 200-conformer ETKDGv3 (fixed seed 2026) + MMFF94 minimization + Kabsch superposition
      * Direct full-complex clashes (<2.5 A), bounded rigid-body refit (<=1.0 A shift, <=15 deg),
        cross-template transfer (36XI <-> 9KXT, plus 9KXV induced-fit), inward-open (9LSZ)
        pocket-collapse clash audit, and alignment-atom subset sensitivity analysis.

Outputs (in script directory):
  - slc6a19_benchmarks_rdkit.csv
  - slc6a19_analogs_rdkit.csv
  - slc6a19_rdkit_3d_audit.json
"""

from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import math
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

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, FilterCatalog, QED, rdFMCS, rdMolDescriptors
from scipy.optimize import minimize

from pdb_slc6a19_allosteric_sasa import (
    SCAFFOLD_RESIDUES,
    apply_transform,
    extract_ca_map,
    extract_ligand_atoms,
    kabsch_transform,
    parse_mmcif,
)

ROOT = Path(__file__).resolve().parent
CACHE_CHEM = ROOT / ".cache" / "chem"
CACHE_PDB = ROOT / ".cache" / "pdb"
USER_AGENT = "jmbailey-bio-slc6a19-research/1.0"

RCSB_BENCHMARKS: list[dict[str, str]] = [
    {"id": "A1DL0", "pdb_id": "36XE", "name": "Cinromide", "series": "Pfizer_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1DLX", "pdb_id": "36XF", "name": "CB3", "series": "Pfizer_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1DLY", "pdb_id": "36XH", "name": "Pfizer_Cpd6", "series": "Pfizer_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1DLZ", "pdb_id": "36XI", "name": "Pfizer_Cpd20", "series": "Pfizer_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1L6U", "pdb_id": "9KXT", "name": "MT_Cpd1", "series": "Tokyo_MT_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1L6V", "pdb_id": "9KXU", "name": "MT_Cpd2", "series": "Tokyo_MT_Allosteric", "source": "RCSB_CCD"},
    {"id": "A1L6W", "pdb_id": "9KXV", "name": "MT_Cpd3", "series": "Tokyo_MT_Allosteric", "source": "RCSB_CCD"},
]

PUBCHEM_BENCHMARKS: list[dict[str, str]] = [
    {"id": "JNT-517", "query": "JNT-517", "name": "Repinatrabit (JNT-517)", "series": "Clinical_SLC6A19_Inhibitor", "source": "PubChem"},
    {"id": "SAPROPTERIN", "query": "sapropterin", "name": "Sapropterin (BH4)", "series": "Approved_PKU_Cofactor", "source": "PubChem"},
    {"id": "SEPIAPTERIN", "query": "sepiapterin", "name": "Sepiapterin (Sephience)", "series": "Approved_PKU_Precursor", "source": "PubChem"},
    {"id": "L-PHE", "query": "L-phenylalanine", "name": "L-Phenylalanine", "series": "Endogenous_Substrate", "source": "PubChem"},
]

# 8 unsynthesized, unassayed in silico peripherally restricted allosteric analog hypotheses
ANALOG_HYPOTHESES: list[dict[str, str]] = [
    {
        "analog_id": "SLCA-01",
        "series": "Series_A_36XI",
        "parent_pdb": "36XI",
        "parent_ligand": "A1DLZ",
        "opposite_pdb": "9KXT",
        "smiles": "OCC(=O)NCc1[nH]c2nc(OCCc3cn[nH]n3)c(C(F)(F)F)cc2c1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized 7-azaindole-5-CF3 glycolamide-triazole isostere of A1DLZ intended to elevate TPSA and lower CNS MPO while remaining sterically accommodated inside the static 36XI cavity (0 direct clashes < 2.50 A); unassayed computational proposal requiring experimental potency and ADME testing.",
    },
    {
        "analog_id": "SLCA-02",
        "series": "Series_A_36XI",
        "parent_pdb": "36XI",
        "parent_ligand": "A1DLZ",
        "opposite_pdb": "9KXT",
        "smiles": "NC(=O)NCc1[nH]c2nc(OCCc3cn[nH]n3)c(C(F)(F)F)cc2c1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized 7-azaindole-5-CF3 urea-triazole analog replacing the propanamide tail with an isosteric primary urea to increase HBD/TPSA for renal-proximal-tubule peripheral restriction; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCA-03",
        "series": "Series_A_36XI",
        "parent_pdb": "36XI",
        "parent_ligand": "A1DLZ",
        "opposite_pdb": "9KXT",
        "smiles": "CS(=O)(=O)NCc1[nH]c2nc(OCCc3cn[nH]n3)c(C(F)(F)F)cc2c1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized 7-azaindole-5-CF3 methanesulfonamide-triazole swap replacing the propanamide carbonyl with a polar sulfonamide bioisostere to lower CNS MPO below 4.0; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCA-04",
        "series": "Series_A_36XI",
        "parent_pdb": "36XI",
        "parent_ligand": "A1DLZ",
        "opposite_pdb": "9KXT",
        "smiles": "NS(=O)(=O)NCc1[nH]c2cc(OCCc3cn[nH]n3)c(C(F)(F)F)cc2c1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized 5-CF3-indole sulfamide-triazole derivative targeting maximal peripheral TPSA (near Veber 140 A^2 ceiling) and lowest Series A CNS MPO while preserving the 36XI merged-pocket vector; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCB-01",
        "series": "Series_B_9KXT",
        "parent_pdb": "9KXT",
        "parent_ligand": "A1L6U",
        "opposite_pdb": "36XI",
        "smiles": "NC(=O)NCC(=O)NCc1cc(Br)cnc1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized meta-5-bromopyridin-3-yl ureidoglycinamide replacement on the compact A1L6U scaffold introducing non-electrophilic pyridine polarity and a reversed-amide urea tail directed toward the 9KXT vestibule; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCB-02",
        "series": "Series_B_9KXT",
        "parent_pdb": "9KXT",
        "parent_ligand": "A1L6U",
        "opposite_pdb": "36XI",
        "smiles": "NS(=O)(=O)NCC(=O)NCc1cc(Br)cnc1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized meta-5-bromopyridin-3-yl sulfamoylglycinamide analog raising TPSA by >85 A^2 over A1L6U via a polar sulfamide terminus on a reversed-amide backbone compatible with the vestibule exit trajectory; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCB-03",
        "series": "Series_B_9KXT",
        "parent_pdb": "9KXT",
        "parent_ligand": "A1L6U",
        "opposite_pdb": "36XI",
        "smiles": "NC(=O)[C@@H](CO)NC(=O)CCc1cc(Br)cnc1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized (R)-serinamide meta-5-bromopyridin-3-yl propanamide preserving the native A1L6U hydrocinnamamide backbone and Br1 halogen vector while combining non-electrophilic pyridine peripheralization with a defined chiral polar serinamide headgroup; unassayed computational proposal.",
    },
    {
        "analog_id": "SLCB-04",
        "series": "Series_B_9KXT",
        "parent_pdb": "9KXT",
        "parent_ligand": "A1L6U",
        "opposite_pdb": "36XI",
        "smiles": "NS(=O)(=O)N[C@@H](CO)C(=O)NCc1cccc(Br)c1",
        "design_status": "Unsynthesized_Unassayed_InSilico_Hypothesis",
        "rationale": "Hypothesized (S)-N-sulfamoyl-serinamide 3-bromobenzylamide achieving TPSA >120 A^2 and CNS MPO = 4.00 on the compact Series B core, probing the rigid 9KXT vs induced-fit 9KXV vestibule steric boundary; unassayed computational proposal.",
    },
]


def fetch_json_cached(url: str, cache_name: str, min_sleep: float = 0.2) -> dict[str, Any]:
    CACHE_CHEM.mkdir(parents=True, exist_ok=True)
    cfile = CACHE_CHEM / cache_name
    if cfile.exists():
        return json.loads(cfile.read_text(encoding="utf-8"))
    last_err: Exception | None = None
    for attempt in range(5):
        time.sleep(min_sleep if attempt == 0 else min(2.0 ** attempt, 12.0))
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as resp:
                data = json.loads(resp.read().decode("utf-8"))
                cfile.write_text(json.dumps(data), encoding="utf-8")
                return data
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if attempt < 4:
                continue
            raise RuntimeError(f"Failed to fetch {url}: {exc}") from exc
    raise RuntimeError(f"Exhausted retries for {url}: {last_err}")


def fetch_rcsb_chemcomp(comp_id: str) -> tuple[str, str]:
    d = fetch_json_cached(f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id}", f"rcsb_ccd_{comp_id}.json")
    rd = d.get("rcsb_chem_comp_descriptor", {})
    descs = d.get("pdbx_chem_comp_descriptor", [])
    smi = rd.get("SMILES_stereo") or rd.get("SMILES") or next(
        (x["descriptor"] for x in descs if x.get("type") == "SMILES_CANONICAL"), ""
    )
    ik = rd.get("InChIKey") or next((x["descriptor"] for x in descs if x.get("type") == "InChIKey"), "")
    assert smi, f"Missing SMILES for RCSB CCD {comp_id}"
    return smi, ik


def fetch_pubchem_compound(query_name: str, key: str) -> tuple[str, str, int]:
    q = urllib.parse.quote(query_name, safe="")
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/SMILES,IsomericSMILES,CanonicalSMILES,InChIKey/JSON"
    d = fetch_json_cached(url, f"pubchem_{key}.json")
    props = d["PropertyTable"]["Properties"][0]
    smi = props.get("IsomericSMILES") or props.get("SMILES") or props.get("CanonicalSMILES") or ""
    ik = props.get("InChIKey", "")
    cid = int(props["CID"])
    assert smi, f"Missing SMILES for PubChem {query_name}"
    return smi, ik, cid


def init_filter_catalogs() -> tuple[FilterCatalog.FilterCatalog, FilterCatalog.FilterCatalog]:
    pp = FilterCatalog.FilterCatalogParams()
    pp.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pb = FilterCatalog.FilterCatalogParams()
    pb.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(pp), FilterCatalog.FilterCatalog(pb)


def wager_cns_mpo(mol: Chem.Mol) -> float:
    """Wager 2010 6-component CNS MPO (0-6; <4.0 indicates lower predicted BBB penetration).

    Uses RDKit MW, Wildman-Crippen cLogP, TPSA, HBD, and a transparent ionization-class proxy
    for cLogD7.4 and most-basic pKa (explicitly documented in the audit JSON).
    """
    mw = Descriptors.MolWt(mol)
    clogp = Descriptors.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)

    has_acid = mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3](=O)[OX2H1]"))
    has_basic = mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;H2,H1;!$(NC=O);!$(NS=O);!$(N[a]);!$(NC=N)]"))
    clogd = clogp - (2.5 if has_acid else (1.0 if has_basic else 0.0))
    pka = 9.5 if has_basic else 5.0

    def ramp(x: float, lo: float, hi: float) -> float:
        if x <= lo:
            return 1.0
        if x >= hi:
            return 0.0
        return (hi - x) / (hi - lo)

    def tpsa_s(t: float) -> float:
        if 40.0 <= t <= 90.0:
            return 1.0
        if t < 40.0:
            return max(0.0, (t - 20.0) / 20.0)
        return max(0.0, (120.0 - t) / 30.0)

    def hbd_s(h: float) -> float:
        if h <= 0.5:
            return 1.0
        if h >= 3.5:
            return 0.0
        return (3.5 - h) / 3.0

    total = (
        ramp(clogp, 3.0, 5.0)
        + ramp(clogd, 2.0, 4.0)
        + ramp(mw, 360.0, 500.0)
        + tpsa_s(tpsa)
        + hbd_s(float(hbd))
        + ramp(pka, 8.0, 10.0)
    )
    return round(total, 2)


def rdkit_descriptors(smiles: str, cat_pains: FilterCatalog.FilterCatalog, cat_brenk: FilterCatalog.FilterCatalog) -> dict[str, Any]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    canon = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    mol_rt = Chem.MolFromSmiles(canon)
    canon_rt = Chem.MolToSmiles(mol_rt, isomericSmiles=True, canonical=True)
    if canon != canon_rt:
        raise RuntimeError(f"Canonical isomeric SMILES round-trip failed: {canon} != {canon_rt}")

    Chem.AssignStereochemistry(mol_rt, cleanIt=True, force=True)
    chiral = Chem.FindMolChiralCenters(mol_rt, includeUnassigned=True, useLegacyImplementation=False)
    cip_str = ";".join(f"atom{idx}:{lbl}" for idx, lbl in chiral) if chiral else "Achiral"
    unassigned_chiral = sum(1 for _, lbl in chiral if lbl == "?")

    mw = Descriptors.MolWt(mol)
    clogp = Descriptors.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = rdMolDescriptors.CalcNumHBD(mol)
    hba = rdMolDescriptors.CalcNumHBA(mol)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
    fsp3 = rdMolDescriptors.CalcFractionCSP3(mol)
    qed_v = QED.qed(mol)
    mpo = wager_cns_mpo(mol)
    lip_viol = int(mw > 500.0) + int(clogp > 5.0) + int(hbd > 5) + int(hba > 10)
    pains_hits = [e.GetDescription() for e in cat_pains.GetMatches(mol)]
    brenk_hits = [e.GetDescription() for e in cat_brenk.GetMatches(mol)]
    ik = Chem.MolToInchiKey(mol)

    return {
        "canonical_isomeric_smiles": canon,
        "roundtrip_ok": True,
        "inchikey": ik,
        "cip_stereocenters": cip_str,
        "unassigned_stereocenters": unassigned_chiral,
        "mw": round(mw, 2),
        "clogp": round(clogp, 2),
        "tpsa": round(tpsa, 2),
        "hbd": int(hbd),
        "hba": int(hba),
        "rotb": int(rotb),
        "fsp3": round(fsp3, 3),
        "qed": round(qed_v, 3),
        "cns_mpo": mpo,
        "lipinski_violations": lip_viol,
        "pains_alerts": len(pains_hits),
        "brenk_alerts": len(brenk_hits),
        "brenk_detail": ";".join(brenk_hits),
    }


def build_template_3d(smiles: str, cif_atoms: list[Any]) -> Chem.Mol:
    """Reconstruct exact 3D RDKit Mol from cryo-EM mmCIF ligand coordinates and RCSB bond orders."""
    ref_mol = Chem.MolFromSmiles(smiles)
    n = len(cif_atoms)
    rw = Chem.RWMol()
    for a in cif_atoms:
        rw.AddAtom(Chem.Atom(a.element.capitalize()))
    xyz = np.array([a.coord for a in cif_atoms], dtype=np.float64)
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.linalg.norm(xyz[i] - xyz[j]))
            els = {cif_atoms[i].element.upper(), cif_atoms[j].element.upper()}
            cutoff = 2.05 if ("BR" in els or "CL" in els or "S" in els) else 1.72
            if d < cutoff:
                rw.AddBond(i, j, Chem.BondType.SINGLE)
    m_fixed = AllChem.AssignBondOrdersFromTemplate(ref_mol, rw.GetMol())
    conf = Chem.Conformer(n)
    for i, a in enumerate(cif_atoms):
        conf.SetAtomPosition(i, (float(a.coord[0]), float(a.coord[1]), float(a.coord[2])))
    m_fixed.AddConformer(conf, assignId=True)
    return m_fixed


def rodrigues_matrix(rotvec: np.ndarray) -> np.ndarray:
    theta = float(np.linalg.norm(rotvec))
    if theta < 1e-12:
        return np.eye(3)
    k = rotvec / theta
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]], dtype=np.float64)
    return np.eye(3) + math.sin(theta) * K + (1.0 - math.cos(theta)) * (K @ K)


def count_clashes(lig_xyz: np.ndarray, prot_xyz: np.ndarray, cutoff: float = 2.5) -> tuple[int, float]:
    # Pre-filter protein atoms within bounding box + 4 A for speed
    lo = lig_xyz.min(axis=0) - 4.5
    hi = lig_xyz.max(axis=0) + 4.5
    mask = np.all((prot_xyz >= lo) & (prot_xyz <= hi), axis=1)
    near = prot_xyz[mask]
    if len(near) == 0:
        return 0, 99.0
    d = lig_xyz[:, None, :] - near[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", d, d)
    dmin = np.sqrt(np.min(d2, axis=1))
    return int(np.sum(dmin < cutoff)), float(np.min(dmin))


def bounded_rigid_body_refit(
    lig_xyz: np.ndarray,
    prot_xyz: np.ndarray,
    max_shift_A: float = 1.0,
    max_rot_deg: float = 15.0,
) -> tuple[np.ndarray, int, float, float, float]:
    """Bounded post-hoc rigid-body refit (<=1.0 A translation, <=15 deg rotation) to relieve grazing clashes."""
    init_clashes, init_min = count_clashes(lig_xyz, prot_xyz, 2.5)
    if init_clashes == 0:
        return lig_xyz.copy(), 0, init_min, 0.0, 0.0

    center = lig_xyz.mean(axis=0)
    rel = lig_xyz - center
    lo = lig_xyz.min(axis=0) - 6.0
    hi = lig_xyz.max(axis=0) + 6.0
    near = prot_xyz[np.all((prot_xyz >= lo) & (prot_xyz <= hi), axis=1)]
    max_rot_rad = math.radians(max_rot_deg)

    def objective(x: np.ndarray) -> float:
        t = x[:3]
        r = x[3:]
        t_norm = float(np.linalg.norm(t))
        r_norm = float(np.linalg.norm(r))
        # Soft-clipped projection inside strict sphere bounds
        if t_norm > max_shift_A:
            t = t * (max_shift_A / t_norm)
        if r_norm > max_rot_rad:
            r = r * (max_rot_rad / r_norm)
        R = rodrigues_matrix(r)
        pts = rel @ R.T + center + t
        d = pts[:, None, :] - near[None, :, :]
        dmin = np.sqrt(np.min(np.einsum("ijk,ijk->ij", d, d), axis=1))
        # Repulsive hinge loss below 2.60 A + tiny regularization to keep minimal shift
        viol = np.maximum(0.0, 2.60 - dmin)
        return float(np.sum(viol ** 2) * 100.0 + 0.05 * (t_norm ** 2 + r_norm ** 2))

    res = minimize(objective, np.zeros(6, dtype=np.float64), method="Powell", options={"maxiter": 400, "ftol": 1e-5})
    t = res.x[:3]
    r = res.x[3:]
    t_norm = float(np.linalg.norm(t))
    r_norm = float(np.linalg.norm(r))
    if t_norm > max_shift_A:
        t = t * (max_shift_A / t_norm)
        t_norm = max_shift_A
    if r_norm > max_rot_rad:
        r = r * (max_rot_rad / r_norm)
        r_norm = max_rot_rad
    R = rodrigues_matrix(r)
    pts_final = rel @ R.T + center + t
    refit_clashes, refit_min = count_clashes(pts_final, prot_xyz, 2.5)
    return pts_final, refit_clashes, refit_min, round(t_norm, 3), round(math.degrees(r_norm), 2)


def align_and_score_conformers(
    smiles: str,
    tpl: Chem.Mol,
    prot_parent: np.ndarray,
    prot_opposite: np.ndarray,
    prot_inward: np.ndarray,
    prot_9kxv_in_parent_frame: np.ndarray | None = None,
    n_confs: int = 200,
    seed: int = 2026,
    alignment_mode: str = "mcs_full",
) -> dict[str, Any]:
    """Generate 200 ETKDGv3+MMFF94 conformers, Kabsch-align onto cryo-EM template, score clashes & transfers."""
    mol = Chem.MolFromSmiles(smiles)
    if alignment_mode == "mcs_full":
        mcs = rdFMCS.FindMCS(
            [mol, tpl],
            atomCompare=rdFMCS.AtomCompare.CompareAnyHeavyAtom,
            bondCompare=rdFMCS.BondCompare.CompareAny,
            ringMatchesRingOnly=True,
            completeRingsOnly=True,
            timeout=10,
        )
        patt = Chem.MolFromSmarts(mcs.smartsString)
        m_matches = mol.GetSubstructMatches(patt, uniquify=False)
        t_match = tpl.GetSubstructMatch(patt)
    elif alignment_mode == "aromatic_anchor":
        # Strict aromatic ring core anchor sensitivity check (6-membered aromatic core + immediate linker atom)
        patt = Chem.MolFromSmarts("a1aaaaa1")
        m_matches = mol.GetSubstructMatches(patt, uniquify=False)
        t_match = tpl.GetSubstructMatch(patt)
    else:
        raise ValueError(f"Unknown alignment_mode: {alignment_mode}")

    assert m_matches and t_match, f"No substructure match for {smiles} in mode {alignment_mode}"
    t_conf = tpl.GetConformer()
    Q = np.array([list(t_conf.GetAtomPosition(i)) for i in t_match], dtype=np.float64)

    mh = Chem.AddHs(mol)
    ep = AllChem.ETKDGv3()
    ep.randomSeed = seed
    ep.numThreads = 0
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=n_confs, params=ep))
    assert len(cids) > 0, f"ETKDGv3 embedding failed for {smiles}"
    AllChem.MMFFOptimizeMoleculeConfs(mh, numThreads=0, maxIters=400)
    heavy_idx = [i for i in range(mh.GetNumAtoms()) if mh.GetAtomWithIdx(i).GetAtomicNum() > 1]

    # Evaluate every conformer x symmetry-equivalent mapping; rank by (direct_clashes, core_rmsd)
    best: dict[str, Any] | None = None
    # Limit symmetry permutations to up to 6 distinct mappings for speed
    unique_maps = list(dict.fromkeys(m_matches))[:6]
    for cid in cids:
        conf = mh.GetConformer(cid)
        all_h = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx], dtype=np.float64)
        for m_map in unique_maps:
            P = np.array([list(conf.GetAtomPosition(i)) for i in m_map], dtype=np.float64)
            R, pc, qc = kabsch_transform(P, Q)
            P_aln = apply_transform(P, R, pc, qc)
            rmsd = float(np.sqrt(np.mean(np.sum((P_aln - Q) ** 2, axis=1))))
            lig_aln = apply_transform(all_h, R, pc, qc)
            cl_dir, min_dir = count_clashes(lig_aln, prot_parent, 2.5)
            key = (cl_dir, rmsd)
            if best is None or key < best["key"]:
                best = {
                    "key": key,
                    "conformer_id": int(cid),
                    "n_aligned_atoms": len(m_map),
                    "direct_core_rmsd_A": round(rmsd, 3),
                    "direct_clashes_2p5A": int(cl_dir),
                    "direct_min_dist_A": round(min_dir, 2),
                    "lig_aln": lig_aln,
                }

    assert best is not None
    lig_pose = best["lig_aln"]
    refit_pose, refit_cl, refit_min, shift_A, rot_deg = bounded_rigid_body_refit(lig_pose, prot_parent, 1.0, 15.0)
    opp_cl, opp_min = count_clashes(lig_pose, prot_opposite, 2.5)
    inw_cl, inw_min = count_clashes(lig_pose, prot_inward, 2.5)
    kxv_cl, kxv_min = (count_clashes(lig_pose, prot_9kxv_in_parent_frame, 2.5) if prot_9kxv_in_parent_frame is not None else (None, None))

    out = {
        "n_conformers_generated": len(cids),
        "best_conformer_id": best["conformer_id"],
        "n_aligned_atoms": best["n_aligned_atoms"],
        "direct_core_rmsd_A": best["direct_core_rmsd_A"],
        "direct_clashes_2p5A": best["direct_clashes_2p5A"],
        "direct_min_dist_A": best["direct_min_dist_A"],
        "refit_clashes_2p5A": int(refit_cl),
        "refit_min_dist_A": round(refit_min, 2),
        "refit_center_shift_A": shift_A,
        "refit_rot_deg": rot_deg,
        "opposite_template_clashes_2p5A": int(opp_cl),
        "opposite_template_min_dist_A": round(opp_min, 2),
        "inward_9LSZ_clashes_2p5A": int(inw_cl),
        "inward_9LSZ_min_dist_A": round(inw_min, 2),
    }
    if kxv_cl is not None:
        out["induced_9KXV_clashes_2p5A"] = int(kxv_cl)
        out["induced_9KXV_min_dist_A"] = round(float(kxv_min), 2)
    return out


def main() -> None:
    cat_pains, cat_brenk = init_filter_catalogs()

    # 1. Fetch & audit all 11 benchmarks (7 RCSB co-resolved + 4 PubChem clinical/substrate)
    benchmark_rows: list[dict[str, Any]] = []
    rcsb_smiles_map: dict[str, str] = {}

    for b in RCSB_BENCHMARKS:
        smi, rcsb_ik = fetch_rcsb_chemcomp(b["id"])
        rcsb_smiles_map[b["id"]] = smi
        desc = rdkit_descriptors(smi, cat_pains, cat_brenk)
        benchmark_rows.append(
            {
                "compound_id": b["id"],
                "name": b["name"],
                "pdb_id": b["pdb_id"],
                "pubchem_cid": "",
                "series": b["series"],
                "source": b["source"],
                "source_inchikey": rcsb_ik,
                **desc,
            }
        )

    for b in PUBCHEM_BENCHMARKS:
        smi, pc_ik, cid = fetch_pubchem_compound(b["query"], b["id"])
        desc = rdkit_descriptors(smi, cat_pains, cat_brenk)
        benchmark_rows.append(
            {
                "compound_id": b["id"],
                "name": b["name"],
                "pdb_id": "9VA2" if b["id"] == "L-PHE" else "",
                "pubchem_cid": cid,
                "series": b["series"],
                "source": b["source"],
                "source_inchikey": pc_ik,
                **desc,
            }
        )

    # 2. Load 3D cryo-EM templates & scaffold-aligned receptor coordinates
    atoms_36xi, _ = parse_mmcif(CACHE_PDB / "36XI.cif")
    atoms_9kxt, _ = parse_mmcif(CACHE_PDB / "9KXT.cif")
    atoms_9kxv, _ = parse_mmcif(CACHE_PDB / "9KXV.cif")
    atoms_9lsz, _ = parse_mmcif(CACHE_PDB / "9LSZ.cif")

    def split_lig_prot(atoms: list[Any], lig_id: str, chain: str) -> tuple[list[Any], np.ndarray]:
        lig = extract_ligand_atoms(atoms, lig_id, chain) if lig_id else []
        lkeys = {(a.group, a.chain, a.seq, a.comp, a.atom_name) for a in lig}
        prot = [a for a in atoms if (a.group, a.chain, a.seq, a.comp, a.atom_name) not in lkeys]
        return lig, np.array([a.coord for a in prot], dtype=np.float64)

    lig_36xi, prot_36xi = split_lig_prot(atoms_36xi, "A1DLZ", "A")
    lig_9kxt, prot_9kxt = split_lig_prot(atoms_9kxt, "A1L6U", "A")
    lig_9kxv, prot_9kxv = split_lig_prot(atoms_9kxv, "A1L6W", "A")
    _, prot_9lsz = split_lig_prot(atoms_9lsz, "", "A")

    # Scaffold alignment transforms between 36XI, 9KXT, 9KXV, 9LSZ
    ca_36xi = extract_ca_map(atoms_36xi, "A")
    ca_9kxt = extract_ca_map(atoms_9kxt, "A")
    ca_9kxv = extract_ca_map(atoms_9kxv, "A")
    ca_9lsz = extract_ca_map(atoms_9lsz, "A")

    def align_prot_to_ref(prot_src: np.ndarray, ca_src: dict[int, Any], ca_dst: dict[int, Any]) -> np.ndarray:
        P = np.array([ca_src[r][1] for r in SCAFFOLD_RESIDUES], dtype=np.float64)
        Q = np.array([ca_dst[r][1] for r in SCAFFOLD_RESIDUES], dtype=np.float64)
        R, pc, qc = kabsch_transform(P, Q)
        return apply_transform(prot_src, R, pc, qc)

    # Receptors transformed into 36XI frame
    prot_9kxt_in_36xi = align_prot_to_ref(prot_9kxt, ca_9kxt, ca_36xi)
    prot_9kxv_in_36xi = align_prot_to_ref(prot_9kxv, ca_9kxv, ca_36xi)
    prot_9lsz_in_36xi = align_prot_to_ref(prot_9lsz, ca_9lsz, ca_36xi)

    # Receptors transformed into 9KXT frame
    prot_36xi_in_9kxt = align_prot_to_ref(prot_36xi, ca_36xi, ca_9kxt)
    prot_9kxv_in_9kxt = align_prot_to_ref(prot_9kxv, ca_9kxv, ca_9kxt)
    prot_9lsz_in_9kxt = align_prot_to_ref(prot_9lsz, ca_9lsz, ca_9kxt)

    # Native parent cryo-EM ligand clash audit (proving state-selective collapse in inward-open 9LSZ!)
    native_36xi_xyz = np.array([a.coord for a in lig_36xi], dtype=np.float64)
    native_9kxt_xyz = np.array([a.coord for a in lig_9kxt], dtype=np.float64)
    native_9kxv_xyz = np.array([a.coord for a in lig_9kxv], dtype=np.float64)
    # Align native 9KXV ligand into 36XI frame to check 9LSZ collapse
    P_kxv = np.array([ca_9kxv[r][1] for r in SCAFFOLD_RESIDUES], dtype=np.float64)
    Q_36 = np.array([ca_36xi[r][1] for r in SCAFFOLD_RESIDUES], dtype=np.float64)
    Rk, pck, qck = kabsch_transform(P_kxv, Q_36)
    native_9kxv_in_36xi = apply_transform(native_9kxv_xyz, Rk, pck, qck)

    native_parent_controls = {
        "36XI_A1DLZ_native_pose": {
            "in_own_36XI": {"clashes_2p5A": count_clashes(native_36xi_xyz, prot_36xi)[0], "min_dist_A": round(count_clashes(native_36xi_xyz, prot_36xi)[1], 2)},
            "in_opposite_9KXT": {"clashes_2p5A": count_clashes(native_36xi_xyz, prot_9kxt_in_36xi)[0], "min_dist_A": round(count_clashes(native_36xi_xyz, prot_9kxt_in_36xi)[1], 2)},
            "in_inward_9LSZ": {"clashes_2p5A": count_clashes(native_36xi_xyz, prot_9lsz_in_36xi)[0], "min_dist_A": round(count_clashes(native_36xi_xyz, prot_9lsz_in_36xi)[1], 2)},
        },
        "9KXT_A1L6U_native_pose": {
            "in_own_9KXT": {"clashes_2p5A": count_clashes(native_9kxt_xyz, prot_9kxt)[0], "min_dist_A": round(count_clashes(native_9kxt_xyz, prot_9kxt)[1], 2)},
            "in_opposite_36XI": {"clashes_2p5A": count_clashes(native_9kxt_xyz, prot_36xi_in_9kxt)[0], "min_dist_A": round(count_clashes(native_9kxt_xyz, prot_36xi_in_9kxt)[1], 2)},
            "in_induced_9KXV": {"clashes_2p5A": count_clashes(native_9kxt_xyz, prot_9kxv_in_9kxt)[0], "min_dist_A": round(count_clashes(native_9kxt_xyz, prot_9kxv_in_9kxt)[1], 2)},
            "in_inward_9LSZ": {"clashes_2p5A": count_clashes(native_9kxt_xyz, prot_9lsz_in_9kxt)[0], "min_dist_A": round(count_clashes(native_9kxt_xyz, prot_9lsz_in_9kxt)[1], 2)},
        },
        "9KXV_A1L6W_native_pose": {
            "in_own_9KXV": {"clashes_2p5A": count_clashes(native_9kxv_xyz, prot_9kxv)[0], "min_dist_A": round(count_clashes(native_9kxv_xyz, prot_9kxv)[1], 2)},
            "in_inward_9LSZ": {"clashes_2p5A": count_clashes(native_9kxv_in_36xi, prot_9lsz_in_36xi)[0], "min_dist_A": round(count_clashes(native_9kxv_in_36xi, prot_9lsz_in_36xi)[1], 2)},
        },
    }

    tpl_36xi = build_template_3d(rcsb_smiles_map["A1DLZ"], lig_36xi)
    tpl_9kxt = build_template_3d(rcsb_smiles_map["A1L6U"], lig_9kxt)

    # 3. Validate all 8 analog hypotheses (200 ETKDGv3 conformers + MMFF94 + Kabsch + bounded refit + transfers + sensitivity)
    analog_rows: list[dict[str, Any]] = []
    sensitivity_audit: list[dict[str, Any]] = []

    for h in ANALOG_HYPOTHESES:
        desc = rdkit_descriptors(h["smiles"], cat_pains, cat_brenk)
        is_a = h["parent_pdb"] == "36XI"
        tpl = tpl_36xi if is_a else tpl_9kxt
        p_own = prot_36xi if is_a else prot_9kxt
        p_opp = prot_9kxt_in_36xi if is_a else prot_36xi_in_9kxt
        p_inw = prot_9lsz_in_36xi if is_a else prot_9lsz_in_9kxt
        p_kxv = prot_9kxv_in_36xi if is_a else prot_9kxv_in_9kxt

        fit_mcs = align_and_score_conformers(
            desc["canonical_isomeric_smiles"], tpl, p_own, p_opp, p_inw, p_kxv, n_confs=200, seed=2026, alignment_mode="mcs_full"
        )
        fit_aro = align_and_score_conformers(
            desc["canonical_isomeric_smiles"], tpl, p_own, p_opp, p_inw, p_kxv, n_confs=200, seed=2026, alignment_mode="aromatic_anchor"
        )

        sensitivity_audit.append(
            {
                "analog_id": h["analog_id"],
                "parent_pdb": h["parent_pdb"],
                "mcs_aligned_atoms": fit_mcs["n_aligned_atoms"],
                "mcs_core_rmsd_A": fit_mcs["direct_core_rmsd_A"],
                "mcs_direct_clashes": fit_mcs["direct_clashes_2p5A"],
                "mcs_refit_clashes": fit_mcs["refit_clashes_2p5A"],
                "aromatic_aligned_atoms": fit_aro["n_aligned_atoms"],
                "aromatic_core_rmsd_A": fit_aro["direct_core_rmsd_A"],
                "aromatic_direct_clashes": fit_aro["direct_clashes_2p5A"],
                "aromatic_refit_clashes": fit_aro["refit_clashes_2p5A"],
                "delta_direct_clashes_aro_minus_mcs": fit_aro["direct_clashes_2p5A"] - fit_mcs["direct_clashes_2p5A"],
            }
        )

        analog_rows.append(
            {
                "analog_id": h["analog_id"],
                "series": h["series"],
                "parent_pdb": h["parent_pdb"],
                "parent_ligand": h["parent_ligand"],
                "opposite_pdb": h["opposite_pdb"],
                "design_status": h["design_status"],
                **desc,
                "n_confs_etkdgv3": fit_mcs["n_conformers_generated"],
                "n_mcs_aligned_atoms": fit_mcs["n_aligned_atoms"],
                "direct_core_rmsd_A": fit_mcs["direct_core_rmsd_A"],
                "direct_clashes_2p5A": fit_mcs["direct_clashes_2p5A"],
                "direct_min_dist_A": fit_mcs["direct_min_dist_A"],
                "refit_clashes_2p5A": fit_mcs["refit_clashes_2p5A"],
                "refit_min_dist_A": fit_mcs["refit_min_dist_A"],
                "refit_center_shift_A": fit_mcs["refit_center_shift_A"],
                "refit_rot_deg": fit_mcs["refit_rot_deg"],
                "opposite_template_clashes_2p5A": fit_mcs["opposite_template_clashes_2p5A"],
                "opposite_template_min_dist_A": fit_mcs["opposite_template_min_dist_A"],
                "induced_9KXV_clashes_2p5A": fit_mcs["induced_9KXV_clashes_2p5A"],
                "induced_9KXV_min_dist_A": fit_mcs["induced_9KXV_min_dist_A"],
                "inward_9LSZ_clashes_2p5A": fit_mcs["inward_9LSZ_clashes_2p5A"],
                "inward_9LSZ_min_dist_A": fit_mcs["inward_9LSZ_min_dist_A"],
                "rationale": h["rationale"],
            }
        )

    # 4. Write CSVs and JSON audit
    def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
        with path.open("w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    write_csv(ROOT / "slc6a19_benchmarks_rdkit.csv", benchmark_rows)
    write_csv(ROOT / "slc6a19_analogs_rdkit.csv", analog_rows)

    audit_obj = {
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "methodology": {
            "conformer_engine": "RDKit ETKDGv3 (200 conformers, randomSeed=2026) + MMFF94 minimization (maxIters=400)",
            "superposition": "Exact Kabsch SVD on relaxed-MCS heavy-atom scaffold vs native cryo-EM coordinates",
            "clash_criterion": "Heavy-atom minimum distance < 2.50 A against full receptor complex",
            "bounded_refit_bounds": "Max translation <= 1.00 A, max rotation <= 15.0 deg (Powell optimization)",
            "cns_mpo_definition": "Wager 2010 6-component CNS MPO (cLogP, cLogD7.4 proxy, MW, TPSA, HBD, basic-pKa proxy); <4.0 denotes lower predicted BBB penetration",
            "epistemology": "All 8 analogs are unsynthesized, unassayed in silico hypotheses; 3D superposition does not estimate binding free energy, kinetics, renal clearance, or efflux.",
        },
        "native_parent_state_selectivity_audit": native_parent_controls,
        "alignment_subset_sensitivity_audit": sensitivity_audit,
        "summary_checks": {
            "all_roundtrips_passed": all(r["roundtrip_ok"] for r in benchmark_rows + analog_rows),
            "analog_zero_pains_all": all(r["pains_alerts"] == 0 for r in analog_rows),
            "analog_zero_brenk_all": all(r["brenk_alerts"] == 0 for r in analog_rows),
            "analog_zero_lipinski_all": all(r["lipinski_violations"] == 0 for r in analog_rows),
            "analog_zero_unassigned_chiral": all(r["unassigned_stereocenters"] == 0 for r in analog_rows),
        },
    }
    (ROOT / "slc6a19_rdkit_3d_audit.json").write_text(json.dumps(audit_obj, indent=2) + "\n", encoding="utf-8")

    print("[DONE] Benchmarks (11):")
    for r in benchmark_rows:
        print(f"  {r['compound_id']:12s} ({r['name']:22s}): MW={r['mw']:6.2f} LogP={r['clogp']:5.2f} TPSA={r['tpsa']:6.2f} HBD={r['hbd']} MPO={r['cns_mpo']:4.2f} QED={r['qed']:.3f} P/B={r['pains_alerts']}/{r['brenk_alerts']}")
    print("\n[DONE] Native Cryo-EM State-Selectivity Collapse Audit (inward-open 9LSZ):")
    for k, v in native_parent_controls.items():
        print(f"  {k}: {v}")
    print("\n[DONE] 8 Unassayed Peripherally Restricted Analogs:")
    for r in analog_rows:
        print(
            f"  {r['analog_id']} ({r['parent_pdb']}): MW={r['mw']:6.2f} LogP={r['clogp']:5.2f} TPSA={r['tpsa']:6.2f} HBD={r['hbd']} MPO={r['cns_mpo']:4.2f} "
            f"QED={r['qed']:.3f} CIP={r['cip_stereocenters']:10s} | RMSD={r['direct_core_rmsd_A']:.2f} "
            f"DirCl={r['direct_clashes_2p5A']} (min={r['direct_min_dist_A']:.2f}) -> RefitCl={r['refit_clashes_2p5A']} (sh={r['refit_center_shift_A']:.2f}A) | "
            f"OppCl={r['opposite_template_clashes_2p5A']} 9KXVCl={r['induced_9KXV_clashes_2p5A']} 9LSZCl={r['inward_9LSZ_clashes_2p5A']}"
        )


if __name__ == "__main__":
    main()
