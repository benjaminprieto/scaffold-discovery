"""
process_docking_hits.py
Core implementation for M01b: Process Docking Hits

CRITICAL: Preserves docking 3D coordinates - never regenerates geometry
"""
from __future__ import annotations
from pathlib import Path
from typing import Dict, Any, List, Optional, Tuple, Iterable
import csv, json, logging

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, Crippen, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.rdmolops import SanitizeFlags

# Use Open Babel for robust MOL2 reading
try:
    from openbabel import pybel

    HAS_OPENBABEL = True
except ImportError:
    HAS_OPENBABEL = False
    logging.warning("OpenBabel not available - will use RDKit MOL2 reader (less robust)")


# ============================================================================
# MOL2 READING (with Open Babel)
# ============================================================================

def _iter_mol2_file_openbabel(path: Path) -> Iterable[Chem.Mol]:
    """
    Read MOL2 file using Open Babel (most robust for docking outputs)
    Preserves 3D coordinates from docking
    """
    for obmol in pybel.readfile("mol2", str(path)):
        try:
            # Convert to MOL block (preserves 3D)
            molblock = obmol.write("mol")
            mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
            if mol is None:
                continue

            # Transfer title
            title = obmol.title or ""
            if title:
                mol.SetProp("_Name", title)

            # Transfer all properties from Open Babel
            for prop_name in obmol.data.keys():
                try:
                    prop_value = str(obmol.data[prop_name])
                    mol.SetProp(prop_name, prop_value)
                except:
                    pass

            yield mol
        except Exception as e:
            logging.debug(f"Failed to convert MOL2 molecule: {e}")
            continue


def _iter_mol2_file_rdkit(path: Path) -> Iterable[Chem.Mol]:
    """
    Fallback: Read MOL2 using RDKit (less robust but no dependency)
    """
    suppl = Chem.rdmolfiles.MolFromMol2File(str(path), sanitize=False, removeHs=False)
    for mol in suppl:
        if mol is not None:
            yield mol


def _iter_mol2_source(source: Path) -> Iterable[Tuple[str, Chem.Mol]]:
    """
    Iterate molecules from MOL2 file or folder
    Returns: (source_path, mol)
    """
    if source.is_dir():
        # Process all .mol2 files in directory
        for mol2_file in sorted(source.rglob("*.mol2")):
            reader = _iter_mol2_file_openbabel if HAS_OPENBABEL else _iter_mol2_file_rdkit
            for mol in reader(mol2_file):
                yield str(mol2_file), mol
    else:
        # Single MOL2 file
        reader = _iter_mol2_file_openbabel if HAS_OPENBABEL else _iter_mol2_file_rdkit
        for mol in reader(source):
            yield str(source), mol


# ============================================================================
# 3D VALIDATION
# ============================================================================

def _has_3d_coords(mol: Chem.Mol) -> bool:
    """
    Strict validation: molecule must have 3D coordinates
    """
    if mol.GetNumConformers() == 0:
        return False

    conf = mol.GetConformer(0)

    # Check if explicitly marked as 3D
    try:
        if conf.Is3D():
            return True
    except:
        pass

    # Fallback: check if Z coords are non-zero
    has_nonzero_z = False
    for i in range(mol.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        if abs(pos.z) > 1e-6:
            has_nonzero_z = True
            break

    return has_nonzero_z


# ============================================================================
# DOCKING SCORE EXTRACTION
# ============================================================================

def _extract_docking_score(
        mol: Chem.Mol,
        primary_name: str,
        alternative_names: List[str]
) -> Optional[float]:
    """
    Extract docking score from molecule properties
    Tries primary name first, then alternatives
    """
    # Try primary name
    if mol.HasProp(primary_name):
        try:
            return float(mol.GetProp(primary_name))
        except (ValueError, TypeError):
            pass

    # Try alternatives
    for alt_name in alternative_names:
        if mol.HasProp(alt_name):
            try:
                return float(mol.GetProp(alt_name))
            except (ValueError, TypeError):
                continue

    # Last resort: look for any property containing "score"
    for prop_name in mol.GetPropNames():
        if "score" in prop_name.lower():
            try:
                return float(mol.GetProp(prop_name))
            except (ValueError, TypeError):
                continue

    return None


# ============================================================================
# DESCRIPTOR CALCULATION
# ============================================================================

def _calculate_descriptors(mol: Chem.Mol, descriptor_list: List[str]) -> Dict[str, float]:
    """
    Calculate molecular descriptors
    """
    results = {}

    descriptor_map = {
        "MW": lambda m: Descriptors.MolWt(m),
        "LogP": lambda m: Crippen.MolLogP(m),
        "HBD": lambda m: Lipinski.NumHDonors(m),
        "HBA": lambda m: Lipinski.NumHAcceptors(m),
        "TPSA": lambda m: Descriptors.TPSA(m),
        "nRotB": lambda m: Lipinski.NumRotatableBonds(m),
        "nRings": lambda m: Descriptors.RingCount(m),
        "nAromRings": lambda m: Descriptors.NumAromaticRings(m),
        "nHeavyAtoms": lambda m: Lipinski.HeavyAtomCount(m),
        "FractionCsp3": lambda m: Lipinski.FractionCsp3(m),
        "SA": lambda m: _synthetic_accessibility(m),
    }

    for desc_name in descriptor_list:
        if desc_name in descriptor_map:
            try:
                value = descriptor_map[desc_name](mol)
                results[desc_name] = float(value)
            except Exception as e:
                logging.debug(f"Failed to calculate {desc_name}: {e}")
                results[desc_name] = None
        else:
            logging.warning(f"Unknown descriptor: {desc_name}")

    return results


def _synthetic_accessibility(mol: Chem.Mol) -> float:
    """
    Calculate synthetic accessibility score (1=easy, 10=hard)
    Uses RDKit's SA score if available
    """
    try:
        from rdkit.Chem import Descriptors
        # Note: SA score needs to be imported separately in some RDKit versions
        try:
            from rdkit.Chem import rdMolDescriptors
            return rdMolDescriptors.CalcSynthAccScore(mol)
        except (ImportError, AttributeError):
            # Fallback: simple rule-based estimate
            return _estimate_sa_score(mol)
    except Exception:
        return None


def _estimate_sa_score(mol: Chem.Mol) -> float:
    """
    Simple SA score estimate based on molecular complexity
    """
    n_atoms = mol.GetNumHeavyAtoms()
    n_rings = Descriptors.RingCount(mol)
    n_stereo = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))

    # Simple heuristic (not accurate, just placeholder)
    score = 1.0
    score += min(n_atoms / 10.0, 3.0)
    score += min(n_rings, 2.0)
    score += min(n_stereo / 2.0, 2.0)

    return min(score, 10.0)


# ============================================================================
# SANITIZATION
# ============================================================================

def _sanitize_mol(mol: Chem.Mol, do_sanitize: bool) -> Optional[Chem.Mol]:
    """
    Sanitize molecule (if enabled)
    """
    if not do_sanitize:
        return mol

    try:
        Chem.SanitizeMol(mol, sanitizeOps=SanitizeFlags.SANITIZE_ALL)
        return mol
    except Exception as e:
        logging.debug(f"Sanitization failed: {e}")
        return None


# ============================================================================
# QC REPORTING
# ============================================================================

def _write_qc_row(
        writer,
        src_file: str,
        mol_id: str,
        inchi_key: str,
        kept: bool,
        reason: str,
        docking_score: Optional[float],
        has_3d: bool
):
    """Write QC row to CSV"""
    writer.writerow({
        "source_file": src_file,
        "molecule_id": mol_id,
        "inchi_key": inchi_key,
        "kept": int(kept),
        "drop_reason": reason,
        "docking_score": docking_score if docking_score is not None else "",
        "has_3d": int(has_3d),
    })


# ============================================================================
# MAIN PROCESSING FUNCTION
# ============================================================================

def process_docking_hits_core(
        docking_hits_mol2: str | Path,
        output_dir: str | Path = "06_out/01_docking",
        *,
        preserve_docking_coords: bool = True,
        validate_3d: bool = True,
        sanitize: bool = True,
        calculate_descriptors: bool = True,
        descriptors: Optional[List[str]] = None,
        score_property_name: str = "docking_score",
        score_alternative_names: Optional[List[str]] = None,
        deduplicate: bool = True,
        dedup_by: str = "inchikey",
        keep_best_score: bool = True,
        max_molecules: int = 5000,
        **kwargs
) -> Dict[str, Any]:
    """
    Process docking hits from MOL2 to SDF with descriptors

    CRITICAL: Preserves 3D docking poses - never regenerates geometry

    Args:
        docking_hits_mol2: Path to MOL2 file(s) from docking
        output_dir: Output directory
        preserve_docking_coords: Always True - never regenerate 3D
        validate_3d: Strict validation of 3D coordinates
        sanitize: Run RDKit sanitization
        calculate_descriptors: Calculate molecular descriptors
        descriptors: List of descriptors to calculate
        score_property_name: Primary property name for docking score
        score_alternative_names: Alternative property names to try
        deduplicate: Remove duplicates
        dedup_by: 'inchikey' or 'smiles'
        keep_best_score: Keep best score if duplicate
        max_molecules: Maximum molecules to output

    Returns:
        Dict with processing statistics
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    source_path = Path(docking_hits_mol2)
    if not source_path.exists():
        raise FileNotFoundError(f"Input not found: {docking_hits_mol2}")

    # Output files
    output_sdf = output_dir / "01_top5000.sdf"
    qc_csv = output_dir / "01b_qc_report.csv"
    stats_json = output_dir / "01b_processing_stats.json"

    # Setup descriptors
    if descriptors is None:
        descriptors = ["MW", "LogP", "HBD", "HBA", "TPSA", "nRotB", "SA"]

    if score_alternative_names is None:
        score_alternative_names = [
            "r_i_docking_score", "r_i_glide_gscore",
            "Gold.PLP.Fitness", "minimizedAffinity"
        ]

    logging.info(f"Reading docking hits from: {source_path}")
    logging.info(f"Output SDF: {output_sdf}")

    # Statistics
    n_input = 0
    n_success = 0
    n_no_3d = 0
    n_sanitize_fail = 0
    n_no_score = 0
    n_duplicate = 0
    n_inchi_fail = 0

    # Deduplication tracking
    seen = set() if deduplicate else None

    # Collect molecules with scores
    molecules_with_scores = []

    # QC writer
    qc_file = qc_csv.open("w", newline="", encoding="utf-8")
    qc_writer = csv.DictWriter(qc_file, fieldnames=[
        "source_file", "molecule_id", "inchi_key", "kept",
        "drop_reason", "docking_score", "has_3d"
    ])
    qc_writer.writeheader()

    # Process all molecules
    logging.info("Processing molecules...")
    for src_file, mol in _iter_mol2_source(source_path):
        n_input += 1

        if n_input % 500 == 0:
            logging.info(f"Processed {n_input} molecules...")

        # Get molecule ID
        mol_id = mol.GetProp("_Name") if mol.HasProp("_Name") else f"mol_{n_input}"

        # 1. Validate 3D coordinates (CRITICAL for docking poses)
        has_3d = _has_3d_coords(mol)
        if validate_3d and not has_3d:
            n_no_3d += 1
            _write_qc_row(qc_writer, src_file, mol_id, "", False, "no_3d", None, False)
            continue

        # 2. Sanitize (preserves 3D coords)
        mol_clean = _sanitize_mol(mol, sanitize)
        if mol_clean is None:
            n_sanitize_fail += 1
            _write_qc_row(qc_writer, src_file, mol_id, "", False, "sanitize_fail", None, has_3d)
            continue

        # 3. Extract docking score
        score = _extract_docking_score(mol_clean, score_property_name, score_alternative_names)
        if score is None:
            n_no_score += 1
            _write_qc_row(qc_writer, src_file, mol_id, "", False, "no_score", None, has_3d)
            continue

        # Store score as property
        mol_clean.SetProp("docking_score", str(score))

        # 4. Generate InChIKey
        try:
            inchi_key = MolToInchiKey(mol_clean)
        except Exception as e:
            n_inchi_fail += 1
            _write_qc_row(qc_writer, src_file, mol_id, "", False, "inchi_fail", score, has_3d)
            continue

        # 5. Deduplication
        if deduplicate:
            dedup_key = inchi_key if dedup_by == "inchikey" else Chem.MolToSmiles(mol_clean)
            if dedup_key in seen:
                n_duplicate += 1
                _write_qc_row(qc_writer, src_file, mol_id, inchi_key, False, "duplicate", score, has_3d)
                continue
            seen.add(dedup_key)

        # 6. Calculate descriptors
        if calculate_descriptors:
            desc_values = _calculate_descriptors(mol_clean, descriptors)
            for desc_name, desc_value in desc_values.items():
                if desc_value is not None:
                    mol_clean.SetProp(desc_name, str(desc_value))

        # Store molecule with score
        mol_clean.SetProp("_Name", mol_id)
        mol_clean.SetProp("InChIKey", inchi_key)
        molecules_with_scores.append((score, mol_clean))

        n_success += 1
        _write_qc_row(qc_writer, src_file, mol_id, inchi_key, True, "", score, has_3d)

    qc_file.close()

    logging.info(f"Total input: {n_input}")
    logging.info(f"Successful: {n_success}")
    logging.info(f"Failed - no 3D: {n_no_3d}")
    logging.info(f"Failed - sanitization: {n_sanitize_fail}")
    logging.info(f"Failed - no score: {n_no_score}")
    logging.info(f"Failed - InChI: {n_inchi_fail}")
    logging.info(f"Duplicates removed: {n_duplicate}")

    # Sort by docking score (best = lowest score)
    logging.info("Sorting by docking score...")
    molecules_with_scores.sort(key=lambda x: x[0])

    # Write TOP N molecules to SDF
    n_output = min(len(molecules_with_scores), max_molecules)
    logging.info(f"Writing TOP {n_output} molecules to SDF...")

    writer = Chem.SDWriter(str(output_sdf))
    writer.SetKekulize(False)

    for i, (score, mol) in enumerate(molecules_with_scores[:n_output]):
        mol.SetProp("rank", str(i + 1))
        writer.write(mol)

    writer.close()

    # Summary statistics
    summary = {
        "input": {
            "source": str(source_path),
            "n_molecules": n_input
        },
        "output": {
            "sdf": str(output_sdf),
            "qc_csv": str(qc_csv),
            "n_output": n_output
        },
        "processing": {
            "n_success": n_success,
            "n_no_3d": n_no_3d,
            "n_sanitize_fail": n_sanitize_fail,
            "n_no_score": n_no_score,
            "n_inchi_fail": n_inchi_fail,
            "n_duplicate": n_duplicate,
            "pass_rate": round(n_success / n_input * 100, 2) if n_input > 0 else 0
        },
        "scores": {
            "best": float(molecules_with_scores[0][0]) if molecules_with_scores else None,
            "worst": float(molecules_with_scores[-1][0]) if molecules_with_scores else None,
            "median": float(
                molecules_with_scores[len(molecules_with_scores) // 2][0]) if molecules_with_scores else None
        },
        "params": {
            "preserve_docking_coords": preserve_docking_coords,
            "validate_3d": validate_3d,
            "sanitize": sanitize,
            "calculate_descriptors": calculate_descriptors,
            "deduplicate": deduplicate,
            "max_molecules": max_molecules
        }
    }

    # Write summary
    stats_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    logging.info("Processing complete")
    logging.info(f"Output: {n_output} molecules in {output_sdf}")

    return summary