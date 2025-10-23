# -*- coding: utf-8 -*-
"""
01b_process_docking_hits_test.py — Test for M01b (Docking Hits Processing)

USAGE
-----
# Recommended (autodetection):
python 09_tests/01b_process_docking_hits_test.py

# Specifying explicit paths:
python 09_tests/01b_process_docking_hits_test.py \
    --mol2 06_out/01_docking/01_raw_hits.mol2 \
    --qc-csv 06_out/01_docking/01b_qc_report.csv

WHAT IT DOES
------------
- Locates M01b artifacts:
    01_raw_hits.mol2, 01b_qc_report.csv (if available)
- Analyzes MOL2 properties:
    * All properties present in molecules
    * Potential score properties
    * Property frequency
- If QC CSV available, analyzes:
    * Rejection causes breakdown
    * Pass/fail rates
    * Score statistics
- Writes:
    05_work/01b_docking_test/property_analysis.csv
    05_work/01b_docking_test/rejection_summary.csv
    05_work/01b_docking_test/test_report.txt
    05_work/01b_docking_test/plots/*.png

SAME STRUCTURE AS 00_ingestion_test.py
"""

from __future__ import annotations
import argparse
import json
from pathlib import Path
from typing import List, Dict, Any, Optional
import sys
from collections import Counter, defaultdict

import pandas as pd

try:
    from openbabel import pybel

    HAS_OPENBABEL = True
except ImportError:
    HAS_OPENBABEL = False
    print("WARNING: OpenBabel not available - limited MOL2 analysis")

# Optional matplotlib for plots
try:
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
except ImportError:
    HAS_PLOTTING = False
    print("WARNING: matplotlib/seaborn not available - skipping plots")


# ----------------------------- Utils I/O -----------------------------

def _ensure_dir(p: str | Path) -> Path:
    p = Path(p)
    p.mkdir(parents=True, exist_ok=True)
    return p


def _save_text(text: str, path: str | Path) -> None:
    Path(path).write_text(text, encoding="utf-8")


def _save_csv(df: pd.DataFrame, path: str | Path) -> None:
    _ensure_dir(Path(path).parent)
    df.to_csv(path, index=False)


# --------------------- Autodetection of mol2 ----------------------

def _autodetect_mol2(preferred: Path | None = None) -> Path:
    """
    Autodetection logic:
    1) If 'preferred' is defined and exists -> use it.
    2) Look for 06_out/01_docking/01_raw_hits.mol2 (standard)
    3) Look for most recent .mol2 in 06_out/01_docking/
    4) Error if not found.
    """
    if preferred and preferred.exists():
        return preferred

    # Standard location
    standard = Path("06_out/01_docking/01_raw_hits.mol2")
    if standard.exists():
        return standard

    # Search in 06_out/01_docking/
    docking_dir = Path("06_out/01_docking")
    if docking_dir.exists():
        candidates = list(docking_dir.glob("*.mol2"))
        if candidates:
            # Sort by modification time (most recent first)
            candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
            return candidates[0]

    raise FileNotFoundError(
        "Could not autodetect MOL2 file. "
        "Run M01b first or pass --mol2 explicitly."
    )


def _autodetect_qc_csv(mol2_dir: Path) -> Optional[Path]:
    """Try to find QC CSV in same directory as MOL2"""
    candidates = [
        mol2_dir / "01b_qc_report.csv",
        mol2_dir / "qc_report.csv",
    ]
    for c in candidates:
        if c.exists():
            return c
    return None


# ------------------------- MOL2 Property Analysis ------------------------

def analyze_mol2_properties(mol2_file: Path, max_inspect: int = 100) -> Dict[str, Any]:
    """
    Analyze properties present in MOL2 file
    """
    if not HAS_OPENBABEL:
        return {
            "error": "OpenBabel not available",
            "n_molecules_analyzed": 0,
            "n_unique_properties": 0,
            "all_properties": {},
            "potential_score_properties": [],
            "property_examples": {}
        }

    all_properties = Counter()
    property_values = defaultdict(list)
    molecules_analyzed = 0

    try:
        reader = pybel.readfile("mol2", str(mol2_file))

        for i, obmol in enumerate(reader):
            if i >= max_inspect:
                break

            molecules_analyzed += 1

            # Count properties
            if hasattr(obmol, 'data'):
                for prop_name in obmol.data.keys():
                    all_properties[prop_name] += 1
                    try:
                        prop_value = str(obmol.data[prop_name])
                        if len(property_values[prop_name]) < 10:  # Keep first 10 examples
                            property_values[prop_name].append(prop_value)
                    except:
                        pass
    except Exception as e:
        return {
            "error": str(e),
            "n_molecules_analyzed": molecules_analyzed,
            "n_unique_properties": 0,
            "all_properties": {},
            "potential_score_properties": [],
            "property_examples": {}
        }

    # Identify potential score properties
    potential_score_props = []
    search_terms = ["score", "energy", "affinity", "fitness", "glide", "gold", "vina"]
    for prop_name in all_properties.keys():
        prop_lower = prop_name.lower()
        if any(term in prop_lower for term in search_terms):
            potential_score_props.append(prop_name)

    return {
        "n_molecules_analyzed": molecules_analyzed,
        "n_unique_properties": len(all_properties),
        "all_properties": dict(all_properties),
        "potential_score_properties": potential_score_props,
        "property_examples": {
            prop: values[:5] for prop, values in property_values.items()
        }
    }


# ------------------------- QC Analysis ------------------------

def analyze_qc_csv(qc_csv: Path) -> Dict[str, Any]:
    """
    Analyze rejection causes from QC CSV
    """
    try:
        df = pd.read_csv(qc_csv)
    except Exception as e:
        return {"error": str(e)}

    # Overall stats
    n_total = len(df)
    n_kept = int(df["kept"].sum()) if "kept" in df.columns else 0
    n_rejected = n_total - n_kept

    # Rejection reasons
    rejection_counts = {}
    if "drop_reason" in df.columns:
        rejected_df = df[df["kept"] == 0]
        rejection_counts = rejected_df["drop_reason"].value_counts().to_dict()

    # 3D distribution
    has_3d_dist = {}
    if "has_3d" in df.columns:
        has_3d_dist = df["has_3d"].value_counts().to_dict()

    # Properties count distribution
    props_stats = {}
    if "n_properties" in df.columns:
        props_series = df["n_properties"]
        props_stats = {
            "mean": float(props_series.mean()),
            "min": int(props_series.min()),
            "max": int(props_series.max()),
        }

    # Score statistics (for kept molecules)
    score_stats = {}
    if "docking_score" in df.columns:
        kept_df = df[df["kept"] == 1]
        scores = pd.to_numeric(kept_df["docking_score"], errors='coerce').dropna()
        if len(scores) > 0:
            score_stats = {
                "n_with_scores": len(scores),
                "mean": float(scores.mean()),
                "median": float(scores.median()),
                "min": float(scores.min()),
                "max": float(scores.max()),
            }

    return {
        "counts": {
            "total": n_total,
            "kept": n_kept,
            "rejected": n_rejected,
            "pass_rate": round(n_kept / n_total * 100, 2) if n_total > 0 else 0
        },
        "rejection_causes": rejection_counts,
        "has_3d_distribution": has_3d_dist,
        "properties_stats": props_stats,
        "score_stats": score_stats
    }


# ------------------------- Plotting ------------------------

def generate_plots(
        prop_analysis: Dict[str, Any],
        qc_analysis: Dict[str, Any],
        plots_dir: Path
):
    """
    Generate diagnostic plots
    """
    if not HAS_PLOTTING:
        print("Skipping plots (matplotlib not available)")
        return

    _ensure_dir(plots_dir)
    sns.set_style("whitegrid")

    # 1. Properties frequency bar chart
    if prop_analysis.get("all_properties"):
        props = prop_analysis["all_properties"]
        # Top 15 properties
        top_props = dict(sorted(props.items(), key=lambda x: x[1], reverse=True)[:15])

        fig, ax = plt.subplots(figsize=(10, 6))
        ax.barh(list(top_props.keys()), list(top_props.values()), color="#3498db")
        ax.set_xlabel("Frequency")
        ax.set_title("Top 15 Properties in MOL2", fontsize=14, fontweight="bold")
        ax.invert_yaxis()
        plt.tight_layout()
        plt.savefig(plots_dir / "property_frequency.png", dpi=300)
        plt.close()

    # Only if QC analysis available
    if "counts" not in qc_analysis:
        return

    # 2. Pass/Fail bar chart
    counts = qc_analysis["counts"]
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.bar(["Rejected", "Kept"],
           [counts["rejected"], counts["kept"]],
           color=["#e74c3c", "#2ecc71"])
    ax.set_ylabel("Number of Molecules")
    ax.set_title("Processing Results", fontsize=14, fontweight="bold")
    for i, v in enumerate([counts["rejected"], counts["kept"]]):
        ax.text(i, v + max(counts["rejected"], counts["kept"]) * 0.02,
                str(v), ha='center', fontweight='bold')
    plt.tight_layout()
    plt.savefig(plots_dir / "pass_fail.png", dpi=300)
    plt.close()

    # 3. Rejection causes pie chart
    if qc_analysis.get("rejection_causes"):
        rejection_counts = qc_analysis["rejection_causes"]
        if rejection_counts:
            fig, ax = plt.subplots(figsize=(10, 8))
            ax.pie(rejection_counts.values(),
                   labels=rejection_counts.keys(),
                   autopct='%1.1f%%',
                   startangle=90)
            ax.set_title("Rejection Causes", fontsize=14, fontweight="bold")
            plt.tight_layout()
            plt.savefig(plots_dir / "rejection_causes.png", dpi=300)
            plt.close()

    # 4. Score distribution
    if qc_analysis.get("score_stats", {}).get("n_with_scores", 0) > 0:
        # Need to read CSV again to get score values
        # This is a simplified version - could be improved
        print("  (score distribution plot skipped - would need raw data)")


# ------------------------- Report Generation ------------------------

def make_report(
        prop_analysis: Dict[str, Any],
        qc_analysis: Optional[Dict[str, Any]],
        mol2_file: Path
) -> str:
    """
    Generate comprehensive text report
    """
    lines = []
    lines.append("=" * 80)
    lines.append("M01b Process Docking Hits - Test Report")
    lines.append("=" * 80)
    lines.append(f"MOL2 file: {mol2_file}")
    lines.append(f"Analysis date: {pd.Timestamp.now().strftime('%Y-%m-%d %H:%M:%S')}")
    lines.append("")

    # ============ Property Analysis ============
    lines.append("=" * 80)
    lines.append("1. MOL2 PROPERTY ANALYSIS")
    lines.append("=" * 80)

    if "error" in prop_analysis:
        lines.append(f"ERROR: {prop_analysis['error']}")
    else:
        lines.append(f"Molecules analyzed: {prop_analysis['n_molecules_analyzed']}")
        lines.append(f"Unique properties found: {prop_analysis['n_unique_properties']}")

        lines.append("\nAll properties (sorted by frequency):")
        props = prop_analysis.get("all_properties", {})
        for prop, count in sorted(props.items(), key=lambda x: x[1], reverse=True):
            lines.append(f"  {prop:40s} : {count:5d} molecules")

        lines.append("\nPotential score properties:")
        potential = prop_analysis.get("potential_score_properties", [])
        if potential:
            for prop in potential:
                examples = prop_analysis["property_examples"].get(prop, [])
                lines.append(f"  ✓ {prop}")
                if examples:
                    lines.append(f"    Examples: {', '.join(str(e) for e in examples[:3])}")
        else:
            lines.append("  ⚠ WARNING: No obvious score properties found!")
            lines.append("    Searched for: 'score', 'energy', 'affinity', 'fitness'")

    lines.append("")

    # ============ QC Analysis (if available) ============
    if qc_analysis and "counts" in qc_analysis:
        lines.append("=" * 80)
        lines.append("2. PROCESSING RESULTS")
        lines.append("=" * 80)

        counts = qc_analysis["counts"]
        lines.append(f"Total molecules:  {counts['total']:5d}")
        lines.append(f"Kept:             {counts['kept']:5d}  ({counts['pass_rate']:.1f}%)")
        lines.append(f"Rejected:         {counts['rejected']:5d}  ({100 - counts['pass_rate']:.1f}%)")

        lines.append("\nRejection causes:")
        rejection_counts = qc_analysis.get("rejection_causes", {})
        for cause, count in sorted(rejection_counts.items(), key=lambda x: x[1], reverse=True):
            pct = count / counts['rejected'] * 100 if counts['rejected'] > 0 else 0
            lines.append(f"  {cause:30s} : {count:5d}  ({pct:.1f}%)")

        # Score stats
        if qc_analysis.get("score_stats"):
            ss = qc_analysis["score_stats"]
            lines.append("\nDocking score statistics (kept molecules):")
            lines.append(f"  Molecules with scores: {ss.get('n_with_scores', 0)}")
            if ss.get("n_with_scores", 0) > 0:
                lines.append(f"  Mean:   {ss['mean']:.3f}")
                lines.append(f"  Median: {ss['median']:.3f}")
                lines.append(f"  Range:  [{ss['min']:.3f}, {ss['max']:.3f}]")

        # Properties stats
        if qc_analysis.get("properties_stats"):
            ps = qc_analysis["properties_stats"]
            lines.append("\nProperty count statistics:")
            lines.append(f"  Mean properties/molecule: {ps.get('mean', 0):.1f}")
            lines.append(f"  Range: [{ps.get('min', 0)}, {ps.get('max', 0)}]")
    else:
        lines.append("=" * 80)
        lines.append("2. PROCESSING RESULTS")
        lines.append("=" * 80)
        lines.append("QC CSV not available - run M01b processing first")

    lines.append("")

    # ============ Recommendations ============
    lines.append("=" * 80)
    lines.append("3. RECOMMENDATIONS")
    lines.append("=" * 80)

    # Check for issues
    issues = []

    # Issue 1: No score properties
    if not prop_analysis.get("potential_score_properties"):
        issues.append({
            "issue": "NO SCORE PROPERTIES DETECTED",
            "severity": "HIGH",
            "recommendations": [
                "Set in 03_configs/01b_process_docking_hits.yaml:",
                "  require_docking_score: false",
                "  default_score_if_missing: 0.0",
                "",
                "Or manually specify score property name if you know it."
            ]
        })

    # Issue 2: Low pass rate
    if qc_analysis and qc_analysis.get("counts", {}).get("pass_rate", 100) < 50:
        rejection_counts = qc_analysis.get("rejection_causes", {})

        if rejection_counts.get("no_score", 0) > 100:
            issues.append({
                "issue": "HIGH NO_SCORE REJECTIONS",
                "severity": "HIGH",
                "recommendations": [
                                       "Many molecules rejected due to missing scores.",
                                       "",
                                       "Solutions:",
                                       "1. Set require_docking_score: false",
                                       "2. Or specify correct score_property_name",
                                       "",
                                       f"Potential properties to try:",
                                   ] + [f"   - {p}" for p in prop_analysis.get("potential_score_properties", [])[:5]]
            })

        if any("sanitize" in cause.lower() for cause in rejection_counts.keys()):
            issues.append({
                "issue": "SANITIZATION FAILURES",
                "severity": "MEDIUM",
                "recommendations": [
                    "Chemistry validation issues detected.",
                    "",
                    "Solutions:",
                    "1. Set sanitize_strict: false  (use lenient mode)",
                    "2. Or set sanitize: false  (skip validation entirely)",
                ]
            })

    if issues:
        for i, issue in enumerate(issues, 1):
            lines.append(f"\nISSUE {i}: {issue['issue']} (Severity: {issue['severity']})")
            lines.append("-" * 80)
            for rec in issue["recommendations"]:
                lines.append(f"  {rec}")
    else:
        if qc_analysis and qc_analysis.get("counts", {}).get("pass_rate", 0) > 80:
            lines.append("\n✓ Processing looks good!")
            lines.append(f"  {qc_analysis['counts']['kept']} molecules successfully processed")
        else:
            lines.append("\nNo QC analysis available - run M01b processing first to see results.")

    lines.append("")
    lines.append("=" * 80)
    lines.append("END OF REPORT")
    lines.append("=" * 80)

    return "\n".join(lines)


# ------------------------------- MAIN ---------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Test for M01b (Docking Hits Processing) — autodetection and metrics.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "--mol2",
        type=str,
        default=None,
        help="MOL2 file to analyze (autodetects if not specified).",
    )
    p.add_argument(
        "--qc-csv",
        type=str,
        default=None,
        help="QC CSV from M01b processing (autodetects if not specified).",
    )
    p.add_argument(
        "--output-dir",
        type=str,
        default="05_work/01b_docking_test",
        help="Directory to save test outputs.",
    )
    p.add_argument(
        "--max-inspect",
        type=int,
        default=100,
        help="Number of molecules to inspect in detail.",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    # Autodetect MOL2
    mol2_path = Path(args.mol2) if args.mol2 else None
    mol2_file = _autodetect_mol2(mol2_path)

    print(f"Analyzing MOL2: {mol2_file}")

    # Autodetect QC CSV
    qc_csv = None
    if args.qc_csv:
        qc_csv = Path(args.qc_csv)
    else:
        qc_csv = _autodetect_qc_csv(mol2_file.parent)

    if qc_csv:
        print(f"Found QC CSV: {qc_csv}")
    else:
        print("QC CSV not found - analysis will be limited")

    # Analysis
    print("\n1. Analyzing MOL2 properties...")
    prop_analysis = analyze_mol2_properties(mol2_file, args.max_inspect)

    qc_analysis = None
    if qc_csv and qc_csv.exists():
        print("2. Analyzing QC results...")
        qc_analysis = analyze_qc_csv(qc_csv)

    # Outputs
    output_dir = _ensure_dir(args.output_dir)
    plots_dir = _ensure_dir(output_dir / "plots")

    # Save property analysis
    if prop_analysis.get("all_properties"):
        prop_df = pd.DataFrame([
            {"property": k, "frequency": v}
            for k, v in prop_analysis["all_properties"].items()
        ]).sort_values("frequency", ascending=False)
        _save_csv(prop_df, output_dir / "property_analysis.csv")
        print(f"[OK] CSV  -> {output_dir / 'property_analysis.csv'}")

    # Save rejection analysis
    if qc_analysis and "rejection_causes" in qc_analysis:
        rej_df = pd.DataFrame([
            {"cause": k, "count": v}
            for k, v in qc_analysis["rejection_causes"].items()
        ]).sort_values("count", ascending=False)
        _save_csv(rej_df, output_dir / "rejection_summary.csv")
        print(f"[OK] CSV  -> {output_dir / 'rejection_summary.csv'}")

    # Generate plots
    print("3. Generating plots...")
    generate_plots(prop_analysis, qc_analysis or {}, plots_dir)
    if HAS_PLOTTING:
        print(f"[OK] Plots -> {plots_dir}")

    # Generate report
    report = make_report(prop_analysis, qc_analysis, mol2_file)
    report_path = output_dir / "test_report.txt"
    _save_text(report, report_path)
    print(f"[OK] TXT  -> {report_path}")

    # Print report to console
    print("\n" + report)


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print(f"[ERROR] {e}", file=sys.stderr)
        import traceback

        traceback.print_exc()
        sys.exit(1)