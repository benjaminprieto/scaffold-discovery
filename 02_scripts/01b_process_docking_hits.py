#!/usr/bin/env python
"""
M01b - Process Docking Hits
Convert MOL2 docking output to standardized SDF with descriptors
"""
from __future__ import annotations
import argparse, json, logging, sys
from pathlib import Path
import yaml

# Ensure we can import from 01_src/
REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "01_src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))


def _load_core() -> callable:
    """Import the core implementation"""
    mod = __import__("scaffold_pipeline.core.process_docking_hits", fromlist=["*"])
    for name in ("process_docking_hits_core", "run", "main"):
        fn = getattr(mod, name, None)
        if callable(fn):
            return fn
    raise ImportError(
        "Could not find callable in scaffold_pipeline.core.process_docking_hits "
        "(tried: process_docking_hits_core, run, main)"
    )


def main():
    ap = argparse.ArgumentParser(
        description="M01b - Process docking hits (MOL2 → SDF with descriptors)"
    )
    ap.add_argument("--config", required=True, help="Path to YAML config")

    # Optional CLI overrides
    ap.add_argument("--docking-hits-mol2", help="Override inputs.docking_hits_mol2")
    ap.add_argument("--output-dir", help="Override outputs.output_dir")
    ap.add_argument("--max-molecules", type=int, help="Override params.max_molecules")
    ap.add_argument("--log-level", help="DEBUG / INFO / WARN / ERROR")

    args = ap.parse_args()
    cfg = yaml.safe_load(Path(args.config).read_text(encoding="utf-8"))

    inputs = cfg.get("inputs", {}) or {}
    outputs = cfg.get("outputs", {}) or {}
    params = cfg.get("params", {}) or {}
    logging_cfg = cfg.get("logging", {}) or {}

    log_level = (args.log_level or logging_cfg.get("level", "INFO")).upper()
    logging.basicConfig(
        level=getattr(logging, log_level, logging.INFO),
        format="%(asctime)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )

    # Inputs
    docking_hits = args.docking_hits_mol2 or inputs.get("docking_hits_mol2")
    output_dir = Path(args.output_dir or outputs.get("output_dir", "06_out/01_docking"))

    # Params
    max_mols = args.max_molecules if args.max_molecules else params.get("max_molecules", 5000)

    logging.info("=" * 70)
    logging.info("M01b: PROCESS DOCKING HITS - START")
    logging.info("=" * 70)
    logging.info(f"Input:  {docking_hits}")
    logging.info(f"Output: {output_dir}")
    logging.info(f"Max molecules: {max_mols}")

    core = _load_core()
    result = core(
        docking_hits_mol2=docking_hits,
        output_dir=output_dir,
        preserve_docking_coords=params.get("preserve_docking_coords", True),
        validate_3d=params.get("validate_3d", True),
        sanitize=params.get("sanitize", True),
        calculate_descriptors=params.get("calculate_descriptors", True),
        descriptors=params.get("descriptors", []),
        score_property_name=params.get("score_property_name", "docking_score"),
        score_alternative_names=params.get("score_alternative_names", []),
        deduplicate=params.get("deduplicate", True),
        dedup_by=params.get("dedup_by", "inchikey"),
        keep_best_score=params.get("keep_best_score", True),
        max_molecules=max_mols,
    )

    print("\n" + json.dumps(result, indent=2))
    logging.info("=" * 70)
    logging.info("M01b: PROCESS DOCKING HITS - COMPLETE")
    logging.info("=" * 70)


if __name__ == "__main__":
    main()

"""
USAGE:
python 02_scripts/01b_process_docking_hits.py --config 03_configs/01b_process_docking_hits.yaml

EXAMPLE WITH OVERRIDES:
python 02_scripts/01b_process_docking_hits.py \
    --config 03_configs/01b_process_docking_hits.yaml \
    --docking-hits-mol2 06_out/01_docking/custom_hits.mol2 \
    --max-molecules 1000
"""