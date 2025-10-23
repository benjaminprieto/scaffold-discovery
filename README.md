# Scaffold Discovery Pipeline

Pipeline for discovering diverse molecular scaffolds for patent applications in kinase inhibitor development.

## Project Structure
```
scaffold-discovery/
├── 01_src/           # Core implementation
├── 02_scripts/       # Executable scripts (8 modules)
├── 03_configs/       # YAML configurations
├── 04_data/          # Input data (Namiki library)
├── 06_out/           # Module outputs
├── 07_logs/          # Execution logs
├── 08_notebooks/     # Analysis notebooks
└── 10_readme/        # Documentation
```

## Installation
```bash
# Create and activate conda environment
conda env create -f environment.yaml
conda activate scaffold_discovery_env

# Install package in editable mode
pip install -e .
```

## Pipeline Modules

1. **M01: Docking** (external) → 5,000 hits
2. **M02: Scaffold Clustering** → 50 scaffolds identified
3. **M03: Diversity Sampling** → 250 molecules (50 × 5)
4. **M04: Amplification** → 1,200 molecules (scaffold-aware)
5. **M05: Re-docking + Smart Ranking** → TOP 100
6. **M06: Scaffold Extraction** → 20-50 unique cores
7. **M07: R-Group Analysis** → Diversity analysis
8. **M08: Patent Report** → Patent claims

## Quick Start
```bash
# Run complete pipeline
python 02_scripts/run_pipeline.py --config 03_configs/master_config.yaml

# Or run individual modules
python 02_scripts/02_scaffold_clustering.py --config 03_configs/02_scaffold_clustering.yaml
```

## Input Data

Place input files in:
- `04_data/raw/namiki/` - 5M library or docking hits
- `04_data/raw/protein/` - Target protein structure
- `06_out/01_docking/01_top5000.sdf` - Pre-computed docking results

## Output

Final outputs in:
- `06_out/08_patent/08_patent_report.pdf` - Patent document
- `06_out/07_rgroups/07_rgroup_database.json` - R-group analysis

## Documentation

See `10_readme/` for detailed documentation:
- `00_OVERVIEW.md` - Pipeline overview
- `01_INSTALLATION.md` - Setup instructions
- `02_USAGE.md` - Usage examples
- `03_MODULES.md` - Module details

## License

Proprietary - Internal Use Only
