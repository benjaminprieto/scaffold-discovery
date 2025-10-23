# setup_project.py
"""
Script para crear la estructura completa del proyecto Scaffold Discovery Pipeline
Ejecutar desde la raíz: python setup_project.py
"""

from pathlib import Path
import sys


def create_project_structure():
    """Crea toda la estructura de directorios del proyecto"""

    # Definir estructura
    structure = {
        "01_src/scaffold_pipeline/core": [
            "__init__.py",
            "io_utils.py",
            "scaffold_utils.py",
            "scoring_utils.py",
            "scaffold_clustering.py",
            "diversity_sampling.py",
            "amplification.py",
            "redocking_smart.py",
            "scaffold_extraction.py",
            "rgroup_analysis.py",
            "patent_report.py",
        ],
        "02_scripts": [
            "__init__.py",
            "01_docking.py",
            "02_scaffold_clustering.py",
            "03_diversity_sampling.py",
            "04_amplification.py",
            "05_redocking_smart.py",
            "06_scaffold_extraction.py",
            "07_rgroup_analysis.py",
            "08_patent_report.py",
            "run_pipeline.py",
        ],
        "02_scripts/optional": [
            "02b_brics.py",
            "02c_mmpa.py",
        ],
        "03_configs": [
            "01_docking.yaml",
            "02_scaffold_clustering.yaml",
            "03_diversity_sampling.yaml",
            "04_amplification.yaml",
            "05_redocking_smart.yaml",
            "06_scaffold_extraction.yaml",
            "07_rgroup_analysis.yaml",
            "08_patent_report.yaml",
            "master_config.yaml",
        ],
        "04_data/raw": [
            "README.md",
        ],
        "04_data/raw/namiki": [],
        "04_data/raw/protein": [],
        "04_data/processed": [
            "README.md",
        ],
        "05_work": [
            ".gitkeep",
        ],
        "06_out/01_docking": [],
        "06_out/02_clustering": [],
        "06_out/03_sampling": [],
        "06_out/04_amplification": [],
        "06_out/05_redocking": [],
        "06_out/06_scaffolds": [],
        "06_out/07_rgroups": [],
        "06_out/08_patent": [],
        "07_logs": [
            ".gitkeep",
        ],
        "08_notebooks": [
            "00_template.ipynb",
        ],
        "09_tests": [
            "__init__.py",
            "test_scaffold_clustering.py",
            "test_diversity_sampling.py",
        ],
        "10_readme": [
            "00_OVERVIEW.md",
            "01_INSTALLATION.md",
            "02_USAGE.md",
            "03_MODULES.md",
        ],
    }

    # Crear directorios y archivos
    base = Path.cwd()
    print(f"📁 Creando estructura en: {base}\n")

    for dir_path, files in structure.items():
        # Crear directorio
        full_dir = base / dir_path
        full_dir.mkdir(parents=True, exist_ok=True)
        print(f"✅ {dir_path}/")

        # Crear archivos
        for file_name in files:
            file_path = full_dir / file_name
            if not file_path.exists():
                # Crear archivo con contenido básico
                if file_name.endswith(".py"):
                    content = get_python_template(file_name)
                elif file_name.endswith(".yaml"):
                    content = get_yaml_template(file_name)
                elif file_name.endswith(".md"):
                    content = get_markdown_template(file_name)
                elif file_name == ".gitkeep":
                    content = ""
                else:
                    content = ""

                file_path.write_text(content, encoding="utf-8")
                print(f"   📄 {file_name}")

    # Crear archivos raíz
    root_files = {
        "README.md": get_root_readme(),
        ".gitignore": get_gitignore(),
        "setup.py": get_setup_py(),
        "environment.yaml": get_environment_yaml(),
        "requirements.txt": get_requirements_txt(),
    }

    print(f"\n📄 Archivos raíz:")
    for filename, content in root_files.items():
        filepath = base / filename
        if not filepath.exists():
            filepath.write_text(content, encoding="utf-8")
            print(f"✅ {filename}")

    print("\n" + "=" * 60)
    print("✅ ESTRUCTURA CREADA EXITOSAMENTE")
    print("=" * 60)
    print("\nPróximos pasos:")
    print("1. Revisar estructura: tree -L 3")
    print("2. Instalar environment: conda env create -f environment.yaml")
    print("3. Activar: conda activate scaffold_discovery_env")
    print("4. Instalar package: pip install -e .")
    print("5. Comenzar con M02 scaffold_clustering.py")


def get_python_template(filename: str) -> str:
    """Template básico para archivos Python"""
    if filename == "__init__.py":
        return '"""Scaffold Discovery Pipeline"""\n__version__ = "0.1.0"\n'

    return f'''#!/usr/bin/env python
"""
{filename}
Scaffold Discovery Pipeline - Module Implementation
"""
from __future__ import annotations

def main():
    """Main entry point"""
    pass

if __name__ == "__main__":
    main()
'''


def get_yaml_template(filename: str) -> str:
    """Template básico para archivos YAML"""
    return f'''# {filename}
# Configuration file for Scaffold Discovery Pipeline

inputs:
  # Define input paths here

outputs:
  # Define output paths here

params:
  # Define parameters here

logging:
  level: "INFO"
'''


def get_markdown_template(filename: str) -> str:
    """Template básico para archivos Markdown"""
    title = filename.replace(".md", "").replace("_", " ").title()
    return f'''# {title}

TODO: Add documentation

'''


def get_root_readme() -> str:
    return '''# Scaffold Discovery Pipeline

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
'''


def get_gitignore() -> str:
    return '''# Python
__pycache__/
*.py[cod]
*$py.class
*.so
.Python
env/
venv/
*.egg-info/
dist/
build/

# IDEs
.idea/
.vscode/
*.swp
*.swo
*.code-workspace

# Data (large files)
04_data/raw/namiki/*.sdf
04_data/raw/namiki/*.mol2
04_data/processed/*.sdf
05_work/*
!05_work/.gitkeep

# Outputs (generated files)
06_out/*/
!06_out/*/.gitkeep
07_logs/*.log
07_logs/*.txt

# OS
.DS_Store
Thumbs.db
*.tmp

# Jupyter
.ipynb_checkpoints/
*.ipynb_checkpoints

# Conda
.conda/
'''


def get_setup_py() -> str:
    return '''from setuptools import setup, find_packages

setup(
    name="scaffold_pipeline",
    version="0.1.0",
    description="Scaffold Discovery Pipeline for Patent Applications",
    author="Your Team",
    packages=find_packages("01_src"),
    package_dir={"": "01_src"},
    python_requires=">=3.10",
    install_requires=[
        "rdkit>=2024.03",
        "pandas>=1.3",
        "numpy>=1.21",
        "scipy>=1.7",
        "pyyaml>=5.4",
        "matplotlib>=3.4",
        "seaborn>=0.11",
        "networkx>=2.6",
        "scikit-learn>=1.0",
        "openbabel",
        "pillow",
        "tqdm",
        "jinja2",
    ],
    extras_require={
        "dev": [
            "pytest>=6.2",
            "ipykernel",
            "notebook",
        ],
    },
)
'''


def get_environment_yaml() -> str:
    return '''name: scaffold_discovery_env
channels:
- conda-forge
- defaults
dependencies:
- python=3.10
- rdkit=2024.03.5
- openbabel
- networkx>=2.6
- scikit-learn>=1.0
- numpy>=1.21
- scipy>=1.7
- pandas>=1.3
- matplotlib>=3.4
- seaborn>=0.11
- pyyaml>=5.4
- pytest>=6.2
- pillow
- tqdm
- jinja2
- ipykernel
- notebook
- pip
- pip:
  - typer>=0.12.3
  - rich>=13.7.1
  - loguru>=0.7.2
  - mols2grid>=0.2.5
  - tabulate>=0.9.0
'''


def get_requirements_txt() -> str:
    return '''# Core dependencies (install via conda first)
rdkit>=2024.03.5
pandas>=1.3.0
numpy>=1.21.0
scipy>=1.7.0
pyyaml>=5.4.0
matplotlib>=3.4.0
seaborn>=0.11.0
networkx>=2.6.0
scikit-learn>=1.0.0
openbabel

# Pip-only dependencies
typer>=0.12.3
rich>=13.7.1
loguru>=0.7.2
mols2grid>=0.2.5
tabulate>=0.9.0
'''


if __name__ == "__main__":
    try:
        create_project_structure()
    except Exception as e:
        print(f"\n❌ Error: {e}", file=sys.stderr)
        sys.exit(1)