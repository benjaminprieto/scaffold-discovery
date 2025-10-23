from setuptools import setup, find_packages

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
