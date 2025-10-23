scaffold-discovery/
├── 01_src/scaffold_pipeline/core/
│   ├── stage_mol2.py                    ✅
│   ├── process_docking_hits.py          ✅ (M01b)
│   ├── scaffold_clustering.py           ← NEXT
│   ├── diversity_sampling.py
│   ├── amplification.py
│   ├── redocking_smart.py
│   ├── scaffold_extraction.py
│   ├── rgroup_analysis.py
│   └── patent_report.py
│
├── 02_scripts/
│   ├── 01b_process_docking_hits.py      ✅
│   ├── 02_scaffold_clustering.py        ← NEXT
│   └── ... (8 scripts total)
│
├── 03_configs/
│   ├── 01b_process_docking_hits.yaml    ✅
│   ├── 02_scaffold_clustering.yaml      
│   └── ... (9 YAMLs total)
│
├── 06_out/
│   ├── 01_docking/
│   │   ├── 01_raw_hits.mol2             ✅ (from external docking)
│   │   ├── 01_top5000.sdf               ✅ (M01b output)
│   │   ├── 01b_qc_report.csv            ✅
│   │   └── 01b_processing_stats.json    ✅
│   ├── 02_clustering/                   ← NEXT
│   └── ...
│
├── 09_tests/
│   ├── 01b_process_docking_hits_test.py ✅
│   └── ...
│
└── 05_work/
    ├── 01b_docking_test/                ✅ (test outputs)
    │   ├── test_report.txt
    │   ├── property_analysis.csv
    │   ├── rejection_summary.csv
    │   └── plots/*.png
    └── ...