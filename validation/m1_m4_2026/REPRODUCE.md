# Reproduce the complete additive validation

Python 3.12.14 was tested. Create a fresh environment with no system/user site packages. Install requirements.txt, then execute from the repository root, using an output directory that does not exist.

Windows PowerShell:

    python -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r validation/m1_m4_2026/requirements.txt
    .\.venv\Scripts\python.exe -X utf8 validation/m1_m4_2026/scripts/reproduce.py --out ../carrot-m1-m4-reproduction

Linux/macOS:

    python3 -m venv .venv
    .venv/bin/python -m pip install -r validation/m1_m4_2026/requirements.txt
    .venv/bin/python -X utf8 validation/m1_m4_2026/scripts/reproduce.py --out ../carrot-m1-m4-reproduction

No raw-read download, external repository layout, primary fitting package, manuscript or private source path is required. The wrapper verifies 29 SHA256-addressed inputs, restores original relative scientific paths under a new directory, executes the original validation calculation and a separate numerical implementation, and compares all 15 reference tables. All 2,000 bootstrap draws are recalculated. No previously completed output is reused as a calculated result.

Numerical tolerance: absolute and relative 5e-13; output SHA256 values are separately compared where deterministic. REPRODUCTION_RESULT.json records both numerical and byte identity. The exact tested package versions are in requirements.txt and environment.json. Complete output paths/runtime details belong only in the fresh reproduction directory, not the release source.

compute_validation.py and independent_numeric_check.py are original source bytes. They expect the restored scientific source-tree layout and should be launched by reproduce.py, rather than run in place. The latter validates reconstruction of the historical primary fitted coefficients/FDR, disjoint splits, all held-out records, all omission evaluations and candidate-level stability without a new primary fit. Repeated configurations do not become independent biological experiments.

## Lightweight distribution prerequisite

This Git snapshot deliberately omits 29 input_assets files. Acquire CARROT_V1.3.0_FULL_REPRODUCIBILITY_INPUTS.zip from the verified future Zenodo version (URL/DOI unassigned at local preparation), check the full archive SHA256 in DATA_DISTRIBUTION.json, then run:

    python validation/m1_m4_2026/scripts/restore_external_inputs.py --archive /absolute/path/CARROT_V1.3.0_FULL_REPRODUCIBILITY_INPUTS.zip

After RESTORE PASS, execute the unchanged reproduce.py command above. Optional --url accepts an explicit HTTPS asset URL and enforces the same pinned bytes/hash. Do not guess a DOI. The archive restores exactly the original relative input_assets names; full scientific provenance remains SOURCE_INPUTS.tsv.
