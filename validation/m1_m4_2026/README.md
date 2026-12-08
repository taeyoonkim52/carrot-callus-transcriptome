# Internal response reliability and threshold sensitivity

Status: additive validation with stable v1.3.0 metadata prepared locally; NOT PUBLISHED. This is not a replacement primary analysis or external biological validation. All 24 original libraries, the 24,961-gene primary universe, 15,053 interaction genes, original 968 core IDs and 800 internally stable IDs remain unchanged.

M1 reproduces RMS response magnitudes from log2(CPM+1), within-cell whole-dish uncertainty, disjoint split configurations and training-supported held-out correlations. Ws has modestly lower descriptive repeatability, close to C824; weak/negative Ws correlations persist in held-out checks. This does not establish a genetic mechanism or rule out systematic batch or tissue-composition effects. Split configurations reuse dishes and are not independent experiments or a definitive noise ceiling.

M4 reports every 3 by 3 operational threshold combination, counts/overlap/Jaccard/up-down composition and fresh candidate-specific direction/omission stability. Counts range from 86 to 2,895; the original cell remains 968/800. Five of nine grid settings meet the original >=80% stable-fraction benchmark, including the original setting; there are eight non-original settings, of which four meet it. The exact core count, membership and stability fraction are not invariant. No alternative core replaces the original list. No permutation p value, functional regeneration validation or selection-adjusted significance is claimed.

See METHODS.md, RESULTS.md, NULL_MODEL_ASSESSMENT.md, REPRODUCE.md, results/TABLE_INDEX.tsv and provenance/SOURCE_INPUTS.tsv. The 15 result TSV files are exact source bytes, identified by distinct M1-T/M4-T table labels. Original S1–S21 are not renumbered. New analysis scripts do not call the historical workflow entry points.

All 29 scientific prerequisites are restored from the pinned full-input archive as checksum-addressed input_assets, including full expression/primary checkpoints and all 24 saved omission fits. They are processed scientific data, not raw FASTQ or SRA archives. The manifest restores relative original scientific paths into a fresh reproduction directory. No unpublished manuscript, cover letter, PI correspondence or internal working report is included. Requirements and exact public commands are documented; no private workspace path is needed.

Archive creator: Tae-Yoon Kim. Verified contributor: Seung-Yop Lee (Supervisor). Manuscript authorship is separate: Tae-Yoon Kim, Heesung Woo, Joonsoon Kim, Seung-Yop Lee. Joonsoon Kim and Seung-Yop Lee are joint corresponding authors; Seung-Yop Lee is submitting author. See root LICENSE_SCOPE.md; manuscript authorship does not establish software copyright ownership.

Input asset filenames use the first 16 characters of their SHA256 to avoid Windows path-length limits; these prefixes were checked unique. The complete 64-character digest and exact original relative path are in provenance/SOURCE_INPUTS.tsv, and the complete digest is verified before every reuse.

## Lightweight distribution prerequisite

This Git snapshot deliberately omits 29 input_assets files. Acquire CARROT_V1.3.0_FULL_REPRODUCIBILITY_INPUTS.zip from the verified future Zenodo version (URL/DOI unassigned at local preparation), check the full archive SHA256 in DATA_DISTRIBUTION.json, then run:

    python validation/m1_m4_2026/scripts/restore_external_inputs.py --archive /absolute/path/CARROT_V1.3.0_FULL_REPRODUCIBILITY_INPUTS.zip

After RESTORE PASS, execute the unchanged reproduce.py command above. Optional --url accepts an explicit HTTPS asset URL and enforces the same pinned bytes/hash. Do not guess a DOI. The archive restores exactly the original relative input_assets names; full scientific provenance remains SOURCE_INPUTS.tsv.
