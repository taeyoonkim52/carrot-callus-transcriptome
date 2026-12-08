# Carrot transcriptome reproducibility v1.3.0

LIGHTWEIGHT v1.3.0 CANDIDATE PREPARED LOCALLY; NOT PUBLISHED. No v1.3.0 public tag, release or version DOI has been created. This is an additive response-reliability and core-threshold validation release for BMC Plant Biology V2, not a replacement primary analysis.

New material is separated in validation/m1_m4_2026/: executable offline analysis/verification scripts, a pinned external archive of 29 processed scientific prerequisites (not included in this GitHub snapshot), 15 original-byte numerical tables, exact environment/commands, input hashes and null-design limitations. See that directory for reproduction. Counts span 86–2,895; five of nine grid settings, including the original, meet the original >=80% stability benchmark. Shared direction is supported internally; exact core size/membership is not invariant. No invalid permutation p value or external validation is claimed.

The original scientific directories and original 968/800 IDs are preserved byte-for-byte. Current CITATION, .zenodo and VERSION metadata consistently use v1.3.0. A new version DOI is not assigned. Commit, tag, release and Zenodo publication remain subject to explicit PI approval; verify the actual new Zenodo DOI before adding it to citation metadata or the manuscript. Existing concept DOI 10.5281/zenodo.23180747 and historical version DOI 10.5281/zenodo.24293704 remain unchanged. A proposal does not create a record or DOI.

## Preserved historical scope and attribution

### Historical v1.2.0

This release retains the original 24-library Day0/Day20 analysis and adds final augmented homology-supported annotation and fixed-prior PyDESeq2 coefficient sensitivity. No new biological experiment, primary FDR or gene-set reselection occurred.

- v1.0.0: original primary analysis; commit 98cf5a3551a007b82ee1ed42a47c526c5568f70d; DOI https://doi.org/10.5281/zenodo.23180748.
- v1.1.0: earlier sensitivity, annotation and QC additions in secondary_analysis_r1_r2/; commit de216d9ef5b53316b9f2fbfc76037ad823ddea3b; DOI https://doi.org/10.5281/zenodo.24259913.
- v1.2.0: final complementary annotation and standard fixed-prior coefficient sensitivity in secondary_analysis_r4/. See that directory for scope, complete outputs, commands, limitations and copy-only integrity audit.

The final v1.2.0 scientific archive is available at https://doi.org/10.5281/zenodo.24293704. Concept DOI https://doi.org/10.5281/zenodo.23180747 links archive versions. The frozen v1.2.0 tag and archived file snapshot are unchanged by current main-branch metadata corrections.

Primary results/, metadata/, figures/source_data/, original scripts/ and environment/ remain unchanged. The fixed universe is 24,961 genes, with 15,053 interactions and a 968-gene core (800 internally stable). New annotation has usable GO for 9,508 universe genes and 380 core genes. New coefficient sensitivity has 14,986 evaluable interactions, 67 all-zero exclusions and 69.4982% LARGE. A clearly identified reporting-field erratum preserves historic source bytes and does not alter scientific values.

Raw FASTQ/SRA files are not redistributed. Original data: Wang et al., BioProject PRJNA1398431. Read docs/analysis_overview.md for the historical primary workflow; read the two additional-analysis README files for their respective scopes. Historical directory/provenance names remain identifiable and do not imply prior journal review.

## Citation and roles

Manuscript authors, in order: Tae-Yoon Kim, Heesung Woo, Joonsoon Kim and Seung-Yop Lee. Joonsoon Kim (jskim@kangwon.ac.kr) and Seung-Yop Lee (sylee@sogang.ac.kr) are joint corresponding authors. Seung-Yop Lee is the submitting author.

Tae-Yoon Kim is the sole creator of the archived research resource. He performed and managed research data processing, analysis code development, GitHub repository preparation, and Zenodo archive preparation. Seung-Yop Lee retains the existing Supervisor contributor designation. CITATION.cff cites the archived research resource.

Manuscript contributions: T.-Y.K.: Conceptualization, Formal analysis, Validation, Biological interpretation, Writing – review & editing, Supervision. H.W.: Methodology. J.K.: Conceptualization, Writing – review & editing. S.-Y.L.: Conceptualization, Writing – review & editing, Supervision.

Historical citation/provenance files and frozen releases retain the metadata recorded at release time; current metadata does not rewrite those snapshots. Adding .zenodo.json on main does not by itself change an existing Zenodo record. See LICENSE_SCOPE.md for code-only MIT and third-party/data/documentation scope.

## External data component (local validation, not yet published)

Restore the full processed-input archive with validation/m1_m4_2026/scripts/restore_external_inputs.py before running reproduce.py. DATA_DISTRIBUTION.json pins its SHA256/size. See validation/m1_m4_2026/REPRODUCE.md. GitHub automatic source archiving does not include files absent from Git. A single Zenodo version must contain the lightweight code snapshot plus the external data component; no new version DOI is assigned.
