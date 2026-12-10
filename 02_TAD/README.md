# TAD identification and analysis

Scripts adapted from the original analysis record for Arabidopsis TAIR10. C1/C2 are WT; Q1/Q2 are quadruple mutant (honQ). Use consistent chromosome naming across matrices, BED and bigWig files.

Requirements: HiCExplorer, BEDTools, UCSC bigWigToBedGraph, deepTools, Python 3, Bash. Exact software versions should be confirmed before release.

1. `01_call_TADs.sh MATRIX_DIR OUTPUT_DIR`: 1-kb KR-corrected matrices, one per replicate.
2. `02_consensus_histone_TADs.sh TAD_DIR CHIP_DIR`: published WT histone bigWigs (GSE226469); uses original signal thresholds and reciprocal overlap. Default BEDTools intersection output is retained, not replaced with `-wa` or `-u` for consensus.
3. `03_HON5_profiles.sh TAD_DIR HON5_BIGWIG`: GH1-HMGA2 ChIP-seq profiles (GSE163850); scaled TAD body 20 kb, flanks 10 kb, bin 1 kb. Histone-class profiles use consensus BEDs; final panel-specific plotting inputs should be checked.
4. `04_boundary_distances.sh TAD_DIR PERICENTROMERE_BED`: nearest distances between 1-kb boundary intervals of the same histone class, including pericentromeric and nonpericentromeric subsets. BEDTools interval distances are not center-to-center distances. Original boundary multiplicity and default closest ties are retained. Supply the original Pericentromere_region2.bed.
5. `python3 05_histone_overlap.py TAD_DIR > TAD_histone_overlap_summary.tsv`: revision analysis using exact three-column coordinate membership.

Expected consensus line counts (WT/honQ): all 5192/5695; H3K27me3 3149/3446; H3K4me3 4021/4424; H3K9me2 2272/2439.

Draft for review: scripts have not been rerun on the original datasets. Final common/shifted boundary selection, boundary-strength and intra-TAD contact quantification scripts remain to be verified against original final analysis files; they are not supplied here. This folder is not yet a complete reproduction of Fig. 3.

## Additional source-audited material
Figure 3: separation profiles use the recorded ±10 kb, 250 bp settings. Supply final common/shifted BEDs explicitly: logs include 10 kb shifted sets while manuscript specifies >5 kb. Final set selection and intra-TAD interaction code remain unverified.
