# A/B compartment analysis

Reconstructed from the recorded Hi-C analysis commands. Requires HiCExplorer, deepTools, UCSC bigWigToBedGraph, Bash and awk. Exact software versions remain to be verified.

Run in a writable output directory, in order:

1. `bash /path/to/01_pca.sh /path/to/KR_matrices`
2. `bash /path/to/02_orientation.sh /path/to/GSM7075962_H3K4me3.bw /path/to/GSM7075963_H3K27me3.bw /path/to/GSM7075960_H3K9me2.bw`
3. `bash /path/to/03_compartment_switch.sh`

The recorded workflow applies hicPCA to the obs_exp-transformed 20-kb KR matrices. C1 is inverted; C2, Q1 and Q2 are retained in the recorded averaging commands. The notes contain conflicting orientation recommendations (including a negative C2–Q1 correlation); verify the final tracks used for the manuscript before public release. The recorded averaging and classification commands are retained rather than silently changing the analysis. A coordinate-matching guard was added to the original paste-based classification; if it fails, inspect the original bin files. Zero is classified as A, as in the recorded code. Output BED columns: chromosome, start, end, class, WT PC1, honQ PC1. Delta is WT minus honQ.

These scripts have not been rerun on the study data. Final compartment figure plotting and downstream methylation integration are not included in this folder. Verify final orientation and matrix inputs against the manuscript before release.

## Additional source-audited material
Figure 5: 04_later_orientation_branch.sh reproduces later logged Q1/Q2 flips and mean2 naming; it is an alternative to 03, not a sequential step. Final orientation must be checked against figure input. 05_chromosome_switch_fractions.R uses original chromosome node CSVs and WT-class denominators. Network edge-generation source and final plotting variant remain unverified.
