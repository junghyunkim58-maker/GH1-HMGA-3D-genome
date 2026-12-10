# WGBS analysis

Scripts adapted from the original six-sample analysis record and revision conversion-efficiency calculation. Requires Trim Galore 0.6.10, cutadapt, Bismark, Bowtie2, GNU utilities and UCSC bedGraphToBigWig. Use the TAIR10 reference including Pt and Mt, and matching chromosome sizes. The genome directory must be writable for indexing. Run scripts with bash; positional arguments are documented at the top of each script.

Sample mapping: Col0_1–3 = CM1_S1, CM2_S2, CM3_S3; honQ_1–3 = QM1_S4, QM2_S5, QM3_S6.

1. `01_preprocessing.sh`: paired-end trimming, mapping, deduplication and cytosine extraction. The original scheduler jobs are consolidated into a serial loop; paths are parameterized. The documented Trim Galore `--core` spelling is normalized to `--cores`.
2. `02_context_tracks.sh`: DSS inputs (headerless chr, pos, N, X; 1-based positions) and per-cytosine methylation percentage tracks (0-based BED coordinates). Includes organellar chromosomes as in the source extraction; downstream nuclear analyses require filtering.
3. `03_conversion_efficiency.sh`: chloroplast-based estimated conversion efficiency, weighted by cytosine call counts across contexts. Expected percentages in sample order: 99.6663, 99.6678, 99.6496, 99.6535, 99.6585, 99.6515.

Draft: final DSS calling script and downstream integrative analyses are not included yet. Original records contain conflicting DMR parameter versions; confirm the final version before public release. Shell syntax checked, not rerun on sequencing data.

## Additional source-audited material
Figure 4: recorded CG/CHG DSS workflow added. Run from directory containing six sample context DSS files. CHH log uses delta=0.05/minCG=5 (including chromosome-wise run), unlike manuscript delta=0.10/minCG=3; do not infer final CHH settings. Global methylation and DMR profiles still require verification.
