# Hi-C matrix analysis

C1 and C2 are Col-0 biological replicates; Q1 and Q2 are honQ (GH1-HMGA quadruple mutant) biological replicates. The reference genome is TAIR10 and the restriction enzyme is DpnII.

Requirements: Bash and HiCExplorer (hicConvertFormat, hicCorrectMatrix, hicTransform, hicCorrelate, hicSumMatrices, hicCompareMatrices, hicPlotMatrix). HiC-Pro 3.0.0 raw matrix outputs are required as input. This directory begins at the raw matrix stage; it does not include the upstream HiC-Pro configuration or alignment commands.

Run the scripts in numerical order:

```bash
bash 01_matrix_processing.sh /path/to/WT/hic_results/matrix /path/to/quad/hic_results/matrix matrices
bash 02_replicate_correlation.sh matrices correlations
bash 03_differential_contact_maps.sh matrices differential_maps
```

Raw matrices are converted to H5, KR-normalized, and transformed using `obs_exp_lieberman`. Correlations use KR-normalized matrices at 10 and 40 kb, Pearson correlation, log1p transformation and the 10 kb–2 Mb distance range. Differential maps use 40-kb O/E matrices summed across replicates, with log2(quad/WT). Within-genotype log2 ratios are included for the revision. Plotting assumes chromosome names chr1–chr5, as in the original plotting commands.

The commands were consolidated from analysis records and paths were parameterized for portability. The scripts have not been rerun against the original matrices. The exact HiCExplorer version and the final correlation panel resolution remain to be verified against the original run records before release.

## Additional source-audited material
Figure 1C and supplementary differential maps: existing scripts retain 40 kb KR O/E log2 ratios. 04_matrix_qc.sh reports matrix metadata (hicInfo documented in analysis log). Original HiC-Pro configuration and read-level QC reports are not supplied; correlation resolution remains unresolved.

## GENOVA contact probability decay
Run `Rscript /path/to/01_HiC/05_GENOVA_RCP.R` from the directory containing `{sample}_{1,5,10,20}kb_KR.cool`. Requires GENOVA, dplyr and ggplot2. Original RCP maximum distances are 1, 2, 5 and 10 Mb, respectively. The script exports smoothed curves, fitted log-log slopes and the original 1-kb local slope (<10 kb). It removes hard-coded regression annotations and saves calculated coefficients instead. The original GENOVA version and final figure selection are not independently verified. R scripts have not been executed.
