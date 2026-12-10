# Integrative analyses

These scripts are reconstructed from analysis records and revision commands; they have not been rerun on the original data. Verify against final figure scripts before public release.

## HON5 and DNA methylation (Fig. 4F)
Run `01_HON5_signal.sh` with the original genome_10kb.bed and HON5-IP1.bw. Run `Rscript 02_methylation_correlation.R` with CG, CHG and CHH `_10kb_delta.tsv` files (columns chr, start, end, delta; delta = mutant minus WT, percentage points). Requires dplyr, ggplot2 and ggpointdensity. Expected nuclear bins: 11916 per context; Spearman rho approximately 0.170, 0.513 and 0.526. Plot dimensions are illustrative; verify final figure styling and regression R2 against original results.

## ATAC-seq (Fig. S4)
Use GSE270450 (GSM8343165, GSM8343166) and GSE287841 (GSM8709516) WT bigWigs. Run 03_ATAC_profiles.sh separately for each dataset, providing the original HON5 summit BED and nuclear 1-kb bound/unbound TAD boundary BEDs with matching chromosome names. Expected boundary counts: 2727 bound and 5261 unbound; summit count 20907. Requires deepTools. The script generates profiles and raw boundary signal summaries; final statistical plots, regional stratification and peak/boundary preparation are not included pending verification of original scripts.

Other multi-omics analyses (DMR overlap, promoter/loop associations, compartment methylation) are not included in this draft.

## Additional source-audited material
Figure 4I: 04_DMR_promoter_statistics.R uses recorded aggregate counts and all-context non-DMR complement, not raw overlap regeneration. Supplementary ATAC: 05_ATAC_boundary_statistics.R uses original nuclear BEDs and quantification tables; pericentromeric stratification still missing.
