# Chromatin loop analysis

Run shell scripts with Bash and R scripts with Rscript from the same analysis working directory. Requirements: HiCExplorer, Chromosight, BEDTools, R with dplyr, readr and ggplot2. Inputs are TAIR10 KR-corrected matrices for C1/C2 (WT) and Q1/Q2 (quadruple mutant), the original promoter BED and DEG ID lists.

1. Call loops at 5, 10 and 20 kb; retain scores strictly greater than 0.35, 0.40 and 0.45, respectively.
2. Prepare 5-kb calls with sample labels.
3. Cluster both anchors with a 5-kb tolerance using the original sequential, mean-center clustering algorithm.
4. Classify clusters and intersect anchors with the original promoter BED. Genotype-specific clusters in this analysis require detection in at least one replicate of that genotype and absence in the other. Expected cluster counts: WT-specific 406, mutant-specific 702, shared 681 (38.1% shared). Expected associated gene counts: 1222, 1638, 2576, respectively.
5. Plot revised Fig. 1H from recorded replicate counts.

## Validation and outstanding inputs

These scripts were consolidated from the original loop analysis notes and revision plotting code. They have not been rerun on the sequencing data. The original promoter BED is required; its exact generation must be verified. Loop span plotting inputs, KEGG enrichment and network visualization are not included in this draft. The historical span extraction commands skipped the first row of already headerless files; the final input provenance needs confirmation before packaging that analysis. Software versions remain to be confirmed.

## Additional source-audited material
Figure 2B: 06_loop_DEG_statistics.R preserves recorded summary counts and Fisher tests; it does not regenerate counts from raw overlaps. GENOVA APA: executable source-derived script added as 08_GENOVA_APA.R; see 07_APA_method.md for inputs and limitations. Exact final panel assignment and KEGG remain unverified.
