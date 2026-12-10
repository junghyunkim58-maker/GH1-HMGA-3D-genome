# GENOVA APA method
Source: Genova.R (original analysis log).
Run `Rscript /path/to/03_Loops/08_GENOVA_APA.R` from the directory containing the original COOL and BEDPE inputs.
Requires GENOVA, reshape2 and ggplot2. Original GENOVA version is not recorded.
The script retains the original APA defaults, sample-specific and C2-reference comparisons at 10 and 20 kb, and regional loop sets. The difference is honQ replicate mean minus WT replicate mean. Original difference plots label 21 bins (±10 bins); the script checks this dimension rather than changing APA defaults.
Input names: `{sample}_{10,20}kb_KR.cool`, `{sample}_loops_{10,20}kb_highconf.tsv`, `C2_loops_{10,20}kb_no_Peri.tsv`, `C2_loops_{10,20}kb_Peri_overlap.tsv`. Loop files must be headerless six-column BEDPE. Regional BEDPE files are required as original inputs.
The original source contains multiple analysis branches; their exact assignment to final manuscript panels has not been independently verified. No data rerun or R execution validation was performed.
