#!/usr/bin/env python3
"""Count exact consensus TAD coordinate membership across three histone classes."""
import sys
from pathlib import Path
from collections import Counter
p = Path(sys.argv[1])
def coords(path):
    with path.open() as f:
        return {tuple(line.split()[:3]) for line in f if line.strip() and not line.startswith('#')}
print('Genotype\tNumber_of_marks\tTAD_count\tPercent')
for g in ('WT','honQ'):
    all_tads = coords(p / f'{g}_consensus_TADs_1kb_f0.5.bed')
    marks = [coords(p / f'{g}_consensus_TADs_{m}_f0.5.bed') for m in ('H3K27me3','H3K4me3','H3K9me2')]
    if any(m-all_tads for m in marks):
        raise ValueError(f'{g}: histone-specific coordinates not present in all TADs')
    c = Counter(sum(t in m for m in marks) for t in all_tads)
    for k in range(4):
        print(f'{g}\t{k}\t{c[k]}\t{100*c[k]/len(all_tads):.4f}')
