#!/usr/bin/env bash
set -euo pipefail
multiBigwigSummary BED-file --BED genome_10kb.bed -b HON5-IP1.bw -o HON5_10kb.npz --outRawCounts HON5_10kb.tab
