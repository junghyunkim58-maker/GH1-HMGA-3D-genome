#!/usr/bin/env bash
set -euo pipefail
# Matrix metadata; supply original matrices as arguments.
for matrix in "$@"; do hicInfo --matrices "$matrix"; done
