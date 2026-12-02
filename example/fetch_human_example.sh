#!/usr/bin/env bash
# Recreate the example genotypes test.{bed,bim,fam} (427 individuals x 256,868 SNPs) from the
# GEMMA repository instead of redistributing them with fastGxE.
#
# Source: GEMMA example/HLC.{bed,bim,fam}, added in commit d9556d0 (2017-08-14,
# "Issue 58, add tests for GSLv2 NaN's ..."), unchanged since; shipped with GEMMA
# v0.97 to v0.98.5. GEMMA is GPL-3.0 ("All the files in this project are part of GEMMA").
# The example files are PLINK 1.9 output of
#   plink --bfile HLC --maf 0.05 --geno 0.05 --hwe 1e-6 --make-bed --out test
# (byte-identical; checked 2026-12-02 with PLINK v1.9.0-b.7.11).
#
# Usage: bash fetch_human_example.sh [outdir]   (default: the directory of this script;
#        needs curl, md5sum and PLINK 1.9, set PLINK=/path/to/plink if it is not on PATH)
set -euo pipefail
OUT="${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
PLINK="${PLINK:-plink}"
COMMIT=d9556d0aa21a084bd39f0188c88c8c3f09f71ab4
BASE="https://raw.githubusercontent.com/genetics-statistics/GEMMA/${COMMIT}/example"
TMP="$(mktemp -d)"; trap 'rm -rf "${TMP}"' EXIT
mkdir -p "${OUT}"
for ext in bed bim fam; do
  curl -sSfL -o "${TMP}/HLC.${ext}" "${BASE}/HLC.${ext}"
done
( cd "${TMP}" && md5sum -c --quiet - <<'EOF'
7435bdadf3a989e71103bde185b4783e  HLC.bed
8ffef822997a9bf7d1b17d9f6a140777  HLC.bim
76767977bc45a8bdb12d58a82a50645b  HLC.fam
EOF
)
"${PLINK}" --bfile "${TMP}/HLC" --maf 0.05 --geno 0.05 --hwe 1e-6 --make-bed --out "${OUT}/test" > /dev/null 2>&1
rm -f "${OUT}/test.log" "${OUT}/test.nosex"
( cd "${OUT}" && md5sum -c --quiet - <<'EOF'
285f1ec7c7d4ddf698dd01ec8f89e9cc  test.bed
30f3eb8184a4ba6205ab48ac774a79b3  test.bim
9aca53f8c2a78830495f2b1c4dcbcfa7  test.fam
EOF
)
echo "test.{bed,bim,fam} recreated in ${OUT}"
