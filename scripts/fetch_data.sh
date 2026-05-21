#!/usr/bin/env bash
# Fetch the standard E. coli + GRCh38 human chromosome test set used in the
# HiRGC paper's evaluation. All files land in `data/` (gitignored).
#
# Sources:
#   - NCBI Datasets / RefSeq via direct FTP URLs (no auth, stable)
#   - UCSC Genome Browser for GRCh38 per-chromosome FASTA
#
# Authors: Dominik Prce, Ivan Cosic
set -eo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
DATA="${ROOT}/data"
ECOLI_DIR="${DATA}/ecoli"
HUMAN_DIR="${DATA}/human"

mkdir -p "${ECOLI_DIR}" "${HUMAN_DIR}"

fetch_gz() {
  local url="$1"
  local out="$2"
  if [[ -s "${out}" ]]; then
    echo "[skip] ${out} already present"
    return 0
  fi
  echo "[fetch] ${url}"
  if ! curl -fsSL "${url}" -o "${out}.gz"; then
    echo "[warn] download failed for ${url} — skipping"
    rm -f "${out}.gz"
    return 0
  fi
  if ! gunzip -f "${out}.gz"; then
    echo "[warn] gunzip failed for ${out}.gz — skipping"
    rm -f "${out}.gz"
    return 0
  fi
}

# ---------------------------------------------------------------------------
# E. coli — six representative strains. K-12 MG1655 is the reference; the
# rest are targets. All ~5 Mb each.
# Uses parallel arrays for compatibility with macOS bash 3.2 (no `declare -A`).
# ---------------------------------------------------------------------------
ECOLI_NAMES=(
  "K12_MG1655"
  "K12_W3110"
  "K12_DH10B"
  "B_REL606"
  "BL21_DE3"
  "BW2952"
  "ATCC8739"
  "DH1"
  "O157H7_Sakai"
  "O157H7_EDL933"
  "CFT073"
  "UTI89"
  "536"
  "ED1a"
  "IAI1"
  "IAI39"
  "SE11"
  "SE15"
  "HS_H10407"
  "HS"
  "S88"
  "SMS_3_5"
)
ECOLI_URLS=(
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/005/845/GCA_000005845.2_ASM584v2/GCA_000005845.2_ASM584v2_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/010/245/GCA_000010245.1_ASM1024v1/GCA_000010245.1_ASM1024v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/019/425/GCA_000019425.1_ASM1942v1/GCA_000019425.1_ASM1942v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/017/985/GCA_000017985.1_ASM1798v1/GCA_000017985.1_ASM1798v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/009/565/GCA_000009565.2_ASM956v2/GCA_000009565.2_ASM956v2_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/022/665/GCA_000022665.1_ASM2266v1/GCA_000022665.1_ASM2266v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/019/385/GCA_000019385.1_ASM1938v1/GCA_000019385.1_ASM1938v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/023/365/GCA_000023365.1_ASM2336v1/GCA_000023365.1_ASM2336v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/008/865/GCA_000008865.2_ASM886v2/GCA_000008865.2_ASM886v2_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/006/665/GCA_000006665.1_ASM666v1/GCA_000006665.1_ASM666v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/007/445/GCA_000007445.1_ASM744v1/GCA_000007445.1_ASM744v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/013/265/GCA_000013265.1_ASM1326v1/GCA_000013265.1_ASM1326v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/013/305/GCA_000013305.1_ASM1330v1/GCA_000013305.1_ASM1330v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/026/305/GCA_000026305.1_ASM2630v1/GCA_000026305.1_ASM2630v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/026/265/GCA_000026265.1_ASM2626v1/GCA_000026265.1_ASM2626v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/026/345/GCA_000026345.1_ASM2634v1/GCA_000026345.1_ASM2634v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/010/385/GCA_000010385.1_ASM1038v1/GCA_000010385.1_ASM1038v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/010/485/GCA_000010485.1_ASM1048v1/GCA_000010485.1_ASM1048v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/210/475/GCA_000210475.1_ASM21047v1/GCA_000210475.1_ASM21047v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/017/765/GCA_000017765.1_ASM1776v1/GCA_000017765.1_ASM1776v1_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/026/285/GCA_000026285.2_ASM2628v2/GCA_000026285.2_ASM2628v2_genomic.fna.gz"
  "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/019/645/GCA_000019645.1_ASM1964v1/GCA_000019645.1_ASM1964v1_genomic.fna.gz"
)

for i in "${!ECOLI_NAMES[@]}"; do
  fetch_gz "${ECOLI_URLS[$i]}" "${ECOLI_DIR}/${ECOLI_NAMES[$i]}.full.fa"
  if [[ -s "${ECOLI_DIR}/${ECOLI_NAMES[$i]}.full.fa" ]] && \
     [[ ! -s "${ECOLI_DIR}/${ECOLI_NAMES[$i]}.fa" ]]; then
    python3 "${SCRIPT_DIR}/extract_longest_record.py" \
      "${ECOLI_DIR}/${ECOLI_NAMES[$i]}.full.fa" \
      "${ECOLI_DIR}/${ECOLI_NAMES[$i]}.fa" || true
  fi
done

# ---------------------------------------------------------------------------
# Human (GRCh38) — representative chromosomes (chr1, chr14, chr19, chr22,
# chrX). UCSC's "soft-masked" per-chromosome FASTA files. ~250 Mb for chr1
# down to ~50 Mb for chr22.
# ---------------------------------------------------------------------------
UCSC_BASE="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes"
for chr in chr1 chr14 chr19 chr22 chrX; do
  fetch_gz "${UCSC_BASE}/${chr}.fa.gz" "${HUMAN_DIR}/${chr}.fa"
done

# ---------------------------------------------------------------------------
# CHM13 (T2T) chromosomes — a different human individual, used as the
# cross-individual *target* against GRCh38 references. This matches the
# evaluation setup of the HiRGC paper, where the algorithm is exercised on
# two distinct individuals' chromosomes (~99.9% similarity). UCSC name for
# the T2T-CHM13 v2.0 assembly is `hs1`.
# ---------------------------------------------------------------------------
CHM13_DIR="${DATA}/chm13"
mkdir -p "${CHM13_DIR}"
CHM13_BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/914/755/GCA_009914755.4_T2T-CHM13v2.0/GCA_009914755.4_T2T-CHM13v2.0_assembly_structure/Primary_Assembly/assembled_chromosomes/FASTA"
for chr in chr1 chr14 chr19 chr22 chrX; do
  fetch_gz "${CHM13_BASE}/${chr}.fna.gz" "${CHM13_DIR}/${chr}.fa"
done

echo "[done] all data in ${DATA}/"
du -sh "${ECOLI_DIR}" "${HUMAN_DIR}" "${CHM13_DIR}"
