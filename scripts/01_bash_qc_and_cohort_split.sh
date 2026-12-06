#!/usr/bin/env bash
# ==============================================================================
# Step 1 (Linux / Bash): Clinical Dataset QC, Cohort Filtering & Mutation Audit
#
# Demonstrates reproducible Unix/Linux bioinformatics text-processing pipelines
# (awk, grep, cut, sort, uniq, wc, pipes) on Stanford HIVdb PI_DataSet.txt and
# PDB structure 2IEN.pdb. Runs natively on Linux, macOS, or Windows Git Bash.
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
RAW_TSV="${ROOT_DIR}/data/raw/PI_DataSet.txt"
RAW_PDB="${ROOT_DIR}/data/raw/2IEN.pdb"
PROC_DIR="${ROOT_DIR}/data/processed"
TABLE_DIR="${ROOT_DIR}/results/tables"

mkdir -p "${PROC_DIR}" "${TABLE_DIR}"

SUMMARY_OUT="${TABLE_DIR}/bash_qc_summary.txt"
QC_TSV="${PROC_DIR}/bash_isolate_qc.tsv"
DRV_RES_TSV="${PROC_DIR}/drv_resistant_isolates.tsv"
DRV_SUS_TSV="${PROC_DIR}/drv_susceptible_isolates.tsv"

# Strip optional CR (\r) line endings cleanly via tr before processing
CLEAN_TSV="${PROC_DIR}/PI_DataSet_unix.tsv"
tr -d '\r' < "${RAW_TSV}" > "${CLEAN_TSV}"

TOTAL_LINES=$(wc -l < "${CLEAN_TSV}")
TOTAL_ISOLATES=$((TOTAL_LINES - 1))
TOTAL_COLS=$(head -n 1 "${CLEAN_TSV}" | awk -F'\t' '{print NF}')

# 1. Per-drug non-NA phenotype availability using awk
DRUG_COUNTS=$(awk -F'\t' '
NR == 1 {
    for (i = 2; i <= 9; i++) drug[i] = $i
    next
}
{
    for (i = 2; i <= 9; i++) {
        if ($i != "NA" && $i != "") {
            n[i]++
            if (($i + 0) >= 10.0) high[i]++
            else if (($i + 0) < 3.0) susc[i]++
        }
    }
}
END {
    printf "%-6s\t%-8s\t%-14s\t%-14s\n", "Drug", "N_Valid", "HighRes(>=10x)", "Susc(<3x)"
    for (i = 2; i <= 9; i++) {
        printf "%-6s\t%-8d\t%-14d\t%-14d\n", drug[i], n[i], high[i], susc[i]
    }
}' "${CLEAN_TSV}")

# 2. Compute per-isolate protease mutation count (cols 10..108 = P1..P99)
#    Consensus B wild-type is "-", missing/indels are "." or "~" or "#"
awk -F'\t' '
BEGIN { OFS = "\t" }
NR == 1 {
    print "SeqID", "FPV", "ATV", "IDV", "LPV", "NFV", "SQV", "TPV", "DRV", "n_pr_mutations"
    next
}
{
    muts = 0
    for (i = 10; i <= 108; i++) {
        if ($i != "-" && $i != "." && $i != "~" && $i != "" && $i != "*") {
            muts++
        }
    }
    print $1, $2, $3, $4, $5, $6, $7, $8, $9, muts
}' "${CLEAN_TSV}" > "${QC_TSV}"

# 3. Split Darunavir (DRV, col 9) into High-Resistance (>=10x) vs Susceptible (<3x)
head -n 1 "${CLEAN_TSV}" > "${DRV_RES_TSV}"
awk -F'\t' 'NR > 1 && $9 != "NA" && ($9 + 0) >= 10.0' "${CLEAN_TSV}" >> "${DRV_RES_TSV}"

head -n 1 "${CLEAN_TSV}" > "${DRV_SUS_TSV}"
awk -F'\t' 'NR > 1 && $9 != "NA" && ($9 + 0) < 3.0' "${CLEAN_TSV}" >> "${DRV_SUS_TSV}"

N_DRV_RES=$(( $(wc -l < "${DRV_RES_TSV}") - 1 ))
N_DRV_SUS=$(( $(wc -l < "${DRV_SUS_TSV}") - 1 ))

# 4. Classic Unix pipe (cut | grep | sort | uniq -c | sort -rn) at key codon P84 (col 93 = 9 + 84)
TOP_P84_RES=$(cut -f93 "${DRV_RES_TSV}" | tail -n +2 | grep -vE '^(-|\.|~)$' | sort | uniq -c | sort -rn | head -n 5 || true)
TOP_P82_RES=$(cut -f91 "${DRV_RES_TSV}" | tail -n +2 | grep -vE '^(-|\.|~)$' | sort | uniq -c | sort -rn | head -n 5 || true)
TOP_P54_RES=$(cut -f63 "${DRV_RES_TSV}" | tail -n +2 | grep -vE '^(-|\.|~)$' | sort | uniq -c | sort -rn | head -n 5 || true)

# 5. Inspect 2IEN.pdb chains and non-water HETATM ligands directly via grep + awk
PDB_CHAINS=$(grep '^ATOM  ' "${RAW_PDB}" | cut -c22 | sort -u | tr '\n' ' ')
PDB_LIGANDS=$(grep '^HETATM' "${RAW_PDB}" | awk '{res=substr($0,18,3); gsub(/ /,"",res); if (res != "HOH") print res}' | sort | uniq -c | sort -rn)

{
    echo "=== Linux/Bash Clinical Genomics QC Report (Stanford HIVdb PI_DataSet) ==="
    echo "Input TSV: ${RAW_TSV}"
    echo "Total clinical isolates: ${TOTAL_ISOLATES} | Columns: ${TOTAL_COLS}"
    echo ""
    echo "--- Phenotype Availability Across 8 FDA-Approved Protease Inhibitors ---"
    echo "${DRUG_COUNTS}"
    echo ""
    echo "--- Darunavir (DRV) Stratified Cohorts ---"
    echo "DRV High-Resistance (>= 10x fold-change): ${N_DRV_RES} isolates -> ${DRV_RES_TSV}"
    echo "DRV Susceptible     (<   3x fold-change): ${N_DRV_SUS} isolates -> ${DRV_SUS_TSV}"
    echo ""
    echo "--- Top Substitutions in DRV-Resistant Isolates (Unix cut|grep|sort|uniq) ---"
    echo "Codon P84 (active site):"
    echo "${TOP_P84_RES}"
    echo "Codon P82 (active site):"
    echo "${TOP_P82_RES}"
    echo "Codon P54 (flap region):"
    echo "${TOP_P54_RES}"
    echo ""
    echo "--- PDB 2IEN Structural Quick Audit (grep + cut + awk) ---"
    echo "Protein chains present: ${PDB_CHAINS}"
    echo "Non-water HETATM atom counts:"
    echo "${PDB_LIGANDS}"
} > "${SUMMARY_OUT}"

cat "${SUMMARY_OUT}"
