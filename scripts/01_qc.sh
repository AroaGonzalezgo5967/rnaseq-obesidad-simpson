
#!/bin/bash
# 01_qc.sh - Control de calidad de las lecturas crudas con FastQC y resumen con MultiQC
# Entrada: data/raw/*.fastq.gz
# Salida: results/qc/fastqc_raw/ y results/qc/multiqc_raw.html
# Uso: bash scripts/01_qc.sh

set -euo pipefail
mkdir -p results/qc/fastqc_raw
fastqc -t 4 --outdir results/qc/fastqc_raw data/raw/*.fastq.gz
multiqc -f -o results/qc -n multiqc_raw results/qc/fastqc_raw

