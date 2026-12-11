#!/bin/bash
# 02_fastp.sh - Limpieza de lecturas con fastp (cada fichero como single-end) y QC posterior
# Entrada: data/raw/*.fastq.gz
# Salida: data/processed/*.fastq.gz, informes en results/qc/fastp/,
#         results/qc/multiqc_fastp.html y results/qc/resumen_fastp.tsv
# Uso: bash scripts/02_fastp.sh

set -euo pipefail
mkdir -p data/processed results/qc/fastp results/qc/fastqc_fastp
for f in data/raw/*.fastq.gz; do
  base=$(basename "$f" .fastq.gz)
  fastp -i "$f" -o "data/processed/${base}.fastq.gz" \
    --cut_right --cut_right_mean_quality 20 --length_required 36 \
    -h "results/qc/fastp/${base}.html" -j "results/qc/fastp/${base}.json" -w 4
done
fastqc -t 4 --outdir results/qc/fastqc_fastp data/processed/*.fastq.gz
multiqc -f -o results/qc -n multiqc_fastp results/qc/fastp results/qc/fastqc_fastp

# Tabla resumen: lecturas antes y después del filtrado
printf "fichero\tlecturas_antes\tlecturas_despues\n" > results/qc/resumen_fastp.tsv
for j in results/qc/fastp/*.json; do
  python3 -c 'import json, os, sys; s = json.load(open(sys.argv[1]))["summary"]; print(os.path.basename(sys.argv[1])[:-5], s["before_filtering"]["total_reads"], s["after_filtering"]["total_reads"], sep="\t")' "$j" >> results/qc/resumen_fastp.tsv
done
cat results/qc/resumen_fastp.tsv

