#!/bin/bash
# 05_bowtie2.sh - Alinea las lecturas al transcriptoma con Bowtie2 y cuenta lecturas por tránscrito
# Entrada: <carpeta>/<muestra>_R1.fastq.gz y _R2.fastq.gz (por defecto data/processed),
#          data/reference/Referencia.fasta
# Salida: results/bowtie2/<muestra>.idxstats.tsv (lecturas por tránscrito) y <muestra>.log
#         (los BAM se generan pero no se suben)
# Uso: bash scripts/05_bowtie2.sh            (lecturas limpias de fastp)
#      bash scripts/05_bowtie2.sh data/raw   (para probar con las lecturas crudas)

set -euo pipefail
entrada=${1:-data/processed}
indice=data/reference/bowtie2_index
mkdir -p results/bowtie2

if [ ! -f "${indice}.1.bt2" ]; then
  bowtie2-build --threads 4 data/reference/Referencia.fasta "$indice"
fi

for r1 in "$entrada"/*_R1.fastq.gz; do
  muestra=$(basename "$r1" _R1.fastq.gz)
  r2="$entrada/${muestra}_R2.fastq.gz"
  # -U con dos ficheros separados por coma: R1 y R2 como lecturas sin pareja
  bowtie2 -p 4 -x "$indice" -U "${r1},${r2}" 2> "results/bowtie2/${muestra}.log" \
    | samtools sort -o "results/bowtie2/${muestra}.bam" -
  samtools index "results/bowtie2/${muestra}.bam"
  samtools idxstats "results/bowtie2/${muestra}.bam" > "results/bowtie2/${muestra}.idxstats.tsv"
done

grep -H "overall alignment rate" results/bowtie2/*.log
