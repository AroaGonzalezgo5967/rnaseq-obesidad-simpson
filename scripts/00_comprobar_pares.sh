#!/bin/bash
# 00_comprobar_pares.sh - Comprueba si R1 y R2 de cada muestra están bien emparejados
# Entrada: data/raw/<muestra>_R1.fastq.gz y data/raw/<muestra>_R2.fastq.gz
# Salida: results/qc/comprobacion_pares.tsv
# Uso: bash scripts/00_comprobar_pares.sh

set -euo pipefail
mkdir -p results/qc
salida=results/qc/comprobacion_pares.tsv
printf "muestra\tlecturas_R1\tlecturas_R2\tR1_marcadas_/2\tR2_marcadas_/1\tnombres_distintos_en_misma_posicion\n" > "$salida"
for r1 in data/raw/*_R1.fastq.gz; do
  muestra=$(basename "$r1" _R1.fastq.gz)
  r2="data/raw/${muestra}_R2.fastq.gz"
  n1=$(gzip -dc "$r1" | awk 'NR%4==1' | wc -l | tr -d ' ')
  n2=$(gzip -dc "$r2" | awk 'NR%4==1' | wc -l | tr -d ' ')
  mal1=$(gzip -dc "$r1" | awk 'NR%4==1 && /\/2$/' | wc -l | tr -d ' ')
  mal2=$(gzip -dc "$r2" | awk 'NR%4==1 && /\/1$/' | wc -l | tr -d ' ')
  distintos=$(paste <(gzip -dc "$r1" | awk 'NR%4==1 {sub(/\/[12]$/, ""); print}') \
                    <(gzip -dc "$r2" | awk 'NR%4==1 {sub(/\/[12]$/, ""); print}') \
              | awk -F'\t' '$1 != $2' | wc -l | tr -d ' ')
  printf "%s\t%s\t%s\t%s\t%s\t%s\n" "$muestra" "$n1" "$n2" "$mal1" "$mal2" "$distintos" >> "$salida"
done
cat "$salida"

