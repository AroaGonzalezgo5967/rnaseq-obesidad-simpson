#!/bin/bash
# 03_salmon.sh - Índice del transcriptoma y cuantificación con Salmon (lecturas como single-end)
# Entrada: <carpeta>/<muestra>_R1.fastq.gz y _R2.fastq.gz (por defecto data/processed),
#          data/reference/Referencia.fasta
# Salida:  results/salmon/<muestra>/quant.sf y results/salmon/resumen_mapeo.tsv
# Uso:     bash scripts/03_salmon.sh            (lecturas limpias de fastp)
#          bash scripts/03_salmon.sh data/raw   (para probar con las lecturas crudas)
set -euo pipefail

entrada=${1:-data/processed}
indice=data/reference/salmon_index
mkdir -p results/salmon

# 1. Índice del transcriptoma (solo se crea la primera vez)
if [ ! -d "$indice" ]; then
  salmon index -t data/reference/Referencia.fasta -i "$indice" -k 31
fi

# 2. Cuantificación de cada muestra
for r1 in "$entrada"/*_R1.fastq.gz; do
  muestra=$(basename "$r1" _R1.fastq.gz)
  r2="$entrada/${muestra}_R2.fastq.gz"
  # -l U: librería no orientada. R1 y R2 entran juntos como lecturas sin pareja (-r)
  salmon quant -i "$indice" -l U -r "$r1" "$r2" -p 4 -o "results/salmon/${muestra}"
done

# 3. Resumen: porcentaje de lecturas asignadas por muestra
printf "muestra\tporcentaje_asignado\tlecturas_procesadas\n" > results/salmon/resumen_mapeo.tsv
for d in results/salmon/*/; do
  m=$(basename "$d")
  python3 -c 'import json, sys; d = json.load(open(sys.argv[1])); print(sys.argv[2], round(d["percent_mapped"], 2), d["num_processed"], sep="\t")' \
    "${d}aux_info/meta_info.json" "$m" >> results/salmon/resumen_mapeo.tsv
done
cat results/salmon/resumen_mapeo.tsv
