# Análisis RNA-seq: Obeso1 vs Obeso2

Actividad grupal de la asignatura **Secuenciación y Ómicas de Próxima Generación** (UNIR) · Grupo 31

En este repositorio está el análisis de expresión diferencial que hemos hecho con los datos simulados de la actividad: 37 genes relacionados con la obesidad y cinco personajes de *Los Simpson* repartidos en dos grupos.

- Obeso1: Abraham y Homer Simpson (hombres)
- Obeso2: Marge Simpson, Patty y Selma Bouvier (mujeres)

## Resultados

Nos salen 8 genes diferencialmente expresados, y salen los mismos con los tres análisis que hemos hecho (DESeq2 con Salmon, edgeR con Salmon y DESeq2 con Bowtie2). MC4R, FTO, SIM1 y UBR2 están más altos en Obeso2, y LEPR, POMC, PCSK1 y SH2B1 en Obeso1. Casi todos son genes de la vía leptina-melanocortina, que controla el apetito.

| Gen | log2FC (Obeso2/Obeso1) | padj | Más alto en |
| --- | --- | --- | --- |
| MC4R | 2.79 | 1.4e-14 | Obeso2 |
| LEPR | -2.04 | 4.0e-10 | Obeso1 |
| UBR2 | 0.81 | 0.0099 | Obeso2 |
| FTO | 0.81 | 0.010 | Obeso2 |
| SIM1 | 0.81 | 0.010 | Obeso2 |
| SH2B1 | -0.81 | 0.010 | Obeso1 |
| PCSK1 | -0.78 | 0.010 | Obeso1 |
| POMC | -0.78 | 0.010 | Obeso1 |

Hemos considerado diferenciales los genes con padj < 0.05 y |log2FC| > 0.58 (cambio de 1,5 veces o más). La tabla completa está en `results/deg/deseq2_obeso2_vs_obeso1.csv`.

![Volcano plot](results/figures/fig_volcano.png)

![Expresión por persona y gen](results/figures/fig_tabla_expresion.png)

## Cómo lo hemos hecho

FastQC/MultiQC → fastp → Salmon (y Bowtie2 para comparar) → tximport → DESeq2 (y edgeR para validar) → g:Profiler

Los scripts están en `scripts/`, numerados en el orden en que se ejecutan (del 00 al 09).

Algunas decisiones que tuvimos que tomar por el camino:

- Los ficheros R1 y R2 no estaban bien emparejados (hay lecturas marcadas como /2 dentro de R1 y en tres muestras R2 tiene más lecturas que R1), así que tratamos todas las lecturas como single-end. Está comprobado en `results/qc/comprobacion_pares.tsv`.
- Juntamos los 706 tránscritos en sus 37 genes con tximport y el análisis lo hicimos por gen.
- Al principio pasábamos a DESeq2 los datos de tximport con la corrección por longitud de isoformas, pero en estos datos la longitud media cambiaba mucho de una muestra a otra aunque los conteos fueran iguales (en KSR2, de unas 6.400 a 17.500 pb), y eso metía ruido. Al final usamos directamente los conteos por gen.
- El sexo no lo metimos en el modelo porque coincide con el grupo (todos los de Obeso1 son hombres y todas las de Obeso2 mujeres).
- Para el alineamiento alternativo usamos Bowtie2 en vez de STAR o HISAT2 porque la referencia es un transcriptoma y no hace falta tener en cuenta el splicing.

### Calidad y cuantificación

fastp casi no quita lecturas (más del 99 % se conservan) y tanto Salmon como Bowtie2 asignan entre el 99,4 y el 99,9 % de las lecturas. Los conteos por gen de los dos programas salen prácticamente iguales. Los informes de MultiQC están en `results/qc/` (hay que descargarlos para verlos).

![Salmon vs Bowtie2](results/figures/fig_salmon_vs_bowtie2.png)

### Muestras

En el PCA el primer componente (98 % de la varianza) separa los dos grupos, y en el heatmap con los 37 genes las muestras también se agrupan por grupo.

![PCA](results/figures/fig_pca.png)

![Heatmap de los 37 genes](results/figures/fig_heatmap_todos.png)

### Genes diferenciales y validación

![Heatmap de los genes diferenciales](results/figures/fig_heatmap_deg.png)

![Comparación de los tres análisis](results/figures/fig_consenso.png)

### Enriquecimiento funcional

Con g:Profiler, usando el genoma humano de fondo, salen 6 términos relacionados con el apetito y el balance energético (respuesta a la hormona estimulante de melanocitos, regulación de la conducta alimentaria, señalización de adipocitoquinas...). Si se usan como fondo solo los 37 genes del panel no sale nada significativo, lo que tiene sentido porque el panel ya estaba elegido por estar relacionado con la obesidad.

![Enriquecimiento](results/figures/fig_enriquecimiento.png)

## Limitaciones

- Hay muy pocas muestras (solo 2 en Obeso1) y los datos son simulados, con muy poca variabilidad entre réplicas.
- Como el sexo coincide con el grupo, no podemos saber si algunas diferencias se deben al sexo y no a la obesidad.
- El panel de genes ya viene seleccionado, así que el enriquecimiento está sesgado.

## Reproducir el análisis

Los FASTQ y la referencia no están en el repo porque son material de la asignatura. Hay que copiarlos desde el zip de la actividad a `data/raw/` (los R1 y R2 de las cinco muestras) y a `data/reference/` (`Referencia.fasta` y `Transcrito_a_Gen.tsv`).

```bash
conda env create -f envs/cli.yml
conda env create -f envs/r.yml

conda activate rnaseq-cli
bash scripts/00_comprobar_pares.sh
bash scripts/01_qc.sh
bash scripts/02_fastp.sh
bash scripts/03_salmon.sh
bash scripts/05_bowtie2.sh

conda activate rnaseq-r
Rscript scripts/04_tximport.R
Rscript scripts/06_bowtie2_genes.R
Rscript scripts/07_deseq2.R
Rscript scripts/08_figuras.R
Rscript scripts/09_consenso.R
```

El script 09 necesita conexión a internet para g:Profiler.

## Grupo

- Aroa González: coordinación, repositorio y entornos, y corrección final del análisis
- @RocioEstMig: control de calidad (scripts 00 a 02)
- @MaribelEsquivel: cuantificación con Salmon y tximport (03 y 04)
- @DVaraCiruelos: alineamiento con Bowtie2 (05 y 06)
- @DanielGonzalezGarcia99: DESeq2 y figuras (07 y 08)
- Carmen Garijo: edgeR, consenso y enriquecimiento (09)

Licencia MIT.
