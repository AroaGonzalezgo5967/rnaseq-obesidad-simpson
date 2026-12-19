# Expresión diferencial RNA-seq en obesidad: Obeso1 frente a Obeso2

Análisis de RNA-seq simulado de 37 genes relacionados con la obesidad en dos familias de *Los Simpson*. **Ocho genes cambian entre grupos**, y los detectan por igual tres análisis independientes: DESeq2 con Salmon, edgeR con Salmon y DESeq2 con Bowtie2.

| Grupo | Personajes | Sexo |
| --- | --- | --- |
| Obeso1 (familia 1) | Abraham Simpson, Homer Simpson | Hombres |
| Obeso2 (familia 2) | Marge Simpson, Patty Bouvier, Selma Bouvier | Mujeres |

## Resultado principal

Ocho genes forman dos bloques: **MC4R, FTO, SIM1 y UBR2** están más expresados en Obeso2, y **LEPR, POMC, PCSK1 y SH2B1** en Obeso1. Casi todos pertenecen a la vía leptina–melanocortina del hipotálamo, que regula el apetito.

| Gen | log2FC (Obeso2 / Obeso1) | padj (DESeq2) | Más alto en |
| --- | --- | --- | --- |
| MC4R | +2,79 | 1,4 × 10⁻¹⁴ | Obeso2 |
| LEPR | −2,04 | 4,0 × 10⁻¹⁰ | Obeso1 |
| UBR2 | +0,81 | 0,0099 | Obeso2 |
| FTO | +0,81 | 0,010 | Obeso2 |
| SIM1 | +0,81 | 0,010 | Obeso2 |
| SH2B1 | −0,81 | 0,010 | Obeso1 |
| PCSK1 | −0,78 | 0,010 | Obeso1 |
| POMC | −0,78 | 0,010 | Obeso1 |

Criterio: padj < 0,05 (Benjamini-Hochberg) y |log2FC| > 0,58, es decir, un cambio de al menos 1,5 veces. Tabla completa: [`results/deg/deseq2_obeso2_vs_obeso1.csv`](results/deg/deseq2_obeso2_vs_obeso1.csv).

<p align="center">
  <img src="results/figures/fig_volcano.png" width="48%" alt="Volcano plot de Obeso2 frente a Obeso1">
  <img src="results/figures/fig_tabla_expresion.png" width="48%" alt="Tabla de expresión por persona y gen">
</p>

## Pipeline

```mermaid
flowchart LR
  A["FASTQ<br/>5 muestras"] --> B["FastQC + MultiQC"]
  B --> C["fastp"]
  C --> D["Salmon"]
  C --> E["Bowtie2 + samtools"]
  D --> F["tximport<br/>tránscritos a genes"]
  E --> G["idxstats<br/>suma por gen"]
  F --> H["DESeq2"]
  F --> I["edgeR"]
  G --> J["DESeq2"]
  H --> K["Consenso<br/>8 genes"]
  I --> K
  J --> K
  K --> L["g:Profiler"]
```

## Decisiones técnicas

- **Lecturas tratadas como single-end.** R1 y R2 no están bien emparejados: en las cinco muestras hay lecturas de R1 marcadas como `/2`, desde la lectura 289 los nombres no coinciden en la misma posición, y en Marge, Patty y Selma el R2 tiene 24 lecturas más que el R1 ([comprobación](results/qc/comprobacion_pares.tsv)).
- **Análisis por gen, no por tránscrito.** Los 706 tránscritos de la referencia se suman en sus 37 genes con `tximport`.
- **Conteos por gen sin corrección por longitud de isoformas.** La longitud media de las isoformas variaba mucho entre muestras con los mismos conteos (KSR2: de 6.420 a 17.453 pb) y metía ruido artificial. Con los conteos por gen, Salmon y Bowtie2 dan exactamente el mismo resultado.
- **Diseño `~ condition`, con Obeso1 como referencia.** El sexo no entra en el modelo porque coincide al 100 % con el grupo.
- **Bowtie2 en lugar de STAR o HISAT2.** La referencia es un transcriptoma, sin intrones, así que no hace falta un alineador con *splicing*.

## Resultados por etapa

### Calidad y cuantificación

fastp conserva más del 99 % de las lecturas, y Salmon y Bowtie2 asignan entre el 99,4 % y el 99,9 % de cada muestra. Los conteos por gen de los dos métodos son idénticos (correlación de Pearson en log2 = 1,000). Informes de calidad: [antes de fastp](results/qc/multiqc_raw.html) y [después de fastp](results/qc/multiqc_fastp.html); hay que descargarlos para verlos.

<p align="center">
  <img src="results/figures/fig_salmon_vs_bowtie2.png" width="60%" alt="Conteos por gen de Salmon frente a Bowtie2">
</p>

### Visión global de las muestras

El primer componente principal (98 % de la varianza) separa los dos grupos, y el heatmap de los 37 genes agrupa las muestras por grupo.

<p align="center">
  <img src="results/figures/fig_pca.png" width="48%" alt="Análisis de componentes principales">
  <img src="results/figures/fig_heatmap_todos.png" width="40%" alt="Heatmap de los 37 genes">
</p>

### Genes diferenciales

<p align="center">
  <img src="results/figures/fig_heatmap_deg.png" width="48%" alt="Heatmap de los 8 genes diferenciales">
  <img src="results/figures/fig_MA.png" width="48%" alt="MA-plot">
</p>

### Validación entre métodos

Los tres análisis detectan los mismos 8 genes, con el mismo sentido y log2FC casi idénticos ([`results/deg/genes_consenso.csv`](results/deg/genes_consenso.csv)).

<p align="center">
  <img src="results/figures/fig_consenso.png" width="70%" alt="log2FC de los 8 genes en los tres análisis">
</p>

### Enriquecimiento funcional

Con el genoma humano como fondo salen 6 términos significativos: respuesta a la hormona estimulante de melanocitos, regulación de la conducta alimentaria, señalización hormonal, interacción ligando-receptor neuroactivo, señalización de adipocitoquinas y biosíntesis de hormonas peptídicas. Con los 37 genes del panel como fondo no sale ninguno ([`results/deg/`](results/deg/)).

<p align="center">
  <img src="results/figures/fig_enriquecimiento.png" width="75%" alt="Enriquecimiento funcional de los 8 genes">
</p>

## Limitaciones

- Muestras muy pocas (Obeso1: n = 2) y datos simulados con muy poca variabilidad entre réplicas.
- El sexo coincide con el grupo, así que no se puede separar el efecto de la familia del del sexo.
- El panel de 37 genes ya estaba elegido por su relación con la obesidad, lo que sesga el enriquecimiento frente al genoma.

## Cómo reproducir el análisis

Hace falta [conda](https://docs.conda.io/) en Linux, WSL o Mac. Los FASTQ y la referencia son material del curso y no se incluyen: hay que copiar en `data/raw/` los R1 y R2 de las cinco muestras, y en `data/reference/` `Referencia.fasta` y `Transcrito_a_Gen.tsv`, desde el zip de la actividad.

```bash
git clone https://github.com/AroaGonzalezgo5967/rnaseq-obesidad-simpson.git
cd rnaseq-obesidad-simpson
conda env create -f envs/cli.yml   # herramientas de terminal
conda env create -f envs/r.yml     # R y paquetes de Bioconductor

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
Rscript scripts/09_consenso.R      # necesita internet (g:Profiler)
```

## Autores

| Persona | Contribución |
| --- | --- |
| Aroa González ([@AroaGonzalezgo5967](https://github.com/AroaGonzalezgo5967)) | Coordinación, estructura del repositorio y entornos; corrección del análisis de expresión diferencial |
| [@RocioEstMig](https://github.com/RocioEstMig) | Comprobación del emparejamiento, control de calidad y limpieza (scripts 00–02) |
| [@MaribelEsquivel](https://github.com/MaribelEsquivel) | Cuantificación con Salmon y paso a genes (scripts 03–04) |
| [@DVaraCiruelos](https://github.com/DVaraCiruelos) | Alineamiento con Bowtie2 y comparación de métodos (scripts 05–06) |
| [@DanielGonzalezGarcia99](https://github.com/DanielGonzalezGarcia99) | Expresión diferencial con DESeq2 y figuras (scripts 07–08) |
| Carmen Garijo García | Validación con edgeR, consenso y enriquecimiento funcional (script 09) |

## Licencia

Distribuido bajo licencia MIT. Ver [LICENSE](LICENSE).
