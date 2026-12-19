# 09_consenso.R
# Autora: Carmen Garijo García
# Objetivo: análisis diferencial y genes de consenso.

# Cargo las librerías necesarias.
library(tximport)
library(edgeR)
library(DESeq2)
library(ggplot2)
library(gprofiler2)

# Establezco los umbrales para identificar los genes
# diferencialmente expresados.

umbral_padj <- 0.05
umbral_lfc  <- 0.58
# Importo la tabla de metadatos de las cinco muestras.

meta <- read.delim("data/metadata/samples.tsv")

# Asigno el nombre de cada muestra a su fila.

rownames(meta) <- meta$sample

# Establezco Obeso1 como grupo de referencia.

meta$condition <- factor(meta$condition,
                         levels = c("Obeso1", "Obeso2"))

# Compruebo los metadatos.

print(meta)
# Importo la tabla que relaciona cada transcrito
# con su gen correspondiente.

tx2gene <- read.delim(
  "data/reference/Transcrito_a_Gen.tsv",
  header = FALSE,
  col.names = c("TXNAME", "GENEID")
)

# Compruebo los primeros registros de la tabla.

head(tx2gene)

# Compruebo sus dimensiones.

dim(tx2gene)

# Compruebo el número de genes diferentes.

length(unique(tx2gene$GENEID))
# Importo la tabla que relaciona los transcritos con sus genes.
tx2gene <- read.delim(
  "data/reference/Transcrito_a_Gen.tsv",
  header = FALSE,
  col.names = c("TXNAME", "GENEID")
)

# Compruebo los datos importados.
head(tx2gene)
dim(tx2gene)

# Compruebo el número de genes diferentes.
length(unique(tx2gene$GENEID))
list.files("results", recursive = TRUE)
# Cargo los resultados de Salmon importados previamente.
txi <- readRDS("results/counts/txi_salmon.rds")

# Compruebo las dimensiones de la matriz de conteos.
dim(txi$counts)

# Compruebo los nombres de las muestras.
colnames(txi$counts)

# Compruebo el método utilizado para obtener los conteos.
txi$countsFromAbundance
# Establezco la ruta de los archivos de cuantificación de Salmon.
files <- file.path("results/salmon", meta$sample, "quant.sf")

# Asigno a cada archivo el nombre de su muestra.
names(files) <- meta$sample

# Compruebo que existen todos los archivos.
file.exists(files)
# Importo los resultados de Salmon para el análisis con edgeR.
txi_edger <- tximport(
  files,
  type = "salmon",
  tx2gene = tx2gene,
  countsFromAbundance = "no"
)

# Compruebo las dimensiones de los conteos obtenidos.
dim(txi_edger$counts)

# Compruebo que las muestras coinciden con los metadatos.
identical(colnames(txi_edger$counts), rownames(meta))
# Creo un objeto de edgeR con los conteos y los grupos de comparación.
dge <- DGEList(
  counts = txi_edger$counts,
  group = meta$condition
)

# Compruebo la información del objeto.
dge$samples
# Creo la matriz de diseño para comparar Obeso2 frente a Obeso1.
design <- model.matrix(~ condition, data = meta)

print(design)
# Identifico los genes con suficiente expresión para el análisis.
keep <- filterByExpr(dge, design = design)

# Compruebo cuántos genes se mantienen y cuántos se eliminan.
table(keep)

# Elimino los genes con expresión insuficiente.
dge <- dge[keep, , keep.lib.sizes = FALSE]

# Compruebo las dimensiones después del filtrado.
dim(dge)
# Calculo los factores de normalización mediante el método TMM.
dge <- calcNormFactors(dge, method = "TMM")

# Compruebo los factores de normalización.
dge$samples
# Estimo la dispersión de los conteos de expresión génica.
dge <- estimateDisp(dge, design)

# Compruebo la dispersión común estimada.
dge$common.dispersion
# Ajusto el modelo estadístico.
fit <- glmQLFit(dge, design)

# Comparo la expresión génica de Obeso2 frente a Obeso1.
qlf <- glmQLFTest(fit, coef = "conditionObeso2")

# Obtengo los resultados de todos los genes analizados.
resultados_edger <- topTags(qlf, n = Inf)$table

# Visualizo los resultados.
print(resultados_edger)
# Selecciono los genes que cumplen los dos criterios establecidos.
deg_edger <- subset(resultados_edger,
                    FDR < umbral_padj &
                      abs(logFC) > umbral_lfc)

# Visualizo los genes diferencialmente expresados.
print(deg_edger)

# Compruebo el número de genes seleccionados.
nrow(deg_edger)
# Guardo los resultados de los 37 genes analizados con edgeR.
write.csv(resultados_edger,
          "results/deg/edger_obeso2_vs_obeso1.csv")

# Guardo únicamente los genes diferencialmente expresados.
write.csv(deg_edger,
          "results/deg/edger_genes_significativos.csv")
list.files("results/deg")
# Importo los resultados de DESeq2 obtenidos a partir de Salmon.
resultados_deseq2 <- read.csv(
  "results/deg/deseq2_obeso2_vs_obeso1.csv"
)

# Compruebo la estructura de los resultados.
head(resultados_deseq2)
colnames(resultados_deseq2)
# Selecciono los genes diferencialmente expresados de DESeq2.
deg_deseq2 <- subset(resultados_deseq2,
                     padj < umbral_padj &
                       abs(log2FoldChange) > umbral_lfc)

# Compruebo los genes seleccionados.
print(deg_deseq2)
nrow(deg_deseq2)
# Identifico los genes significativos comunes entre edgeR y DESeq2.
genes_comunes <- intersect(rownames(deg_edger),
                           deg_deseq2$gen)

# Visualizo los genes comunes.
print(genes_comunes)

# Compruebo cuántos genes coinciden.
length(genes_comunes)
# Importo la matriz de conteos por gen obtenida con Bowtie2.
conteos_bowtie2 <- read.csv(
  "results/counts/bowtie2_conteos_gen.csv"
)

# Compruebo la estructura de los datos.
head(conteos_bowtie2)
dim(conteos_bowtie2)
colnames(conteos_bowtie2)
# Asigno los nombres de los genes a las filas.
rownames(conteos_bowtie2) <- conteos_bowtie2$X

# Elimino la columna X y transformo los datos en una matriz.
matriz_bowtie2 <- as.matrix(conteos_bowtie2[, -1])

# Compruebo las dimensiones de la matriz.
dim(matriz_bowtie2)

# Compruebo que el orden de las muestras es correcto.
identical(colnames(matriz_bowtie2), rownames(meta))
# Creo el objeto de DESeq2 a partir de los conteos de Bowtie2.
dds_bowtie2 <- DESeqDataSetFromMatrix(
  countData = matriz_bowtie2,
  colData = meta,
  design = ~ condition
)

# Realizo el análisis de expresión diferencial.
dds_bowtie2 <- DESeq(dds_bowtie2)

# Obtengo los resultados de la comparación Obeso2 frente a Obeso1.
res_bowtie2 <- results(
  dds_bowtie2,
  contrast = c("condition", "Obeso2", "Obeso1")
)

# Visualizo los resultados.
print(res_bowtie2)
# Transformo los resultados de Bowtie2 en un data frame.
resultados_bowtie2 <- as.data.frame(res_bowtie2)

# Selecciono los genes que cumplen ambos criterios.
deg_bowtie2 <- subset(resultados_bowtie2,
                      padj < umbral_padj &
                        abs(log2FoldChange) > umbral_lfc)

# Visualizo los genes seleccionados.
print(deg_bowtie2)

# Compruebo cuántos genes cumplen los criterios.
nrow(deg_bowtie2)
# Guardo los resultados completos del análisis Bowtie2 + DESeq2.
write.csv(resultados_bowtie2,
          "results/deg/bowtie2_deseq2_obeso2_vs_obeso1.csv")

# Guardo los genes diferencialmente expresados.
write.csv(deg_bowtie2,
          "results/deg/bowtie2_genes_significativos.csv")
# Identifico los genes significativos comunes a los tres análisis.
genes_consenso <- intersect(genes_comunes,
                            rownames(deg_bowtie2))

# Visualizo los genes de consenso.
print(genes_consenso)

# Compruebo el número de genes de consenso.
length(genes_consenso)
# Creo una tabla comparativa de los cambios de expresión.
tabla_consenso <- data.frame(
  gen = genes_consenso,
  Salmon_DESeq2 = deg_deseq2$log2FoldChange[
    match(genes_consenso, deg_deseq2$gen)],
  Salmon_edgeR = deg_edger[genes_consenso, "logFC"],
  Bowtie2_DESeq2 = deg_bowtie2[genes_consenso, "log2FoldChange"]
)

print(tabla_consenso)
# Compruebo si los tres análisis coinciden en la dirección del cambio.
tabla_consenso$concordancia <-
  sign(tabla_consenso$Salmon_DESeq2) ==
  sign(tabla_consenso$Salmon_edgeR) &
  sign(tabla_consenso$Salmon_DESeq2) ==
  sign(tabla_consenso$Bowtie2_DESeq2)

print(tabla_consenso)
# Mantengo los genes que presentan concordancia en los tres análisis.
tabla_consenso <- subset(tabla_consenso, concordancia == TRUE)

# Guardo la tabla definitiva de genes de consenso.
write.csv(tabla_consenso,
          "results/deg/genes_consenso.csv",
          row.names = FALSE)
# Organizo los datos para representar los tres métodos.
datos_grafica <- data.frame(
  gen = rep(tabla_consenso$gen, 3),
  metodo = rep(c("Salmon + DESeq2",
                 "Salmon + edgeR",
                 "Bowtie2 + DESeq2"),
               each = nrow(tabla_consenso)),
  logFC = c(tabla_consenso$Salmon_DESeq2,
            tabla_consenso$Salmon_edgeR,
            tabla_consenso$Bowtie2_DESeq2)
)

print(datos_grafica)
# Comparo los cambios de expresión de los genes de consenso.
grafica_consenso <- ggplot(datos_grafica,
                           aes(x = gen, y = logFC, fill = metodo)) +
  geom_col(position = "dodge") +
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = c(-0.58, 0.58), linetype = "dashed") +
  labs(title = "Comparación de los genes de consenso",
       x = "Gen",
       y = "Log2 Fold Change",
       fill = "Método") +
  theme_minimal()

print(grafica_consenso)
# Guardo la gráfica con una resolución adecuada para el póster.
ggsave("results/figures/fig_consenso.png",
       plot = grafica_consenso,
       width = 8,
       height = 5,
       dpi = 300)
# Cargo el paquete para el análisis de enriquecimiento funcional.
library(gprofiler2)

# Realizo el enriquecimiento funcional de los genes de consenso.
enriquecimiento_genoma <- gost(
  query = tabla_consenso$gen,
  organism = "hsapiens",
  sources = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"),
  significant = TRUE
)

# Visualizo los resultados del enriquecimiento.
print(enriquecimiento_genoma$result)
# Selecciono las columnas de interés del enriquecimiento funcional.
columnas <- c("source", "term_id", "term_name",
              "p_value", "intersection_size")

tabla_genoma <- enriquecimiento_genoma$result[, columnas]

# Guardo los resultados.
write.csv(tabla_genoma,
          "results/deg/enriquecimiento_genoma.csv",
          row.names = FALSE)
# Defino los 37 genes de nuestro estudio como fondo de referencia.
genes_fondo <- unique(tx2gene$GENEID)

# Realizo el enriquecimiento utilizando el fondo personalizado.
enriquecimiento_custom <- gost(
  query = tabla_consenso$gen,
  organism = "hsapiens",
  sources = c("GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"),
  custom_bg = genes_fondo,
  domain_scope = "custom",
  significant = FALSE
)

# Compruebo cuántos términos son significativos.
table(enriquecimiento_custom$result$significant)
# Selecciono las columnas de interés del enriquecimiento personalizado.
tabla_custom <- enriquecimiento_custom$result[,
                                              c(columnas, "significant")]

# Ordeno los términos según su valor p ajustado.
tabla_custom <- tabla_custom[order(tabla_custom$p_value), ]

# Visualizo los primeros resultados.
head(tabla_custom, 10)

# Guardo los resultados del enriquecimiento personalizado.
write.csv(tabla_custom,
          "results/deg/enriquecimiento_custom.csv",
          row.names = FALSE)
list.files("scripts")
list.files("results/deg")
list.files("results/figures")
list.files("scripts")

# Figura del enriquecimiento (fondo = genoma) con el nombre de cada término
if (!is.null(enriquecimiento_genoma)) {
  enr <- enriquecimiento_genoma$result
  enr <- enr[order(enr$p_value), ]
  enr$termino <- make.unique(paste0(enr$term_name, " (", enr$source, ")"))
  enr$termino <- factor(enr$termino, levels = rev(enr$termino))
  p_enr <- ggplot(enr, aes(x = -log10(p_value), y = termino, size = intersection_size)) +
    geom_point(colour = "#0072B2") +
    labs(title = "Enriquecimiento funcional de los 8 genes diferenciales",
         subtitle = "g:Profiler (GO, KEGG y Reactome); fondo: genoma humano",
         x = "-log10(p ajustado)", y = NULL, size = "N.º de genes") +
    scale_size_continuous(range = c(3, 7), breaks = c(2, 3)) +
    theme_bw(base_size = 14) + theme(plot.title.position = "plot")
  ggsave("results/figures/fig_enriquecimiento.png", p_enr, width = 12, height = 5, dpi = 300)
}
