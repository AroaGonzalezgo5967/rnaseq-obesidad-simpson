# 07_deseq2.R - Expresión diferencial Obeso2 frente a Obeso1 con DESeq2
# Entrada: results/counts/txi_salmon.rds, data/metadata/samples.tsv
# Salida: results/deg/deseq2_obeso2_vs_obeso1.csv, results/deg/conteos_normalizados.csv,
#         results/deg/dds.rds
# Uso: Rscript scripts/07_deseq2.R (desde la carpeta del repo)

suppressPackageStartupMessages(library(DESeq2))

umbral_padj <- 0.05
umbral_lfc  <- 0.58

meta <- read.delim("data/metadata/samples.tsv")
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = c("Obeso1", "Obeso2"))  # Obeso1 = referencia

txi <- readRDS("results/counts/txi_salmon.rds")
stopifnot(identical(colnames(txi$counts), rownames(meta)))

# El sexo no entra en el diseño: coincide al 100 % con el grupo
# Conteos por gen sin corrección por longitud de isoformas: esa longitud variaba mucho entre muestras y añadía ruido
dds <- DESeqDataSetFromMatrix(countData = round(txi$counts), colData = meta, design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]

# Con datos simulados casi sin variabilidad entre réplicas, DESeq() puede fallar al ajustar
# la dispersión. En ese caso se usan las dispersiones gen a gen, como recomienda DESeq2.
dds <- tryCatch(DESeq(dds), error = function(e) {
  message("DESeq() falló: ", conditionMessage(e))
  message("Se usan las dispersiones estimadas gen a gen")
  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersionsGeneEst(dds)
  dispersions(dds) <- mcols(dds)$dispGeneEst
  nbinomWaldTest(dds)
})

res <- results(dds, contrast = c("condition", "Obeso2", "Obeso1"))
tabla <- as.data.frame(res)
tabla$gen <- rownames(tabla)
tabla$significativo <- !is.na(tabla$padj) & tabla$padj < umbral_padj &
  abs(tabla$log2FoldChange) > umbral_lfc
tabla$sentido <- ifelse(!tabla$significativo, "Sin cambio",
                        ifelse(tabla$log2FoldChange > 0, "Mayor en Obeso2", "Mayor en Obeso1"))
tabla <- tabla[order(tabla$padj, -abs(tabla$log2FoldChange)),
               c("gen", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj", "significativo", "sentido")]

dir.create("results/deg", showWarnings = FALSE, recursive = TRUE)
write.csv(tabla, "results/deg/deseq2_obeso2_vs_obeso1.csv", row.names = FALSE)
write.csv(round(counts(dds, normalized = TRUE), 1), "results/deg/conteos_normalizados.csv")
saveRDS(dds, "results/deg/dds.rds")

cat("Genes analizados:", nrow(tabla), "| Genes diferenciales:", sum(tabla$significativo), "\n")
print(tabla[tabla$significativo, c("gen", "log2FoldChange", "padj", "sentido")], row.names = FALSE)
