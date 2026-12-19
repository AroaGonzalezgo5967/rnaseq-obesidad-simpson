# 08_figuras.R - Figuras principales: PCA, volcano, heatmaps, tabla de expresión y MA-plot
# Entrada: results/deg/dds.rds, results/deg/deseq2_obeso2_vs_obeso1.csv
# Salida: results/figures/fig_pca.png, fig_volcano.png, fig_heatmap_deg.png,
#         fig_heatmap_todos.png, fig_tabla_expresion.png, fig_MA.png
# Uso: Rscript scripts/08_figuras.R (desde la carpeta del repo)

suppressPackageStartupMessages({
  library(DESeq2); library(ggplot2); library(ggrepel); library(pheatmap); library(EnhancedVolcano)
})

col_grupo <- c(Obeso1 = "#E69F00", Obeso2 = "#56B4E9")
col_sexo  <- c(Hombre = "#7F7F7F", Mujer = "#CC79A7")

dds   <- readRDS("results/deg/dds.rds")
tabla <- read.csv("results/deg/deseq2_obeso2_vs_obeso1.csv")
meta  <- as.data.frame(colData(dds))
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)

# Expresión en log2(conteos normalizados + 1). vst() no sirve con solo 37 genes
nt   <- normTransform(dds)
expr <- assay(nt)

anot     <- data.frame(Grupo = meta$condition, Sexo = meta$sexo, row.names = rownames(meta))
anot_col <- list(Grupo = col_grupo, Sexo = col_sexo)
sig      <- tabla$gen[tabla$significativo]
genes_hm <- if (length(sig) >= 2) sig else rownames(expr)

# 1. PCA de las muestras
pca <- plotPCA(nt, intgroup = "condition", returnData = TRUE)
pv  <- round(100 * attr(pca, "percentVar"))
p1 <- ggplot(pca, aes(PC1, PC2, colour = condition, label = name)) +
  geom_point(size = 5) +
  geom_text_repel(size = 5, show.legend = FALSE) +
  scale_colour_manual(values = col_grupo) +
  labs(title = "Análisis de componentes principales",
       x = paste0("PC1 (", pv[1], " % de la varianza)"),
       y = paste0("PC2 (", pv[2], " % de la varianza)"), colour = "Grupo") +
  theme_bw(base_size = 16)
ggsave("results/figures/fig_pca.png", p1, width = 8, height = 6.5, dpi = 300)

# 2. Volcano plot
vol <- tabla
rownames(vol) <- vol$gen
vol$padj[is.na(vol$padj)] <- 1
p2 <- EnhancedVolcano(vol, lab = vol$gen, x = "log2FoldChange", y = "padj",
                      pCutoff = 0.05, FCcutoff = 0.58,
                      title = "Obeso2 frente a Obeso1", subtitle = "DESeq2 (conteos por gen de Salmon)",
                      xlab = "log2 fold change (Obeso2 / Obeso1)", ylab = "-log10(p ajustado)",
                      legendLabels = c("Sin cambio", "Solo log2FC", "Solo p ajustado", "p ajustado y log2FC"),
                      caption = paste0("Umbrales: p ajustado < 0,05 y |log2FC| > 0,58. Genes analizados: ", nrow(vol)),
                      labSize = 5, drawConnectors = TRUE)
ggsave("results/figures/fig_volcano.png", p2, width = 9, height = 8, dpi = 300)

# 3. Heatmap de los genes diferenciales (z-score por gen)
m <- expr[genes_hm, , drop = FALSE]
m <- m[apply(m, 1, sd) > 0, , drop = FALSE]  # scale = "row" falla con genes sin variación
pheatmap(m, scale = "row", annotation_col = anot, annotation_colors = anot_col,
         main = "Genes diferenciales: expresión relativa (z-score)", fontsize = 14,
         cellwidth = 50, filename = "results/figures/fig_heatmap_deg.png", width = 11, height = 7)

# 4. Heatmap con los 37 genes
m_all <- expr[apply(expr, 1, sd) > 0, , drop = FALSE]
pheatmap(m_all, scale = "none", annotation_col = anot, annotation_colors = anot_col,
         main = "Todos los genes: log2(conteos normalizados + 1)", fontsize = 12, fontsize_row = 9,
         cellwidth = 50, filename = "results/figures/fig_heatmap_todos.png", width = 8, height = 10)

# 5. Tabla de expresión por persona y gen (conteos normalizados dentro de cada celda)
norm <- counts(dds, normalized = TRUE)[genes_hm, , drop = FALSE]
pheatmap(log2(norm + 1), cluster_cols = FALSE,
         display_numbers = matrix(sprintf("%.0f", norm), nrow = nrow(norm)),
         number_color = "black", fontsize_number = 12,
         color = colorRampPalette(c("white", "#2166AC"))(50),
         annotation_col = anot, annotation_colors = anot_col,
         main = "Expresión por persona y gen (conteos normalizados)", fontsize = 14,
         cellwidth = 50, filename = "results/figures/fig_tabla_expresion.png", width = 11, height = 7)

# 6. MA-plot (sirve para comprobar que la normalización es correcta)
res <- results(dds, contrast = c("condition", "Obeso2", "Obeso1"))
png("results/figures/fig_MA.png", width = 2400, height = 2000, res = 300)
plotMA(res, alpha = 0.05, main = "MA-plot: Obeso2 frente a Obeso1",
       xlab = "Media de conteos normalizados")
dev.off()
