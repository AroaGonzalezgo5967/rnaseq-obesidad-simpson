# 09_consenso.R - Valida los genes diferenciales con edgeR (Salmon) y DESeq2 (Bowtie2)
# Entrada: results/salmon/<muestra>/quant.sf, data/reference/Transcrito_a_Gen.tsv,
#          data/metadata/samples.tsv, results/counts/bowtie2_conteos_gen.csv,
#          results/deg/deseq2_obeso2_vs_obeso1.csv
# Salida: results/deg/edger_obeso2_vs_obeso1.csv, results/deg/deseq2_bowtie2_obeso2_vs_obeso1.csv,
#         results/deg/consenso_metodos.csv, results/figures/fig_consenso_metodos.png
# Uso: Rscript scripts/09_consenso.R (desde la carpeta del repo)

suppressPackageStartupMessages({
  library(tximport); library(edgeR); library(DESeq2); library(ggplot2)
})

umbral_padj <- 0.05
umbral_lfc  <- 1

meta <- read.delim("data/metadata/samples.tsv")
rownames(meta) <- meta$sample
meta$condition <- factor(meta$condition, levels = c("Obeso1", "Obeso2"))
tx2gene <- read.delim("data/reference/Transcrito_a_Gen.tsv", header = FALSE,
                      col.names = c("TXNAME", "GENEID"))
files <- file.path("results/salmon", meta$sample, "quant.sf")
names(files) <- meta$sample

# A) edgeR con los conteos de Salmon, escalados por longitud (lo que recomienda tximport para edgeR)
txi_ls <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM")
y <- DGEList(counts = round(txi_ls$counts), group = meta$condition)
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
diseno <- model.matrix(~ condition, data = meta)
y <- estimateDisp(y, diseno)
fit <- glmQLFit(y, diseno)
qlf <- glmQLFTest(fit, coef = 2)
edger <- as.data.frame(topTags(qlf, n = Inf))
edger$gen <- rownames(edger)
write.csv(edger, "results/deg/edger_obeso2_vs_obeso1.csv", row.names = FALSE)

# B) DESeq2 con los conteos de Bowtie2
cb <- as.matrix(read.csv("results/counts/bowtie2_conteos_gen.csv", row.names = 1,
                         check.names = FALSE))[, meta$sample]
ddsb <- DESeqDataSetFromMatrix(round(cb), colData = meta, design = ~ condition)
ddsb <- ddsb[rowSums(counts(ddsb)) >= 10, ]
ddsb <- tryCatch(DESeq(ddsb), error = function(e) {
  message("DESeq() falló: ", conditionMessage(e), " -> dispersiones gen a gen")
  ddsb <- estimateSizeFactors(ddsb)
  ddsb <- estimateDispersionsGeneEst(ddsb)
  dispersions(ddsb) <- mcols(ddsb)$dispGeneEst
  nbinomWaldTest(ddsb)
})
resb <- as.data.frame(results(ddsb, contrast = c("condition", "Obeso2", "Obeso1")))
resb$gen <- rownames(resb)
write.csv(resb, "results/deg/deseq2_bowtie2_obeso2_vs_obeso1.csv", row.names = FALSE)

# C) Tabla de consenso entre los tres análisis
es_sig <- function(lfc, p) !is.na(p) & p < umbral_padj & abs(lfc) > umbral_lfc
d1 <- read.csv("results/deg/deseq2_obeso2_vs_obeso1.csv")
cons <- data.frame(gen = d1$gen,
                   lfc_DESeq2_Salmon = d1$log2FoldChange,
                   sig_DESeq2_Salmon = d1$significativo)
i <- match(cons$gen, edger$gen)
cons$lfc_edgeR_Salmon <- edger$logFC[i]
cons$sig_edgeR_Salmon <- es_sig(cons$lfc_edgeR_Salmon, edger$FDR[i])
j <- match(cons$gen, resb$gen)
cons$lfc_DESeq2_Bowtie2 <- resb$log2FoldChange[j]
cons$sig_DESeq2_Bowtie2 <- es_sig(cons$lfc_DESeq2_Bowtie2, resb$padj[j])
cons$n_metodos <- cons$sig_DESeq2_Salmon + cons$sig_edgeR_Salmon + cons$sig_DESeq2_Bowtie2
cons <- cons[order(-cons$n_metodos, -abs(cons$lfc_DESeq2_Salmon)), ]
write.csv(cons, "results/deg/consenso_metodos.csv", row.names = FALSE)
print(cons[cons$n_metodos > 0, c("gen", "lfc_DESeq2_Salmon", "n_metodos")], row.names = FALSE)

# D) Figura: log2FC de cada gen diferencial según los tres análisis
fig <- cons[cons$n_metodos > 0, ]
largo <- data.frame(
  gen    = rep(fig$gen, 3),
  metodo = rep(c("DESeq2 (Salmon)", "edgeR (Salmon)", "DESeq2 (Bowtie2)"), each = nrow(fig)),
  lfc    = c(fig$lfc_DESeq2_Salmon, fig$lfc_edgeR_Salmon, fig$lfc_DESeq2_Bowtie2))
largo$gen <- factor(largo$gen, levels = fig$gen[order(fig$lfc_DESeq2_Salmon)])
p <- ggplot(largo, aes(x = lfc, y = gen, fill = metodo)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_vline(xintercept = 0, colour = "grey30") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c("DESeq2 (Salmon)" = "#0072B2", "edgeR (Salmon)" = "#009E73",
                               "DESeq2 (Bowtie2)" = "#D55E00")) +
  labs(title = "Genes diferenciales según tres análisis",
       subtitle = "Positivo: mayor en Obeso2. Negativo: mayor en Obeso1",
       x = "log2 fold change (Obeso2 / Obeso1)", y = NULL, fill = "Análisis") +
  theme_bw(base_size = 16) + theme(legend.position = "bottom")
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/fig_consenso_metodos.png", p, width = 9, height = 7, dpi = 300)
