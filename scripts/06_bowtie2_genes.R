# 06_bowtie2_genes.R - Suma por gen los conteos de Bowtie2 y los compara con Salmon
# Entrada: results/bowtie2/<muestra>.idxstats.tsv, data/reference/Transcrito_a_Gen.tsv,
#          data/metadata/samples.tsv, results/counts/salmon_conteos_gen.csv
# Salida: results/counts/bowtie2_conteos_gen.csv, results/figures/fig_salmon_vs_bowtie2.png
# Uso: Rscript scripts/06_bowtie2_genes.R (desde la carpeta del repo)

suppressPackageStartupMessages(library(ggplot2))

meta <- read.delim("data/metadata/samples.tsv")
tx2gene <- read.delim("data/reference/Transcrito_a_Gen.tsv", header = FALSE,
                      col.names = c("TXNAME", "GENEID"))

# Lecturas por tránscrito (idxstats) sumadas por gen
leer_gen <- function(m) {
  x <- read.delim(file.path("results/bowtie2", paste0(m, ".idxstats.tsv")), header = FALSE,
                  col.names = c("TXNAME", "longitud", "mapeadas", "no_mapeadas"))
  x <- x[x$TXNAME != "*", ]
  gen <- tx2gene$GENEID[match(x$TXNAME, tx2gene$TXNAME)]
  tapply(x$mapeadas, gen, sum)
}
conteos <- sapply(meta$sample, leer_gen)
dir.create("results/counts", showWarnings = FALSE, recursive = TRUE)
write.csv(conteos, "results/counts/bowtie2_conteos_gen.csv")
cat("Genes:", nrow(conteos), "| Muestras:", ncol(conteos), "\n")

# Comparación con Salmon, gen a gen y muestra a muestra
salmon <- as.matrix(read.csv("results/counts/salmon_conteos_gen.csv", row.names = 1, check.names = FALSE))
genes <- intersect(rownames(conteos), rownames(salmon))
df <- data.frame(Salmon  = as.vector(salmon[genes, meta$sample]),
                 Bowtie2 = as.vector(conteos[genes, meta$sample]),
                 Muestra = rep(meta$sample, each = length(genes)))
r <- cor(log2(df$Salmon + 1), log2(df$Bowtie2 + 1))
cat("Correlación de Pearson (log2):", round(r, 3), "\n")

p <- ggplot(df, aes(log2(Salmon + 1), log2(Bowtie2 + 1), colour = Muestra)) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  geom_point(size = 2.5, alpha = 0.8) +
  labs(title = "Conteos por gen: Salmon frente a Bowtie2",
       subtitle = sprintf("37 genes × 5 muestras; correlación de Pearson (log2) = %.3f", r),
       x = "log2(conteos Salmon + 1)", y = "log2(conteos Bowtie2 + 1)") +
  theme_bw(base_size = 16)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/fig_salmon_vs_bowtie2.png", p, width = 8, height = 6.5, dpi = 300)
