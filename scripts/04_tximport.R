# 04_tximport.R - Suma la cuantificación de Salmon por gen con tximport
# Entrada: results/salmon/<muestra>/quant.sf, data/reference/Transcrito_a_Gen.tsv,
#          data/metadata/samples.tsv
# Salida:  results/counts/txi_salmon.rds (objeto para DESeq2),
#          results/counts/salmon_conteos_gen.csv y results/counts/salmon_TPM_gen.csv
# Uso:     Rscript scripts/04_tximport.R (desde la carpeta del repo)
suppressPackageStartupMessages(library(tximport))

meta <- read.delim("data/metadata/samples.tsv")
tx2gene <- read.delim("data/reference/Transcrito_a_Gen.tsv", header = FALSE,
                      col.names = c("TXNAME", "GENEID"))

files <- file.path("results/salmon", meta$sample, "quant.sf")
names(files) <- meta$sample
stopifnot(all(file.exists(files)))

# La línea clave: con tx2gene, tximport suma los tránscritos de cada gen
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)

dir.create("results/counts", showWarnings = FALSE, recursive = TRUE)
saveRDS(txi, "results/counts/txi_salmon.rds")
write.csv(round(txi$counts), "results/counts/salmon_conteos_gen.csv")
write.csv(round(txi$abundance, 2), "results/counts/salmon_TPM_gen.csv")

cat("Genes:", nrow(txi$counts), "| Muestras:", ncol(txi$counts), "\n")
print(round(colSums(txi$counts)))
