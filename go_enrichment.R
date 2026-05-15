library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)

input_path <- "NRF1_genes.txt"

symbol_list <- readLines(input_path)
symbol_list <- symbol_list[!is.na(symbol_list) & symbol_list != ""]

cat("Genes imported:", length(symbol_list), "\n")

mapped_data <- bitr(
  symbol_list,
  fromType = "SYMBOL",
  toType   = "ENTREZID",
  OrgDb    = org.Hs.eg.db
)

cat("Mapped entries:", nrow(mapped_data), "\n")

go_analysis <- enrichGO(
  gene          = mapped_data$ENTREZID,
  OrgDb         = org.Hs.eg.db,
  ont           = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.05,
  readable      = TRUE
)

go_table <- as.data.frame(go_analysis)

cat("GO terms identified:", nrow(go_table), "\n")

csv_output <- "go_results.csv"

write.csv(go_table, csv_output, row.names = FALSE)

cat("Output written:", csv_output, "\n")

png(
  filename = "go_dotplot.png",
  width    = 1400,
  height   = 900,
  res      = 130
)

print(
  dotplot(
    go_analysis,
    showCategory = 20,
    title = "GO Biological Process — NRF1 Target Genes"
  )
)

dev.off()

cat("Output written: go_dotplot.png\n")

png(
  filename = "go_barplot.png",
  width    = 1400,
  height   = 900,
  res      = 130
)

print(
  barplot(
    go_analysis,
    showCategory = 20,
    title = "GO Enrichment — NRF1 Target Genes"
  )
)

dev.off()

cat("Output written: go_barplot.png\n")

png(
  filename = "go_cnetplot.png",
  width    = 1600,
  height   = 1200,
  res      = 130
)

print(
  cnetplot(
    go_analysis,
    showCategory = 10
  )
)

dev.off()

cat("Output written: go_cnetplot.png\n")

cat("\nProcess completed successfully!\n")