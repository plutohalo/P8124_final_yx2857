# Final Project
# yx2857

# Subset the data
# Keep CLK1 and its neighbors from Figure 3 of Wang et al. (2016)

wang <- readRDS("data/processed/wang_processed.rds")
expr <- wang$expr
d <- wang$pheno

# rename CENPJ to CPAP in order to map, per https://www.genecards.org/card/CPAP

panel <- c("CLK1", "TNF", "PPP2R3C", "LOC100507237", "DNAJB9", "KLHL15", "DNAJB4",
  "FAM76B", "ZNF263", "SNHG12", "GEMIN7", "TOE1", "MICA", "GPR132", "RNF146",
  "POLQ", "IER2", "RGS1", "CCL3L3", "LOC100506168", "EGR1", "ZNF721", "MIR21",
  "PIAS1", "MSL2", "TMEM243", "CPAP")

# Wang et al. removed genes below the 40th percentile of the mean or SD
gene_mean <- colMeans(expr)
gene_sd <- apply(expr, 2, sd)
cutoff <- c(mean = unname(quantile(gene_mean, 0.4)), sd = unname(quantile(gene_sd, 0.4)))

qc <- data.frame(
  gene = panel,
  probes = as.vector(wang$n_probes[panel]),
  mean = gene_mean[match(panel, colnames(expr))],
  sd = gene_sd[match(panel, colnames(expr))]
)
qc$pass <- qc$mean >= cutoff["mean"] & qc$sd >= cutoff["sd"]
print(qc, row.names = FALSE)

# genes that could be matched
X <- expr[, panel[panel %in% colnames(expr)]]
dim(X)

saveRDS(list(samples = d, X = X, qc = qc, cutoff = cutoff, n_genes = ncol(expr)), "data/processed/clk1.rds")
write.csv(qc, "data/processed/clk1_gene_qc.csv", row.names = FALSE)
