# Final Project
# yx2857

# Read and clean the asthma data (E-MTAB-1425)

setwd("~/Desktop/yx2857/P8124_graphical/final/final")

library(AnnotationDbi)
library(hgu133plus2.db)

# sample information
sdrf <- read.delim("data/wang_data/E-MTAB-1425.sdrf.txt", check.names = FALSE)
pheno <- data.frame(
  sample_id = as.character(sdrf[["Source Name"]]),
  family_id = as.character(sdrf[["Comment [FamilyID]"]]),
  indiv_id = sdrf[["Comment [IndividualID]"]],
  sex = sdrf[["Characteristics[sex]"]],
  age = as.numeric(sdrf[["Characteristics[age]"]]),
  disease = sdrf[["Characteristics[disease]"]]
)

# expression data: first line has the sample IDs, second line is a label
file <- "data/wang_data/Normalized_expression.txt"
ids <- scan(file, what = "", sep = "\t", nlines = 1)[-1]
expr <- read.delim(file, skip = 2, header = FALSE, row.names = 1)
colnames(expr) <- ids
expr <- as.matrix(expr)

# remove control probes and children with unknown asthma status
expr <- expr[!grepl("^AFFX", rownames(expr)), ]
pheno <- pheno[pheno$disease %in% c("asthma", "normal"), ]
expr <- expr[, pheno$sample_id]

# correlation of each array with the median profile
pheno$qc_cor <- as.numeric(cor(expr, apply(expr, 1, median)))
table(pheno$disease, pheno$qc_cor < 0.85)

# match probes to genes and keep probes with one gene using the hgu133plus2.db annotation package
map <- AnnotationDbi::select(hgu133plus2.db, keys = rownames(expr), columns = "SYMBOL", keytype = "PROBEID")
map <- unique(na.omit(map))
map <- map[!map$PROBEID %in% map$PROBEID[duplicated(map$PROBEID)], ]

# average the probes of each gene
n_probes <- table(map$SYMBOL)
gene <- rowsum(expr[map$PROBEID, ], map$SYMBOL)
gene <- gene / as.vector(n_probes[rownames(gene)])
expr <- t(gene)

# dim(expr)
# table(pheno$disease, pheno$sex)

saveRDS(list(expr = expr, pheno = pheno, n_probes = n_probes), "data/processed/wang_processed.rds")
write.csv(pheno, "data/processed/wang_pheno.csv", row.names = FALSE)
