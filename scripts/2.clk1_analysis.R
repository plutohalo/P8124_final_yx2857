# Final Project
# yx2857
# run the analysis

knitr::opts_knit$set(root.dir = "..")

library(pcalg)
library(knitr)
opts_chunk$set(message = FALSE, fig.width = 10, fig.height = 5.2, dpi = 150, out.width = "100%", comment = NA)

dir.create("results/clk1", showWarnings = FALSE, recursive = TRUE)
dat <- readRDS("data/processed/clk1.rds")
d <- dat$samples
X <- dat$X

groups <- list(Asthma = which(d$disease == "asthma"), Control = which(d$disease == "normal"))
describe <- function(i) {
  data.frame(
    N = length(i),
    Families = length(unique(d$family_id[i])),
    Age = sprintf("%.1f (%.1f)", mean(d$age[i]), sd(d$age[i])),
    Female = sprintf("%d (%.1f%%)", sum(d$sex[i] == "female"), 100 * mean(d$sex[i] == "female"))
  )
}
kable(do.call(rbind, lapply(groups, describe)), caption = "Age in years, mean (SD).")

qc <- dat$qc
kable(qc[is.na(qc$pass) | !qc$pass, ], digits = 3, row.names = FALSE, caption = "Unmapped genes and genes below either cutoff.")

# learn one network with PC and one with GES
fit <- function(x) {
  n <- nrow(x)
  pc_fit <- pc(list(C = cor(x), n = n), gaussCItest, alpha = 0.05, labels = colnames(x), skel.method = "stable")
  ges_fit <- ges(new("GaussL0penObsScore", x, lambda = log(n) / 2))
  a <- as(pc_fit@graph, "matrix")
  b <- as(ges_fit$essgraph, "matrix")
  dimnames(b) <- dimnames(a)
  list(PC = a, GES = b)
}

# edges without direction
skeleton <- function(a) a != 0 | t(a) != 0
count <- function(a) sum(a[upper.tri(a)])

compare <- function(fits) {
  out <- NULL
  for (m in c("PC", "GES")) {
    a <- skeleton(fits$Asthma[[m]])
    b <- skeleton(fits$Control[[m]])
    out <- rbind(out, data.frame(Method = m, Asthma = count(a), Control = count(b), Shared = count(a & b),
                                 Asthma_only = count(a & !b), Control_only = count(b & !a), CLK1_A = sum(a["CLK1", ]), CLK1_C = sum(b["CLK1", ])))
  }
  out
}

full <- lapply(groups, function(i) fit(X[i, ]))
kable(compare(full), caption = "Edge counts and CLK1 degree in asthma (A) and controls (C).")

graphs <- list("PC / asthma" = full$Asthma$PC, "PC / control" = full$Control$PC,
               "GES / asthma" = full$Asthma$GES, "GES / control" = full$Control$GES)

# same gene positions in every panel
all_edges <- Reduce("|", lapply(graphs, skeleton))
set.seed(123)
xy <- igraph::layout_with_fr(igraph::graph_from_adjacency_matrix(1 * all_edges, mode = "undirected"), niter = 2000)

draw <- function(a, title) {
  both <- a & t(a)
  a[lower.tri(a) & both] <- 0 # draw undirected edges once
  g <- igraph::graph_from_adjacency_matrix(1 * a, mode = "directed")
  e <- igraph::as_edgelist(g, names = FALSE)
  hub <- colnames(a) == "CLK1"
  plot(g, layout = xy, main = title, margin = 0.09,
       vertex.shape = "rectangle", vertex.size = 4.1 * nchar(colnames(a)) + 7, vertex.size2 = 14,
       vertex.color = ifelse(hub, 	"burlywood2", "azure2"), vertex.frame.color = NA,
       vertex.label.color = "darkslategray", vertex.label.cex = 0.82,
       edge.arrow.mode = ifelse(both[e], 0, 2), edge.arrow.size = 0.36, edge.width = 1.4, edge.curved = FALSE,
       edge.color = ifelse(hub[e[, 1]] | hub[e[, 2]], 	"chocolate3", "lightskyblue4" ))
}
draw_all <- function() {
  par(mfrow = c(2, 2), mar = c(0.2, 0.2, 2, 0.2))
  for (i in names(graphs)) draw(graphs[[i]], i)
}
draw_all()

pdf("results/clk1/networks.pdf", width = 10, height = 10)
draw_all()
invisible(dev.off())

# partial correlation of CLK1 (first column) with each gene given the others
pcor <- function(i) -cov2cor(solve(cor(X[i, ])))["CLK1", -1]

edge_group <- function(fits, m) {
  a <- skeleton(fits$Asthma[[m]])["CLK1", -1]
  b <- skeleton(fits$Control[[m]])["CLK1", -1]
  ifelse(a & b, "Both", ifelse(a, "Asthma", ifelse(b, "Control", "Neither")))
}

tab <- data.frame(Gene = colnames(X)[-1], PC = edge_group(full, "PC"), GES = edge_group(full, "GES"),
                  Asthma = pcor(groups$Asthma), Control = pcor(groups$Control))
tab$Difference <- tab$Asthma - tab$Control
tab <- tab[order(-abs(tab$Difference)), ]
kable(tab[tab$PC != "Neither" | tab$GES != "Neither", ], digits = 3, row.names = FALSE,
      caption = "CLK1 adjacencies and partial correlations. Difference is asthma minus control.")
write.csv(tab, "results/clk1/clk1_edges.csv", row.names = FALSE)

# one child with asthma and one without from each mixed family
fam <- intersect(d$family_id[groups$Asthma], d$family_id[groups$Control])
pairs <- lapply(groups, function(i) {
  i <- i[order(d$indiv_id[i])]
  i[match(fam, d$family_id[i])]
})
matched <- lapply(pairs, function(i) fit(X[i, ]))

# drop genes with low mean or SD
keep <- qc$gene[which(qc$pass)]
filtered <- lapply(groups, function(i) fit(X[i, keep]))

results <- rbind(
  data.frame(Sample = "Full", compare(full)),
  data.frame(Sample = paste(length(fam), "pairs"), compare(matched)),
  data.frame(Sample = "QC filter", compare(filtered))
)
kable(results, row.names = FALSE)
write.csv(results, "results/clk1/network_summary.csv", row.names = FALSE)

calls <- function(fits) {
  a <- edge_group(fits, "PC")
  b <- edge_group(fits, "GES")
  ifelse(a == b, a, "Disagree")
}
agreement <- cbind(Full = calls(full), Paired = calls(matched))
agreement <- cbind(agreement, QC = calls(filtered)[rownames(agreement)])
write.csv(agreement, "results/clk1/clk1_agreement.csv")
kable(agreement[agreement[, "Full"] %in% c("Asthma", "Control", "Both"), ],
      caption = "Edges selected by both methods with the same group pattern in the full sample.")
