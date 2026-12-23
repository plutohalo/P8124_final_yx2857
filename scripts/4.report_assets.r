# Final Project
# yx2857

# Make the tables, figures and numbers for report

library(knitr)

dat <- readRDS("data/processed/clk1.rds")
d <- dat$samples
net <- read.csv("results/clk1/network_summary.csv")
edges <- read.csv("results/clk1/clk1_edges.csv")
tests <- read.csv("results/clk1/permutation_tests.csv")
clk1 <- read.csv("results/clk1/permutation_clk1.csv")
null <- readRDS("results/clk1/permutation_null.rds")

dir.create("report/figs", showWarnings = FALSE, recursive = TRUE)
dir.create("report/tables", showWarnings = FALSE)

format_p <- function(p) ifelse(p < 0.001, "$<$0.001", ifelse(p < 0.01, sprintf("%.4f", p), sprintf("%.3f", p)))
format_r <- function(x) sub("-", "$-$", sprintf("%.2f", x))

save_table <- function(x, file, align, header = "") {
  k <- kable(x, format = "latex", booktabs = TRUE, escape = FALSE, row.names = FALSE, align = align, linesep = "")
  k <- sub("\\toprule", paste0("\\toprule\n", header), k, fixed = TRUE)
  writeLines(k, paste0("report/tables/", file))
}

# sample table
describe <- function(g) {
  i <- d$disease == g
  c(sum(i), length(unique(d$family_id[i])), sprintf("%.1f (%.1f)", mean(d$age[i]), sd(d$age[i])),
    sprintf("%d (%.0f\\%%)", sum(d$sex[i] == "female"), 100 * mean(d$sex[i] == "female")))
}
t1 <- data.frame(c("Children", "Families", "Age in years, mean (SD)", "Female, $n$ (\\%)"), describe("asthma"), describe("normal"))
names(t1) <- c(" ", "Asthma", "Control")
save_table(t1, "sample.tex", "lrr")

# edge counts
t2 <- net
t2$Sample <- c("All children", "", "99 sibling pairs", "", "Expression filter", "")
names(t2) <- c("Sample", "Method", "Asthma", "Control", "Shared", "Asthma only", "Control only", "Asthma", "Control")
save_table(t2, "edges.tex", "llrrrrrrr",
           "& & \\multicolumn{5}{c}{Edges} & \\multicolumn{2}{c}{CLK1 neighbors} \\\\ \\cmidrule(lr){3-7} \\cmidrule(lr){8-9}")

# permutation tests
methods <- c("PC, alpha 0.05", "PC, alpha 0.01", "GES, BIC", "GES, 2 x BIC")
labels <- c("PC, $\\alpha=0.05$", "PC, $\\alpha=0.01$", "GES, BIC", "GES, $2\\times$BIC")
get_test <- function(stat, data = "All children") {
  r <- tests[tests$data == data & tests$statistic == stat, ]
  r[match(methods, r$method), ]
}
three_cols <- function(stat) {
  r <- get_test(stat)
  data.frame(r$observed, sprintf("%.1f", r$null_mean), format_p(r$p))
}
t3 <- data.frame(labels, three_cols("n_diff"), three_cols("edge_gap"), three_cols("clk1_gap"))
names(t3) <- c("Method", rep(c("Obs.", "Null", "$p$"), 3))
save_table(t3, "tests.tex", "lrrrrrrrrr",
           paste("& \\multicolumn{3}{c}{Edges in one group only} & \\multicolumn{3}{c}{Edge count difference}",
                 "& \\multicolumn{3}{c}{CLK1 degree difference} \\\\ \\cmidrule(lr){2-4} \\cmidrule(lr){5-7} \\cmidrule(lr){8-10}"))

# sensitivity analyses
versions <- unique(tests$data)
t4 <- data.frame(versions, t(sapply(versions, function(v) format_p(get_test("n_diff", v)$p))))
names(t4) <- c("Data", labels)
save_table(t4, "robust.tex", "lrrrr")

# CLK1 edges found by PC
main <- clk1[clk1$data == "All children", ]
t5 <- merge(edges[edges$PC != "Neither", ], main, by.x = "Gene", by.y = "gene")
t5 <- t5[order(t5$p), ]
t5 <- data.frame(paste0("\\textit{", t5$Gene, "}"), t5$PC, t5$GES, format_r(t5$Asthma), format_r(t5$Control), format_p(t5$p), format_p(t5$p_adj))
names(t5) <- c("Gene", "PC", "GES", "Asthma", "Control", "$p$", "Adj. $p$")
save_table(t5, "clk1.tex", "lllrrrr",
           "& \\multicolumn{2}{c}{Edge found in} & \\multicolumn{2}{c}{Partial correlation} & & \\\\ \\cmidrule(lr){2-3} \\cmidrule(lr){4-5}")

# figures
file.copy("results/clk1/networks.pdf", "report/figs/networks.pdf", overwrite = TRUE)


plot_null <- function(method, title, width) {
  x <- null$net[, paste0(method, "|n_diff")]
  obs <- null$obs$net[[paste0(method, "|n_diff")]]
  hist(x, breaks = seq(min(x) - 0.5, max(x) + width, by = width), col = "lightskyblue3", border = "white",
       main = title, xlab = "Edges found in only one group", ylab = "Shuffles", xlim = range(x, obs))
  abline(v = obs, col = "chocolate3", lwd = 2)
  mtext(paste("observed", obs), at = obs, cex = 0.7, col = "chocolate3")
}
pdf("report/figs/null.pdf", width = 6.5, height = 2.5)
par(mfrow = c(1, 2), mar = c(3.6, 3.6, 1.8, 0.6), mgp = c(2.2, 0.6, 0), las = 1, cex = 0.8)
plot_null("PC, alpha 0.05", "PC", 1)
plot_null("GES, BIC", "GES", 3)
dev.off()

# numbers used in the text
diff_all <- get_test("n_diff")
diff_pairs <- get_test("n_diff", "One pair per family")
gap <- get_test("edge_gap")
rgs1 <- edges[edges$Gene == "RGS1", ]
dnajb4 <- edges[edges$Gene == "DNAJB4", ]
numbers <- c(
  nTotal = nrow(d),
  nAsthma = sum(d$disease == "asthma"),
  nControl = sum(d$disease == "normal"),
  nFamilies = length(unique(d$family_id)),
  nPairs = length(intersect(d$family_id[d$disease == "asthma"], d$family_id[d$disease == "normal"])),
  ageMin = min(d$age),
  ageMax = max(d$age),
  nAdult = sum(d$age > 18),
  nGenes = ncol(dat$X),
  nCandidates = ncol(dat$X) - 1,
  nPublished = nrow(dat$qc),
  nGenesAll = format(dat$n_genes, big.mark = "{,}"),
  nPossible = choose(ncol(dat$X), 2),
  nPerm = format(nrow(null$net), big.mark = "{,}"),
  pcA = net$Asthma[1],
  pcC = net$Control[1],
  gesA = net$Asthma[2],
  gesC = net$Control[2],
  pcDiff = diff_all$observed[1],
  pcDiffNull = sprintf("%.1f", diff_all$null_mean[1]),
  pcP = format_p(diff_all$p[1]),
  pcStrictP = format_p(diff_all$p[2]),
  gesDiff = diff_all$observed[3],
  gesDiffNull = sprintf("%.1f", diff_all$null_mean[3]),
  gesP = format_p(diff_all$p[3]),
  gesStrictP = format_p(diff_all$p[4]),
  pcGap = gap$observed[1],
  pcGapNull = sprintf("%.1f", gap$null_mean[1]),
  pcPairP = format_p(diff_pairs$p[1]),
  gesPairP = format_p(diff_pairs$p[3]),
  rgsA = format_r(rgs1$Asthma),
  rgsC = format_r(rgs1$Control),
  rgsP = format_p(main$p[main$gene == "RGS1"]),
  rgsAdjP = format_p(main$p_adj[main$gene == "RGS1"]),
  dnaA = format_r(dnajb4$Asthma),
  dnaC = format_r(dnajb4$Control),
  clkMinAdjP = format_p(min(main$p_adj))
)
writeLines(paste0("\\newcommand{\\", names(numbers), "}{", numbers, "}"), "report/numbers.tex")
