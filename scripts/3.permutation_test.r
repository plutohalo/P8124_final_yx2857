# Final Project
# yx2857

# Permutation test for the hypothesis: do the asthma and control networks differ?
# Labels are shuffled within families because siblings are not independent

library(pcalg)
library(parallel)

B <- 2000
cores <- detectCores() - 1

dat <- readRDS("data/processed/clk1.rds")
d <- dat$samples
X <- dat$X
genes <- colnames(X)
asthma <- d$disease == "asthma"
upper <- upper.tri(diag(ncol(X)))

skeleton <- function(a) a != 0 | t(a) != 0

# networks from PC and GES with two settings each
learn <- function(x) {
  n <- nrow(x)
  run_pc <- function(alpha) {
    fit <- pc(list(C = cor(x), n = n), gaussCItest, alpha = alpha, labels = genes, skel.method = "stable")
    skeleton(as(fit@graph, "matrix"))
  }
  run_ges <- function(k) {
    fit <- ges(new("GaussL0penObsScore", x, lambda = k * log(n) / 2))
    skeleton(as(fit$essgraph, "matrix"))
  }
  list("PC, alpha 0.05" = run_pc(0.05), "PC, alpha 0.01" = run_pc(0.01),
    "GES, BIC" = run_ges(1), "GES, 2 x BIC" = run_ges(2))
}

# Fisher z of the partial correlations with CLK1
clk1_z <- function(x) atanh(-cov2cor(solve(cor(x)))[1, -1])

# n_diff: edges in only one group
# edge_gap: total edges, asthma minus control
# clk1_gap: CLK1 neighbors, asthma minus control
get_stats <- function(x, lab) {
  a <- learn(x[lab, ])
  b <- learn(x[!lab, ])
  net <- c()
  for (m in names(a)) {
    net[paste0(m, "|n_diff")] <- sum(a[[m]][upper] != b[[m]][upper])
    net[paste0(m, "|edge_gap")] <- sum(a[[m]][upper]) - sum(b[[m]][upper])
    net[paste0(m, "|clk1_gap")] <- sum(a[[m]][1, ]) - sum(b[[m]][1, ])
  }
  list(net = net, clk1 = clk1_z(x[lab, ]) - clk1_z(x[!lab, ]))
}

shuffle <- function(lab, family) {
  as.logical(ave(lab, family, FUN = function(v) v[sample.int(length(v))]))
}

run_test <- function(x, i) {
  x <- x[i, ]
  lab <- asthma[i]
  family <- d$family_id[i]
  # standardize within each group before mixing the labels
  x[lab, ] <- scale(x[lab, ])
  x[!lab, ] <- scale(x[!lab, ])
  set.seed(8124)
  labels <- lapply(1:B, function(b) shuffle(lab, family))
  null <- mclapply(labels, function(l) get_stats(x, l), mc.cores = cores)
  list(obs = get_stats(x, lab), net = t(sapply(null, function(s) s$net)), clk1 = t(sapply(null, function(s) s$clk1)))
}

# remove linear effects of sex and age
adjusted <- residuals(lm(X ~ asthma + d$sex + d$age))

# one child with asthma and one without from each mixed family
fam <- intersect(d$family_id[asthma], d$family_id[!asthma])
pick <- function(i) {
  i <- i[order(d$indiv_id[i])]
  i[match(fam, d$family_id[i])]
}
pairs <- c(pick(which(asthma)), pick(which(!asthma)))

res <- list(
  "All children" = run_test(X, 1:nrow(X)),
  "Sex and age adjusted" = run_test(adjusted, 1:nrow(X)),
  "One pair per family" = run_test(X, pairs)
)

# p-values
p_upper <- function(obs, null) (1 + sum(null >= obs)) / (1 + B)
p_two <- function(obs, null) min(1, 2 * min(p_upper(obs, null), p_upper(-obs, -null)))

tests <- NULL
clk1 <- NULL
for (v in names(res)) {
  r <- res[[v]]
  for (s in names(r$obs$net)) {
    obs <- r$obs$net[[s]]
    null <- r$net[, s]
    stat <- sub(".*\\|", "", s)
    p <- if (stat == "n_diff") p_upper(obs, null) else p_two(obs, null)
    tests <- rbind(tests, data.frame(data = v, method = sub("\\|.*", "", s), statistic = stat,
      observed = obs, null_mean = mean(null), p = p))
  }
  # adjust for 22 genes with the largest difference in each shuffle
  biggest <- apply(abs(r$clk1), 1, max)
  for (g in genes[-1]) {
    obs <- r$obs$clk1[[g]]
    clk1 <- rbind(clk1, data.frame(data = v, gene = g, diff_z = obs,
      p = p_upper(abs(obs), abs(r$clk1[, g])), p_adj = p_upper(abs(obs), biggest)))
  }
}
print(tests)

write.csv(tests, "results/clk1/permutation_tests.csv", row.names = FALSE)
write.csv(clk1, "results/clk1/permutation_clk1.csv", row.names = FALSE)
saveRDS(res[["All children"]], "results/clk1/permutation_null.rds")
