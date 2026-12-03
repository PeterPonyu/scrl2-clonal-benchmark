# Install check of URD on synthetic data (a 'Y' of 800 cells): every tutorial function the gate run uses is called
# once, with small sizes. Not the gate-1b run; no real data is read.
.libPaths(c("/home/zeyufu/Desktop/labs/active/scrl2-paper/env/bench-r/library/urd", .Library))
suppressPackageStartupMessages(library(URD))
set.seed(1)
n <- 800; g <- 300
t <- runif(n); b <- ifelse(t < 0.35, 0L, sample(1:2, n, replace = TRUE))
mu <- matrix(0.5, g, n)
mu[1:100, ] <- rep(30 * (1 - t), each = 100)
mu[101:200, ] <- rep(45 * pmax(t - 0.35, 0) * (b == 1), each = 100)
mu[201:300, ] <- rep(45 * pmax(t - 0.35, 0) * (b == 2), each = 100)
count <- matrix(rpois(g * n, mu + 0.3), g, n, dimnames = list(paste0("g", 1:g), paste0("c", 0:(n - 1))))
storage.mode(count) <- "double"
meta <- data.frame(t = t, row.names = colnames(count))
u <- createURD(count.data = count, meta = meta, min.cells = 3, min.counts = 3, min.genes = 0)
cat("createURD:", dim(u@logupx.data), "\n")
u <- calcDM(u, knn = 50)  # with fewer than 1,000 cells destiny::find_dm_k(n) returns n, which DiffusionMap rejects; the gate data (18,803 cells) gets k = 100
cat("calcDM:", dim(u@dm@eigenvectors), "\n")
root <- colnames(count)[t < 0.05]
fl <- floodPseudotime(u, root.cells = root, n = 5, minimum.cells.flooded = 2, verbose = FALSE)
u <- floodPseudotimeProcess(u, fl, floods.name = "pseudotime")
pt <- u@pseudotime[colnames(count), "pseudotime"]
cat("pseudotime NA:", sum(is.na(pt)), "\n")
tip <- ifelse(t > 0.9 & b == 1, "A", ifelse(t > 0.9 & b == 2, "B", NA)); tip[is.na(pt)] <- NA
u@group.ids[colnames(count), "tip.clusters"] <- tip
lg <- pseudotimeDetermineLogistic(u, "pseudotime", optimal.cells.forward = 20, max.cells.back = 40, do.plot = FALSE)
tm <- as.matrix(pseudotimeWeightTransitionMatrix(u, "pseudotime", logistic.params = lg))
w <- simulateRandomWalksFromTips(u, tip.group.id = "tip.clusters", root.cells = root, transition.matrix = tm,
                                 n.per.tip = 200, root.visits = 1, max.steps = 5000, verbose = FALSE)
u <- processRandomWalksFromTips(u, w, verbose = FALSE)
vf <- u@diff.data[, c("visitfreq.raw.A", "visitfreq.raw.B")]
print(summary(vf))
s <- vf[, 1] / rowSums(vf)
cat("share A, branch 1 vs 2 (late cells):", round(mean(s[b == 1 & t > 0.6], na.rm = TRUE), 3),
    round(mean(s[b == 2 & t > 0.6], na.rm = TRUE), 3), "\n")
cat("warnings:\n"); print(warnings())
