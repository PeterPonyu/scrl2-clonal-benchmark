# Cost of one step of URD's simulateRandomWalk (the same three expressions) on a dense 18,803 x 18,803 matrix with
# ~100 non-zero entries per row, as the tutorial's as.matrix(biased transition matrix). Synthetic numbers only.
set.seed(1); n <- 18803L; k <- 100L
nm <- paste0("c", 0:(n - 1))
tm <- matrix(0, n, n, dimnames = list(nm, nm))
for (i in seq_len(n)) tm[i, sample.int(n, k)] <- runif(k)
end.cells <- nm[1:1700]
cur <- nm[n]; steps <- 2000L
t0 <- proc.time()[["elapsed"]]
for (s in seq_len(steps)) {
  cur <- sample(rownames(tm), size = 1, prob = tm[cur, ])
  hit <- cur %in% end.cells
}
dt <- (proc.time()[["elapsed"]] - t0) / steps
cat(sprintf("one walk step: %.3f ms\n", 1000 * dt))
cat(sprintf("50,000 walks x 20 steps: %.1f min\n", 50000 * 20 * dt / 60))
