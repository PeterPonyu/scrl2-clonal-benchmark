# Gate 1b, STEMNET: check of the runner's output handling on 300 synthetic cells (not the gate-1b run; no real data).
# Synthetic smoke test of the runner's post-processing (not the gate-1b run; no real data).
.libPaths(c("/home/zeyufu/Desktop/labs/active/scrl2-paper/env/bench-r/library/stemnet", .Library))
suppressPackageStartupMessages(library(STEMNET))
set.seed(1); n <- 300; g <- 20
data <- matrix(rnorm(n * g), n, g, dimnames = list(as.character(0:(n-1)), paste0("g", 1:g)))
pop <- rep(NA_character_, n); pop[1:60] <- "Reprogrammed"; pop[61:100] <- "Failed"
data[1:60, 1] <- data[1:60, 1] + 3
res <- runSTEMNET(data, pop)
post <- res@posteriors; FATES <- c("Reprogrammed", "Failed")
shares <- data.frame(cell = 0:(n-1), Reprogrammed = post[, "Reprogrammed"], Failed = post[, "Failed"])
cv <- res@cvfit
print(dim(post)); print(colnames(post)); print(range(rowSums(shares[, FATES])))
print(sprintf("alpha 0.1 (default); lambda.1se %.6g (lambda.min %.6g); cv.glmnet path of %d lambdas, its default folds", cv$lambda.1se, cv$lambda.min, length(cv$lambda)))
print(sprintf("genes with a non-zero coefficient (%s): %s", paste(names(coef(res)), collapse = " / "), paste(sapply(coef(res), function(v) sum(!names(v) %in% c("", "(Intercept)"))), collapse = " / ")))
