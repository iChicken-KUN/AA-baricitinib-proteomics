suppressPackageStartupMessages({library(WGCNA); library(ggplot2)})

d <- readRDS(Sys.getenv("D"))
A <- d$A
B <- d$B
p <- d$p
q <- d$q
s <- d$s
u <- d$u
J <- d$J

X <- t(as.matrix(A))
rownames(X) <- colnames(A)
X <- X[, colMeans(is.na(X)) < q]
X <- apply(X, 2, function(z) { z[is.na(z)] <- median(z, na.rm = TRUE); z })
v <- apply(X, 2, var)
X <- X[, v > quantile(v, .5)]
Y <- as.matrix(B[match(rownames(X), rownames(B)), , drop = FALSE])

g <- blockwiseModules(X, power = p, TOMType = "signed", corType = "bicor",
                      minModuleSize = s, mergeCutHeight = u,
                      numericLabels = TRUE, saveTOMs = FALSE, verbose = 0)
M <- orderMEs(g$MEs)
C <- cor(M, Y, use = "p")
P <- corPvalueStudent(C, nrow(X))
Q <- p.adjust(as.vector(P), "BH")

L <- lapply(seq_len(nrow(J)), function(h) {
  i <- J[h, 1]
  j <- J[h, 2]
  x <- M[, i]
  y <- Y[, j]
  f <- suppressWarnings(cor(x, y, use = "p"))
  n0 <- sum(!is.na(x) & !is.na(y))
  z <- vapply(seq_along(x), function(w)
    suppressWarnings(cor(x[-w], y[-w], use = "p")), numeric(1))
  zz <- atanh(z)
  se <- 1 / sqrt(n0 - 4)
  data.frame(pair = h, omitted = rownames(M), rho = z,
             p = vapply(z, function(r) corPvalueStudent(r, n0 - 1), numeric(1)),
             lo = tanh(zz - 1.96 * se), hi = tanh(zz + 1.96 * se),
             full = f, p_full = corPvalueStudent(f, n0),
             flips = sign(z) != sign(f), stringsAsFactors = FALSE)
})
T <- do.call(rbind, L)

viz <- function(T) {
  ggplot(T, aes(y = omitted)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = .28, colour = "steelblue") +
    geom_point(aes(x = rho), size = 1.7, colour = "steelblue") +
    facet_wrap(~pair, scales = "free_x", ncol = 1) +
    labs(x = NULL, y = NULL) + theme_minimal(base_size = 9)
}

list(net = g, eig = M, cor = C, p = P, q = Q, tab = T, plot = viz(T))
