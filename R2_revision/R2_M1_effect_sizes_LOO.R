suppressPackageStartupMessages({
  library(impute)
  library(limma)
})

d <- readRDS(Sys.getenv("D"))
M <- d$M
K <- d$K
q <- d$q
b <- d$b
u <- d$u
V <- d$V
W <- d$W

fit <- function(A, s) {
  X <- model.matrix(~ 0 + factor(s, levels = c("NR", "R")))
  colnames(X) <- c("NR", "R")
  z <- eBayes(contrasts.fit(lmFit(A, X), makeContrasts(RminusNR = R - NR, levels = X)))
  list(fc = as.numeric(z$coefficients[, 1]), p = as.numeric(z$p.value[, 1]))
}

md <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  s <- sqrt(var(x) / length(x) + var(y) / length(y))
  v <- mean(x) - mean(y)
  f <- s^4 / ((var(x) / length(x))^2 / (length(x) - 1) + (var(y) / length(y))^2 / (length(y) - 1))
  c(v, v - qt(.975, f) * s, v + qt(.975, f) * s, 2 * pt(-abs(v / s), f))
}

hg <- function(x, y) {
  x <- x[is.finite(x)]
  y <- y[is.finite(y)]
  a <- length(x)
  c0 <- length(y)
  s <- sqrt(((a - 1) * var(x) + (c0 - 1) * var(y)) / (a + c0 - 2))
  z <- (1 - 3 / (4 * (a + c0) - 9)) * (mean(x) - mean(y)) / s
  e <- sqrt((a + c0) / (a * c0) + z^2 / (2 * (a + c0 - 2)))
  c(z, z - 1.96 * e, z + 1.96 * e)
}

auc <- function(x, y) {
  o <- outer(x[is.finite(x)], y[is.finite(y)], "-")
  mean(o > 0) + .5 * mean(o == 0)
}

wz <- function(x, y) {
  suppressWarnings(wilcox.test(x[is.finite(x)], y[is.finite(y)], exact = TRUE)$p.value)
}

ok <- rowSums(is.finite(M[, u$a, drop = FALSE])) >= .7 * length(u$a) &
      rowSums(is.finite(M[, u$c, drop = FALSE])) >= .7 * length(u$c)
M <- M[ok, , drop = FALSE]
K <- K[ok]

set.seed(1)
Y <- log2(impute.knn(M, k = 5, rowmax = .8, colmax = .8)$data + 1)
Z <- log2(M + 1)
B <- Y[, b, drop = FALSE]
a0 <- fit(B, q)
L <- lapply(seq_along(b), function(i) fit(B[, -i, drop = FALSE], q[-i]))
FC <- do.call(cbind, lapply(L, `[[`, "fc"))
PV <- do.call(cbind, lapply(L, `[[`, "p"))

S <- data.frame(id = rownames(Y), gene = K, fc = a0$fc, p = a0$p,
                bh = p.adjust(a0$p, "BH"),
                lo = apply(FC, 1, min), mid = apply(FC, 1, median), hi = apply(FC, 1, max),
                pmax = apply(PV, 1, max), n = rowSums(PV > .05),
                flips = rowSums(sign(FC) != sign(a0$fc)))

sel <- function(k, A) apply(A[K == k, , drop = FALSE], 2, function(z) mean(z, na.rm = TRUE))
allp <- vapply(seq_len(nrow(Z)), function(i) wz(Z[i, u$a], Z[i, u$c]), numeric(1))
bh0 <- p.adjust(allp, "BH")

Tb <- do.call(rbind, lapply(d$k, function(k) {
  x <- sel(k, Z)[u$a]
  y <- sel(k, Z)[u$c]
  m <- md(x, y)
  h <- hg(x, y)
  data.frame(gene = k, n1 = sum(is.finite(x)), n2 = sum(is.finite(y)),
             diff = m[1], lo = m[2], hi = m[3], p = m[4],
             g = h[1], g_lo = h[2], g_hi = h[3], pw = wz(x, y),
             auc = auc(x, y), bh_all = bh0[which(K == k)[1]])
}))
Tb$bh_two <- p.adjust(Tb$pw, "BH")

Ae <- do.call(rbind, lapply(d$k, function(k) {
  x <- V[[k]][V$g == "R"]
  y <- V[[k]][V$g == "NR"]
  m <- md(x, y)
  h <- hg(x, y)
  z <- lm(reformulate(c("g", "s"), response = k), data = V)
  ci <- confint(z)["gR", ]
  data.frame(gene = k, diff = m[1], lo = m[2], hi = m[3],
             g = h[1], g_lo = h[2], g_hi = h[3], pw = wz(x, y),
             beta = coef(z)["gR"], b_lo = ci[1], b_hi = ci[2],
             p_adj = summary(z)$coefficients["gR", 4])
}))
Ae$bh <- p.adjust(Ae$pw, "BH")

pfit <- function(z) {
  f <- lm(y ~ g + s, data = z)
  cc <- confint(f)["gR", ]
  c(unname(coef(f)["gR"]), unname(cc[1]), unname(cc[2]),
    unname(summary(f)$coefficients["gR", 4]))
}
ids <- sort(unique(W$id))
Q <- do.call(rbind, lapply(split(W, W$set), function(z) {
  f0 <- pfit(z)
  R <- t(vapply(ids, function(i) pfit(z[z$id != i, ]), numeric(4)))
  data.frame(set = z$set[1], beta = f0[1], lo = f0[2], hi = f0[3], p = f0[4],
             b_min = min(R[, 1]), b_max = max(R[, 1]), p_max = max(R[, 4]),
             flips = sum(sign(R[, 1]) != sign(f0[1])))
}))
Q$bh <- p.adjust(Q$p, "BH")

list(S = S, T = Tb, A = Ae, Q = Q, FC = FC, PV = PV)
