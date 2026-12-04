suppressPackageStartupMessages({ library(vegan) })
d <- readRDS(Sys.getenv("D"))
P <- d$P
M <- d$M
a <- d$a
b <- d$b
q <- d$q
C <- d$C
set.seed(1)

f <- function(Z) {
  Y <- Z[, a, drop = FALSE] - Z[, b, drop = FALSE]
  colnames(Y) <- q
  Y
}
X <- f(P)
X <- X[rowSums(is.finite(X)) == ncol(X), , drop = FALSE]
Y <- f(M)
Y <- Y[, colnames(X), drop = FALSE]

tv <- function(Z, n) {
  Z[order(apply(Z, 1, sd, na.rm = TRUE), decreasing = TRUE)[seq_len(min(n, nrow(Z)))], , drop = FALSE]
}
sdist <- function(Z) {
  n <- ncol(Z)
  R <- matrix(1, n, n, dimnames = list(colnames(Z), colnames(Z)))
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    o <- is.finite(Z[, i]) & is.finite(Z[, j])
    h <- if (sum(o) > 4) cor(rank(Z[o, i]), rank(Z[o, j])) else 0
    R[i, j] <- R[j, i] <- 1 - ifelse(is.finite(h), h, 0)
  }
  as.dist(R)
}
sp <- function(x, y) {
  o <- is.finite(x) & is.finite(y)
  n <- sum(o)
  if (n < 5) return(c(0, 1, n))
  r <- cor(rank(x[o]), rank(y[o]))
  t <- r * sqrt((n - 2) / max(1 - r^2, 1e-12))
  c(r, 2 * pt(-abs(t), n - 2), n)
}
cc <- function(U, V, n) {
  u <- sdist(U)
  v <- sdist(V)
  m <- mantel(u, v, method = "spearman", permutations = n)
  p <- protest(cmdscale(u, k = 3, eig = TRUE)$points,
               cmdscale(v, k = 3, eig = TRUE)$points,
               permutations = n, symmetric = TRUE)
  c(m$statistic, m$signif, p$t0, p$signif)
}

S <- tv(X, 1000)
T <- tv(Y, 1000)
R <- cc(S, T, 9999)
G <- data.frame(test = c("g1", "g2"), r = c(R[1], R[3]),
                p = c(R[2], R[4]), n = ncol(S), f1 = nrow(S), f2 = nrow(T))

E <- do.call(rbind, lapply(seq_len(nrow(C)), function(i) {
  z <- t(vapply(seq_len(nrow(T)), function(j) sp(C[i, ], T[j, ]), numeric(3)))
  data.frame(pair = i, feature = rownames(T), rho = z[, 1], p = z[, 2], n = z[, 3])
}))
E$adj <- p.adjust(E$p, "BH")
H <- do.call(rbind, lapply(seq_len(nrow(C)), function(i) {
  z <- E[E$pair == i, ]
  data.frame(pair = i, n = nrow(z), hit = sum(z$adj < .05),
             peak = max(abs(z$rho)), floor = min(z$adj))
}))

J <- do.call(rbind, lapply(q, function(i) {
  o <- setdiff(q, i)
  z <- cc(tv(X[, o, drop = FALSE], 1000), tv(T[, o, drop = FALSE], 1000), 1999)
  data.frame(omit = i, r1 = z[1], p1 = z[2], r2 = z[3], p2 = z[4])
}))

V <- do.call(rbind, lapply(c(500, 2000), function(n) {
  z <- cc(tv(X, n), T, 9999)
  data.frame(f1 = min(n, nrow(X)), r1 = z[1], p1 = z[2], r2 = z[3], p2 = z[4])
}))

list(G = G, E = E, H = H, J = J, V = V)
