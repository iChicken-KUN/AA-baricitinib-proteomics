C <- C[order(C$id), ]
y <- 100 * C$red / C$base
k <- C$flag == 1
y <- y[!k]

P <- log2(pmax(P, 0) + 1)
P <- P[rowSums(is.finite(P)) >= 0.7 * ncol(P), , drop = FALSE]
b <- paste0(pre[1], C$id[!k])
a <- paste0(pre[2], C$id[!k])
m <- b %in% colnames(P) & a %in% colnames(P)
X <- P[, b[m], drop = FALSE]
D <- P[, a[m], drop = FALSE] - X
y <- y[m]
g <- factor(C$grp[!k][m])

sp <- function(X, y) {
  Xr <- t(apply(X, 1, rank))
  yr <- rank(y)
  Xc <- sweep(Xr, 1, rowMeans(Xr), "-")
  yc <- yr - mean(yr)
  den <- sqrt(rowSums(Xc^2) * sum(yc^2))
  den[!is.finite(den) | den == 0] <- NA
  r <- as.vector(Xc %*% yc) / den
  t <- r * sqrt((length(y) - 2) / pmax(1 - r^2, 1e-12))
  p <- 2 * pt(-abs(t), length(y) - 2)
  r[!is.finite(r)] <- 0
  p[!is.finite(p)] <- 1
  list(r = r, p = p)
}

rb <- sp(X, y)
rd <- sp(D, y)
A <- data.frame(id = rownames(P),
                gene = ann$gene[match(rownames(P), ann$id)],
                rho = rb$r, P = rb$p, BH = p.adjust(rb$p, "BH"),
                rho_d = rd$r, P_d = rd$p, BH_d = p.adjust(rd$p, "BH"))
write.csv(A[A$id %in% primary, ], "S6A.csv", row.names = FALSE)
write.csv(A, "S2_full.csv", row.names = FALSE)

L <- sapply(seq_along(y), function(j) sp(X[, -j, drop = FALSE], y[-j])$r)
B <- data.frame(id = rownames(P), gene = A$gene, rho = rb$r,
                lo = apply(L, 1, min), md = apply(L, 1, median),
                hi = apply(L, 1, max),
                flips = rowSums(sign(L) != sign(rb$r)))
write.csv(B[B$id %in% primary, ], "S6C.csv", row.names = FALSE)

fc <- rowMeans(X[, g == levels(g)[2], drop = FALSE], na.rm = TRUE) -
      rowMeans(X[, g == levels(g)[1], drop = FALSE], na.rm = TRUE)
h <- match(ann$gene[ann$flag == 1], A$gene)
G <- data.frame(protein = ann$gene[ann$flag == 1],
                binary_log2FC = fc[h], continuous_rho = A$rho[h],
                continuous_BH = A$BH[h],
                concordant = sign(fc[h]) == sign(A$rho[h]))
write.csv(G, "S6B.csv", row.names = FALSE)
write.csv(data.frame(rho = cor(fc, rb$r, method = "spearman", use = "complete.obs")),
          "S6B_global.csv", row.names = FALSE)
