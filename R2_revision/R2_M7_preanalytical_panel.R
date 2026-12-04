d <- readRDS(Sys.getenv("D"))
M <- d$M
K <- d$K
b <- d$b
q <- d$q
k <- d$k

h <- lapply(k, function(z) which(K == z))
A <- do.call(rbind, lapply(seq_along(k), function(j)
  if (length(h[[j]])) colMeans(M[h[[j]], , drop = FALSE]) else NULL))
rownames(A) <- k[lengths(h) > 0]

Z <- t(scale(t(A[, b, drop = FALSE])))
s <- colMeans(Z, na.rm = TRUE)
u <- unique(q)

auc <- function(x, y) {
  o <- outer(x, y, "-")
  mean(o > 0) + 0.5 * mean(o == 0)
}
w <- function(x, y) suppressWarnings(wilcox.test(x, y, exact = FALSE))$p.value

T <- do.call(rbind, lapply(rownames(Z), function(z) {
  x <- Z[z, q == u[1]]
  y <- Z[z, q == u[2]]
  data.frame(Marker = z, MeanDiff_RminusNR = mean(x) - mean(y),
             P = w(x, y), AUC = auc(x, y))
}))
T$P_BH <- p.adjust(T$P, "BH")

S <- data.frame(n_1 = sum(q == u[1]), n_2 = sum(q == u[2]),
                Mean_1 = mean(s[q == u[1]]), Mean_2 = mean(s[q == u[2]]),
                MeanDiff = mean(s[q == u[1]]) - mean(s[q == u[2]]),
                P = w(s[q == u[1]], s[q == u[2]]),
                AUC = auc(s[q == u[1]], s[q == u[2]]))

viz <- function() {
  o <- order(q)
  cl <- colorRampPalette(c("#053061", "#2166AC", "#D1E5F0", "#F7F7F7",
                           "#FDDBC7", "#EF8A62", "#67001F"))(64)
  layout(matrix(c(1, 2, 3), nrow = 1), widths = c(2.2, 0.2, 1))
  par(mar = c(5, 4, 2, 0))
  image(t(Z[rev(seq_len(nrow(Z))), o, drop = FALSE]), col = cl,
        zlim = c(-2, 2), axes = FALSE)
  axis(2, at = seq(0, 1, length.out = nrow(Z)), labels = rev(rownames(Z)),
       las = 1, tick = FALSE)
  par(mar = c(5, 0, 2, 2))
  image(matrix(seq_len(64), nrow = 1), col = cl, axes = FALSE)
  axis(4, at = c(0, 0.5, 1), labels = c("-2", "0", "+2"), las = 1, tick = FALSE)
  par(mar = c(5, 4, 2, 0))
  boxplot(s ~ factor(q, levels = u), col = c("#F2A29A", "#9CD3E4"),
          ylab = "mean z")
  abline(h = 0, lty = 2)
  text(1.5, max(s) * 0.95, sprintf("P = %.2f", S$P))
}

list(per_marker = T, score = S, plot = viz)
