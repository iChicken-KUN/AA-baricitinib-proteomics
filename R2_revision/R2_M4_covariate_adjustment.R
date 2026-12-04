d <- readRDS(Sys.getenv("D"))
M <- d$M
K <- d$K
h <- rowSums(is.finite(M[, d$u1, drop = FALSE])) >= .7 * length(d$u1) &
     rowSums(is.finite(M[, d$u2, drop = FALSE])) >= .7 * length(d$u2)
M <- M[h, , drop = FALSE]
K <- K[h]
Y <- log2(pmax(M[, d$b, drop = FALSE], 0) + 1)
D <- data.frame(g = factor(d$g, levels = c("N", "R")), z = d$z, v = d$v, a = d$a)

f <- function(y, rhs) {
  m <- lm(as.formula(paste("y ~", rhs)), data = cbind(data.frame(y = y), D))
  s <- summary(m)$coefficients["gR", ]
  q <- confint(m)["gR", ]
  c(b = unname(s[1]), lo = unname(q[1]), hi = unname(q[2]),
    p = unname(s[4]), n = nobs(m))
}

A <- t(vapply(seq_len(nrow(Y)), function(i) f(Y[i, ], "g"), numeric(5)))
B <- t(vapply(seq_len(nrow(Y)), function(i) f(Y[i, ], "g + z"), numeric(5)))
cu <- A[, 1]
ca <- B[, 1]
fu <- p.adjust(A[, 4], "BH")
fa <- p.adjust(B[, 4], "BH")
L <- log2(1.5)
su <- A[, 4] < .05 & abs(cu) >= L
sa <- B[, 4] < .05 & abs(ca) >= L
st <- ifelse(su & sa, 1, ifelse(su, 2, ifelse(sa, 3, 4)))

S <- data.frame(id = rownames(Y), gene = K,
                fc0 = cu, P0 = A[, 4], BH0 = fu,
                fc1 = ca, P1 = B[, 4], BH1 = fa,
                s0 = su, s1 = sa, status = st,
                same = sign(cu) == sign(ca))
S <- S[order(S$P1), ]

pick <- function(x) {
  j <- which(K == x)
  if (!length(j)) return(NULL)
  if (length(j) == 1) Y[j, ] else colMeans(Y[j, , drop = FALSE])
}

rhs <- c("g", "g + z", "g + z + v", "g + z + v + a")
T <- do.call(rbind, lapply(d$t, function(x) {
  y <- pick(x)
  E <- t(vapply(rhs, function(r) f(y, r), numeric(5)))
  data.frame(key = x, model = seq_along(rhs), E)
}))

write.csv(S, Sys.getenv("O1"), row.names = FALSE)
write.csv(T, Sys.getenv("O2"), row.names = FALSE)
