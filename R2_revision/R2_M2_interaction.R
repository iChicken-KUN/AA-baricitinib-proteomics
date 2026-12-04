suppressMessages(library(limma))

X <- E[, meta$sid]
G <- relevel(factor(meta$grp), ref = "NR")
T <- relevel(factor(meta$vis), ref = "B")
b <- meta$pid
d <- model.matrix(~ G * T)
c <- duplicateCorrelation(X, d, block = b)
f <- eBayes(lmFit(X, d, block = b, correlation = c$consensus))
k <- grep(":", colnames(f$coefficients), value = TRUE)[1]
tt <- topTable(f, coef = k, number = Inf, sort.by = "none", confint = TRUE)

r <- data.frame(
  Protein_ID = rownames(tt),
  Gene = ann$gene[match(rownames(tt), ann$id)],
  Interaction_logFC = tt$logFC,
  CI_lo = tt$CI.L,
  CI_hi = tt$CI.R,
  t = tt$t,
  Nominal_P = tt$P.Value,
  `Adjusted P (BH-FDR)` = p.adjust(tt$P.Value, "BH"),
  check.names = FALSE)
r <- r[order(r$Nominal_P), ]
r <- cbind(Rank = seq_len(nrow(r)), r)
write.csv(head(r, 500), "out_top.csv", row.names = FALSE)
write.csv(r, "out_full.csv", row.names = FALSE)
