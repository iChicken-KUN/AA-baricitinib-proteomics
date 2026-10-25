
library(tidyverse)
library(ggrepel)
out_png <- "Figure1A_volcano_RA_vs_RB.png"
genes_to_label <- c("IGF1","IGFBP5","BDNF","SPON1","CIRBP","CFHR1",
                    "APOA4","LIPC","S100A9","DEFA3","PRTN3","BPI","FCGR3A")
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins.xlsx"))
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, x)
  x2 <- gsub(",", "", as.character(x2))
  x2 <- gsub("\\s+", "", x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
df <- df %>%
  mutate(
    Fold_Change_raw = Fold_Change,
    P_value_raw = P_value,
    Fold_Change = clean_num(Fold_Change),
    P_value = clean_num(P_value)
  )
bad_fc <- df %>% filter(is.na(Fold_Change) & !is.na(Fold_Change_raw))
bad_p  <- df %>% filter(is.na(P_value) & !is.na(P_value_raw))
if(nrow(bad_fc)>0){
  message("Note: Fold_Change could not be converted to numeric for these rows; check raw content (Fold_Change_raw column)::")
  print(bad_fc %>% select(Protein_ID, Gene_Name, Fold_Change_raw) %>% head(50))
}
if(nrow(bad_p)>0){
  message("Note: P_value could not be converted to numeric for these rows; check raw content (P_value_raw column)::")
  print(bad_p %>% select(Protein_ID, Gene_Name, P_value_raw) %>% head(50))
}
df <- df %>%
  mutate(
    log2FC = ifelse(is.na(Fold_Change) | Fold_Change <= 0, NA, log2(Fold_Change)),
    negLog10P = ifelse(is.na(P_value) | P_value <= 0, NA, -log10(P_value))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
df <- df %>%
  mutate(
    sig = case_when(
      !is.na(Fold_Change) & Fold_Change >= fc_up_thresh & !is.na(P_value) & P_value < p_thresh  ~ "Up",
      !is.na(Fold_Change) & Fold_Change <= fc_down_thresh & !is.na(P_value) & P_value < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = Gene_Name %in% genes_to_label
  )
plot_df <- df %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.8) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.4) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.4) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.5, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(data = filter(plot_df, is_label),
                  aes(label = Gene_Name),
                  size = 3.5,
                  box.padding = 0.3,
                  point.padding = 0.4,
                  segment.size = 0.35,
                  max.overlaps = 100) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot: R-A vs R-B (Responder, post vs pre)",
    subtitle = paste0("Significance thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, "; Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    panel.grid.minor = element_blank()
  )
n_up <- sum(df$sig=="Up", na.rm=TRUE)
n_down <- sum(df$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)+0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)-0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 8, height = 6, dpi = 600)
p
out_png <- "Figure1B_volcano_metab_RA_vs_RB.png"
dfm <- read_excel(file.path(INPUT_DIR, "Diff_Metabolites.xlsx"))
label_names <- c("Decanoyl-L-carnitine",
"Hexanoyl-L-carnitine",
"Octanoylcarnitine",
"6-Methyl-5-hepten-2-one",
"Tetramethylammonium cation", "Cytidine")
find_col <- function(possible_names, df){
  found <- intersect(possible_names, colnames(df))
  if(length(found)==0) return(NA_character_)
  return(found[1])
}
fc_col <- find_col(c("Fold Change","Fold_Change","FoldChange","Fold Change (R-A/R-B)","FoldChange(R-A/R-B)"), dfm)
p_col  <- find_col(c("Pvalue","P_value","P-value","Pvalue","P-value (R-A vs R-B)"), dfm)
name_col <- find_col(c("Metabolite Name","Metabolite_Name","MetaboliteName","Metabolite","Name"), dfm)
if(is.na(fc_col) | is.na(p_col) | is.na(name_col)){
  stop("Required columns not found; ensure header includes 'Fold Change', Pvalue, Metabolite Name  etc. Current header:
\n", paste(colnames(dfm), collapse = ", "))
}
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, as.character(x))
  x2 <- gsub(",", "", x2)
  x2 <- gsub("\\s+", " ", x2)
  x2 <- trimws(x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
dfm <- dfm %>%
  mutate(
    MetName = as.character(!!sym(name_col)),
    FoldChange = clean_num(!!sym(fc_col)),
    Pvalue = clean_num(!!sym(p_col))
  )
dfm <- dfm %>%
  mutate(
    FoldChange_correct = 1 / FoldChange
  )
dfm <- dfm %>%
  mutate(FoldChange = FoldChange_correct) %>%
  select(-FoldChange_correct)
dfm <- dfm %>%
  mutate(
    log2FC = ifelse(is.na(FoldChange) | FoldChange <= 0, NA, log2(FoldChange)),
    negLog10P = ifelse(is.na(Pvalue) | Pvalue <= 0, NA, -log10(Pvalue))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
dfm <- dfm %>%
  mutate(MetName_trim = trimws(MetName))
label_names_trim <- trimws(label_names)
found_labels <- intersect(label_names_trim, unique(dfm$MetName_trim))
not_found_labels <- setdiff(label_names_trim, found_labels)
if(length(not_found_labels)>0){
  message("Note: metabolites to annotate were not found (check naming/whitespace/special characters):")
  message(paste(not_found_labels, collapse = "\n"))
}
dfm <- dfm %>%
  mutate(
    sig = case_when(
      !is.na(FoldChange) & FoldChange >= fc_up_thresh & !is.na(Pvalue) & Pvalue < p_thresh  ~ "Up",
      !is.na(FoldChange) & FoldChange <= fc_down_thresh & !is.na(Pvalue) & Pvalue < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = MetName_trim %in% label_names_trim,
    label_text = ifelse(is_label, MetName_trim, NA_character_)
  )
plot_df <- dfm %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.6) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.35) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.35) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.6, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(data = filter(plot_df, is_label),
                  aes(label = label_text),
                  size = 3.0,
                  box.padding = 0.3,
                  point.padding = 0.4,
                  segment.size = 0.35,
                  max.overlaps = 200) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot (Metabolites): R-A vs R-B (Responder)",
    subtitle = paste0("Thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, "; Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )
n_up <- sum(dfm$sig=="Up", na.rm=TRUE)
n_down <- sum(dfm$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)+0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)-0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 8, height = 6, dpi = 600)
p
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(magrittr)
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins_heatmap.xlsx"))
out_png <- "Figure1C_heatmap_ordered_modules.png"
pre_pattern  <- "B-R"
post_pattern <- "A-R"
modules <- list(
  "ECM_remodeling" = c("MGP","LTBP2","ELN","PCOLCE2","BMP1"),
  "Growth_factor"   = c("IGF1","IGF2","IGFBP4","IGFBP5","IGFBP6", "BDNF"),
  "Cold_shock"      = c("RBM3","CIRBP","YBX3","SUMO2"),
  "Inflammation_Neutrophil" = c("S100A9","DEFA3","PRTN3","BPI","FCGR3A"),
  "Innate_IFN"      = c("TRIM34","DAP","MASP2","C1QTNF3","CFHR1",
                        "XIAP","CBLB","ARRB2","TAX1BP1","STRADA"),
  "Metabolic_lipid" = c("LIPC","APOA4","PON3","ADH1A","PLA1A"),
  "Cytoskeleton_Adhesion" = c("DST","NF2","FHL1","CSRP1"),
  "RNA_protein_processing" = c("PCNP","PDAP1","TMEM263","FKBP3","EIF4A3","MINPP1","DNAJC5","TMX4"),
  "Apolipoprotein_lipid_transport" = c("APOA4","PON3","LIPC")
)
row_order <- unlist(modules, use.names = FALSE)
row_order <- unique(row_order)
all_cols <- colnames(df)
pre_cols  <- grep(pre_pattern, all_cols, value = TRUE)
post_cols <- grep(post_pattern, all_cols, value = TRUE)
if(length(pre_cols)==0 && length(post_cols)==0){
  stop("Could not identify any sample columns. Check whether sample names contain ''", pre_pattern, "' or '", post_pattern, "'。Example column names in current data frame:\n",
       paste(head(all_cols,50), collapse = ", "))
}
sample_cols <- c(pre_cols, post_cols)
message("Pre (before-treatment) columns found: ", length(pre_cols), "; Post (after-treatment) columns: ", length(post_cols))
if(!"Gene_Name" %in% colnames(df)){
  stop("Data frame has no 'Gene_Name'  column; please check your data header.")
}
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows)>0){
  message("Note: the following proteins were not found (check naming/case/aliases):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows)==0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
scale_rows <- function(m){
  t( scale( t(m), center = TRUE, scale = TRUE ) )
}
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod)==0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
if(!requireNamespace("RColorBrewer", quietly = TRUE)) install.packages("RColorBrewer")
library(RColorBrewer)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
if(length(base_pal) < nmods){
  pal_use <- colorRampPalette(base_pal)(nmods)
} else {
  pal_use <- base_pal[1:nmods]
}
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
post_cols_raw <- grep("^\\s*A[-_ ]R[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
if(length(pre_cols_raw)==0)  pre_cols_raw  <- grep("B-R", all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep("A-R", all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0) return(NA_integer_)
    return(as.integer(m))
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
if(!all(is.na(pre_idx))){
  pre_ordered <- pre_cols_raw[order(pre_idx, na.last = TRUE)]
} else {
  pre_ordered <- pre_cols_raw
}
if(!all(is.na(post_idx))){
  post_ordered <- post_cols_raw[order(post_idx, na.last = TRUE)]
} else {
  post_ordered <- post_cols_raw
}
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected)>0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Before", "After")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Before", "After")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Before = "#6BAED6", After = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Before and After Treatment)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "z-score", legend_height = unit(4, "cm"))
)
png(out_png, width = 2200, height = 1600, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
out_png <- "Figure1C_heatmap_winsor_zscore.png"
pre_pattern  <- "B-R"
post_pattern <- "A-R"
p_lower <- 0.05
p_upper <- 0.95
modules <- list(
  "ECM_remodeling" = c("MGP","LTBP2","ELN","PCOLCE2","BMP1"),
  "Growth_factor"   = c("IGF1","IGF2","IGFBP5","BDNF"),
  "Cold_shock"      = c("RBM3","CIRBP","YBX3","SUMO2"),
  "Inflammation_Neutrophil" = c("S100A9","DEFA3","PRTN3","BPI","FCGR3A"),
  "Innate_IFN"      = c("TRIM34","DAP","MASP2","C1QTNF3","CFHR1",
                        "XIAP","CBLB","ARRB2","TAX1BP1","STRADA"),
  "Metabolic_lipid" = c("LIPC","APOA4","PON3","ADH1A","PLA1A","DEGS1","PEMT","LPGAT1","SQOR","VAT1"),
  "Cytoskeleton_Adhesion" = c("DST","NF2","FHL1","CSRP1","MYO5B","MYO1F","TES"),
  "RNA_protein_processing" = c("PCNP","PDAP1","TMEM263","FKBP3","EIF4A3","MINPP1","DNAJC5","TMX4"),
  "Apolipoprotein_lipid_transport" = c("APOA4","PON3","LIPC")
)
row_order <- unique(unlist(modules, use.names = FALSE))
if(!exists("df")) stop("Data frame 'df' not found. Load data into 'df' first, including Gene_Name and sample columns.")
if(!"Gene_Name" %in% colnames(df)) stop("df must contain 'Gene_Name'  column.")
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
post_cols_raw <- grep("^\\s*A[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
if(length(pre_cols_raw)==0) pre_cols_raw <- grep(pre_pattern, all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep(post_pattern, all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0 || nchar(m)==0) return(NA_integer_)
    as.integer(m)
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
pre_ordered  <- if(!all(is.na(pre_idx))) pre_cols_raw[order(pre_idx, na.last = TRUE)] else pre_cols_raw
post_ordered <- if(!all(is.na(post_idx))) post_cols_raw[order(post_idx, na.last = TRUE)] else post_cols_raw
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected) > 0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows) > 0){
  message("Note: the following proteins were not found (excluded from heatmap):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows) == 0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
winsorized_row_z <- function(mat, p_lower = 0.05, p_upper = 0.95, na.rm = TRUE){
  if(!is.matrix(mat)) mat <- as.matrix(mat)
  nr <- nrow(mat); nc <- ncol(mat)
  out <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(mat), colnames(mat)))
  for(i in seq_len(nr)){
    r <- mat[i, ]
    q_low  <- as.numeric(quantile(r, probs = p_lower, na.rm = na.rm, names = FALSE, type = 7))
    q_high <- as.numeric(quantile(r, probs = p_upper, na.rm = na_rm <- na.rm, names = FALSE, type = 7))
    if(all(is.na(r))){
      out[i, ] <- NA_real_
      next
    }
    r_w <- r
    r_w[!is.na(r_w) & r_w < q_low]  <- q_low
    r_w[!is.na(r_w) & r_w > q_high] <- q_high
    mu <- mean(r_w, na.rm = na.rm)
    s  <- sd(r_w, na.rm = na.rm)
    if(is.na(s) || s == 0){
      out[i, ] <- 0
    } else {
      out[i, ] <- (r_w - mu) / s
    }
  }
  return(out)
}
expr_z <- winsorized_row_z(as.matrix(expr_mat), p_lower = p_lower, p_upper = p_upper)
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod) == 0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
pal_use <- if(length(base_pal) < nmods) colorRampPalette(base_pal)(nmods) else base_pal[1:nmods]
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Pre", "Post")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Pre","Post")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Pre = "#6BAED6", Post = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "z-score_winsor",
  col = colorRamp2(c(-3,0,3), c("navy","white","firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Pre then Post)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "z-score (winsorized)", legend_height = unit(4, "cm"))
)
png(out_png, width = 2600, height = 1800, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
out_png <- "Figure1C_heatmap_ordered_modules_robustZ.png"
pre_pattern  <- "B-R"
post_pattern <- "A-R"
row_order <- unique(unlist(modules, use.names = FALSE))
if(!exists("df")) stop("Data frame 'df' not found; load data into variable 'df' first (include Gene_Name and sample columns).")
if(!"Gene_Name" %in% colnames(df)) stop("Data frame 'df' must contain 'Gene_Name'  column.")
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
post_cols_raw <- grep("^\\s*A[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
if(length(pre_cols_raw)==0)  pre_cols_raw  <- grep(pre_pattern, all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep(post_pattern, all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0 || nchar(m)==0) return(NA_integer_)
    return(as.integer(m))
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
if(!all(is.na(pre_idx)))  pre_ordered  <- pre_cols_raw[order(pre_idx, na.last = TRUE)] else pre_ordered  <- pre_cols_raw
if(!all(is.na(post_idx))) post_ordered <- post_cols_raw[order(post_idx, na.last = TRUE)] else post_ordered <- post_cols_raw
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected) > 0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows) > 0){
  message("Note: the following proteins were not found (check naming/case/aliases):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows) == 0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
robust_row_z <- function(mat, constant = 1.4826){
  if(!is.matrix(mat)) mat <- as.matrix(mat)
  nr <- nrow(mat); nc <- ncol(mat)
  out <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(mat), colnames(mat)))
  for(i in seq_len(nr)){
    r <- mat[i, ]
    r_med <- median(r, na.rm = TRUE)
    r_mad <- mad(r, constant = constant, na.rm = TRUE)
    if(is.na(r_mad) || r_mad == 0){
      out[i, ] <- 0
    } else {
      out[i, ] <- (r - r_med) / r_mad
    }
  }
  return(out)
}
expr_z <- robust_row_z(as.matrix(expr_mat), constant = 1.4826)
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod) == 0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
pal_use <- if(length(base_pal) < nmods) colorRampPalette(base_pal)(nmods) else base_pal[1:nmods]
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Pre", "Post")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Pre", "Post")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Pre = "#6BAED6", Post = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "robust_z",
  col = colorRamp2(c(-3, 0, 3), c("navy", "white", "firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Pre then Post)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "robust z-score", legend_height = unit(4, "cm"))
)
png(out_png, width = 2600, height = 1800, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
library(tidyverse)
library(ggrepel)
out_png <- "Figure1A_volcano_RA_vs_RB.png"
genes_to_label <- c("IGF1","IGFBP5","BDNF","SPON1","CIRBP","CFHR1",
                    "APOA4","LIPC","S100A9","DEFA3","PRTN3","BPI","FCGR3A")
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins.xlsx"))
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
required <- c("tidyverse","clusterProfiler","org.Hs.eg.db","ggrepel")
to_install <- required[!required %in% installed.packages()[,"Package"]]
if(length(to_install)>0){
  message("Installing dependencies: ", paste(to_install, collapse=", "))
  install.packages(setdiff(to_install, c("clusterProfiler","org.Hs.eg.db")))
  if(!"clusterProfiler" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
  }
  if(!"org.Hs.eg.db" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
  }
}
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)
library(dplyr)
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
arrange <- dplyr::arrange
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
p_thresh <- 0.05
target_keywords <- c("PI3K-Akt","PI3K", "Ras", "Rap1", "Notch", "TNF", "NOD", "Cytoskelet","Cytoskeleton","Cytoskeleton remodeling")
topN <- 10
df2 <- df %>%
  mutate(Fold_Change = as.numeric(Fold_Change),
         P_value = as.numeric(P_value))
up_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                               Fold_Change >= fc_up_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
down_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                                 Fold_Change <= fc_down_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
message("Up genes (n): ", length(up_genes_sym), "; Down genes (n): ", length(down_genes_sym))
sym2entrez <- function(symbols){
  if(length(symbols)==0) return(character(0))
  mapped <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  if(nrow(mapped)==0){
    warning("Could not map any SYMBOL to ENTREZID (check gene name format)")
    return(character(0))
  }
  unmapped <- setdiff(symbols, mapped$SYMBOL)
  if(length(unmapped)>0) message("Example of unmapped genes: ", paste(head(unmapped, 20), collapse=", "))
  return(unique(mapped$ENTREZID))
}
up_entrez   <- sym2entrez(up_genes_sym)
down_entrez <- sym2entrez(down_genes_sym)
kegg_up <- NULL; kegg_down <- NULL
if(length(up_entrez) >= 3){
  kegg_up <- enrichKEGG(gene = up_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_up <- as.data.frame(kegg_up)
} else {
  message("Up-regulated gene count: < 3，Skipping up-regulated KEGG enrichment.")
}
if(length(down_entrez) >= 3){
  kegg_down <- enrichKEGG(gene = down_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_down <- as.data.frame(kegg_down)
} else {
  message("Down-regulated gene count: < 3，Skipping down-regulated KEGG enrichment.")
}
if((is.null(kegg_up) || nrow(kegg_up)==0) && (is.null(kegg_down) || nrow(kegg_down)==0)){
  stop("No significant KEGG pathways found in up/down gene sets (or too few samples).")
}
collect_terms <- function(kdf, label){
  if(is.null(kdf) || nrow(kdf)==0) return(tibble())
  kdf2 <- kdf %>%
    dplyr::mutate(
      Description = as.character(Description),
      p.adjust = ifelse(is.na(p.adjust), pvalue, p.adjust)
    ) %>%
    dplyr::arrange(p.adjust)
  sig_terms <- kdf2 %>%
    dplyr::filter(p.adjust < 0.1) %>%
    pull(Description)
  matched <- unique(unlist(lapply(target_keywords, function(k)
    kdf2$Description[grepl(k, kdf2$Description, ignore.case = TRUE)])))
  sel_terms <- unique(c(sig_terms, matched))
  kdf2 %>%
    dplyr::filter(Description %in% sel_terms) %>%
    dplyr::mutate(Direction = label) %>%
    dplyr::select(ID, Description, Count, GeneRatio, pvalue, p.adjust, Direction)
}
up_df_plot <- collect_terms(kegg_up, "Up")
down_df_plot <- collect_terms(kegg_down, "Down")
plot_df <- bind_rows(up_df_plot, down_df_plot)
if(nrow(plot_df)==0) stop("No pathways selected from up/down enrichment (keywords may not match, or topN too small).")
plot_df <- plot_df %>%
  mutate(plot_val = -log10(p.adjust + 1e-100),
         plot_val = if_else(Direction == "Down", -plot_val, plot_val),
         shortDesc = Description)
plot_df <- plot_df %>%
  mutate(abs_val = abs(plot_val))
up_order <- plot_df %>%
  filter(Direction == "Up") %>%
  arrange(plot_val) %>%
  pull(Description) %>%
  unique()
down_order <- plot_df %>%
  filter(Direction == "Down") %>%
  arrange(desc(plot_val)) %>%
  pull(Description) %>%
  unique()
final_order <- c(up_order, down_order)
plot_df$Description <- factor(plot_df$Description, levels = final_order)
is_target <- sapply(plot_df$Description, function(d) any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE))))
plot_df$highlight <- ifelse(is_target, "target", plot_df$Direction)
plot_df$highlight <- factor(plot_df$highlight, levels = c("target","Up","Down"))
plot_df <- plot_df %>% arrange(Description, desc(plot_val))
library(ggplot2)
theme_set(theme_minimal(base_size = 12))
plot_df$Direction <- factor(plot_df$Direction, levels = c("Up","Down"))
fill_colors <- c("Up" = "#F39B7F", "Down" = "#3A8FB7")
p <- ggplot(plot_df, aes(x = Description, y = plot_val, fill = Direction)) +
  geom_col(width = 0.8, color = "black", size = 0.15) +
  coord_flip() +
  scale_fill_manual(values = fill_colors) +
  labs(
    x = NULL,
    y = expression(-log[10](p.adjust)),
    title = "KEGG enrichment (Responder R-A vs R-B) - butterfly"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    legend.title = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  ) +
  geom_hline(yintercept = 0, color = "black", size = 0.4) +
  scale_y_continuous(
    limits = c(-max(abs(plot_df$plot_val)) * 1.15,
               max(abs(plot_df$plot_val)) * 1.15),
    breaks = pretty(c(-max(abs(plot_df$plot_val)),
                      max(abs(plot_df$plot_val)))),
    labels = function(x) abs(x)
  )
is_target <- sapply(plot_df$Description, function(d)
  any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE)))
)
y_labels <- levels(plot_df$Description)
y_labels_colored <- ifelse(
  is_target[match(y_labels, plot_df$Description)],
  paste0("<b style='color:#E64B35;'>", y_labels, "</b>"),
  y_labels
)
p <- p +
  scale_x_discrete(labels = y_labels_colored) +
  theme(
    axis.text.y = element_markdown(size = 10)
  )
print(p)
ggsave("Figure1D_KEGG_butterfly.png", p, width = 10, height = max(3, 0.35 * length(unique(plot_df$Description))), dpi = 600)
message("Saved: Figure1D_KEGG_butterfly.png")
library(tidyverse)
library(reshape2)
library(GSVA)
library(GSEABase)
library(ggpubr)
library(dplyr)
library(tidyr)
library(matrixStats)
if(!"Gene_Name" %in% colnames(df)) stop("df  does not contain 'Gene_Name'  column; please check.")
all_cols <- colnames(df)
sample_cols <- unique(c(
  grep("^\\s*A[-_ ]?R", all_cols, value = TRUE, perl = TRUE),
  grep("^\\s*B[-_ ]?R", all_cols, value = TRUE, perl = TRUE)
))
if(length(sample_cols) == 0) stop("No sample columns starting with A-R or B-R found; check column name format. Example:", paste(head(all_cols,40), collapse = ", "))
df2 <- df %>%
  mutate(Gene_Name = as.character(Gene_Name)) %>%
  mutate(Gene_Name = trimws(Gene_Name)) %>%
  mutate(Gene_Name = ifelse(Gene_Name == "" , NA, Gene_Name)) %>%
  filter(!is.na(Gene_Name))
removed_n <- nrow(df) - nrow(df2)
if(removed_n > 0) message("Note: removing ", removed_n, "  rows because Gene_Name is invalid.")
keep_cols <- c("Gene_Name", sample_cols)
df_sub <- df2 %>% select(any_of(keep_cols))
clean_num <- function(x){
  x_chr <- as.character(x)
  x_chr[is.na(x_chr)] <- NA
  x_chr <- gsub(",", "", x_chr)
  x_chr <- gsub("\\s+", "", x_chr)
  x_chr[x_chr == ""] <- NA
  suppressWarnings(as.numeric(x_chr))
}
for(col in sample_cols){
  if(col %in% colnames(df_sub)){
    df_sub[[col]] <- clean_num(df_sub[[col]])
  } else {
    warning("Expected sample columns missing:", col)
  }
}
expr_aggregated <- df_sub %>%
  group_by(Gene_Name) %>%
  summarise(across(all_of(sample_cols), ~ if(all(is.na(.))) NA_real_ else mean(., na.rm = TRUE)),
            .groups = "drop")
if(any(is.na(expr_aggregated$Gene_Name))){
  stop("Gene_Name still NA after aggregation; check data.")
}
expr_mat <- expr_aggregated %>%
  column_to_rownames(var="Gene_Name") %>%
  as.matrix()
if(any(duplicated(rownames(expr_mat)))) stop("Duplicate row names remain after aggregation; please check.")
if(any(is.na(rownames(expr_mat)))) stop("NA present in row names; please check.")
message("Expression matrix built: rows=", nrow(expr_mat), ", columns=", ncol(expr_mat))
pathway_list <- list(
  "PI3K-Akt signaling pathway" = c("AKT1","PIK3CA","PIK3CB","PIK3R1","MTOR","EGFR"),
  "Ras signaling pathway" = c("HRAS","KRAS","NRAS","RAF1","MAP2K1","MAPK1"),
  "Focal adhesion / Cytoskeleton remodeling" = c("ITGB1","VCL","ACTB","PXN","FAK1","TLN1"),
  "Complement and coagulation cascades" = c("C3","C4A","C5","FGA","FGB","F2"),
  "Notch signaling pathway" = c("NOTCH1","JAG1","HES1","DLL1"),
  "TNF / NOD-like receptor signaling" = c("TNF","NFKB1","NLRP3","IL1B","MAPK14")
)
run_gsva_safe <- function(expr_mat, pathway_list, method = "gsva", kcdf = "Gaussian",
                          min.sz = 1, max.sz = Inf, verbose = FALSE){
  if(!is.matrix(expr_mat)) stop("expr_mat must be a matrix.")
  if(!is.numeric(expr_mat)) storage.mode(expr_mat) <- "numeric"
  try_new <- function(){
    if(exists("gsvaParam", where = "package:GSVA") || exists("gsvaParam", mode="function")){
      if(verbose) message("Using gsvaParam() -> gsva(param) new API.")
      gp <- tryCatch(gsvaParam(expr_mat, pathway_list, method = method, kcdf = kcdf,
                               min.sz = min.sz, max.sz = max.sz),
                     error = function(e){
                       warning("gsvaParam() call failed: ", conditionMessage(e))
                       return(NULL)
                     })
      if(!is.null(gp)){
        res <- tryCatch(gsva(gp), error = function(e){
          warning("gsva(param) failed: ", conditionMessage(e)); NULL
        })
        if(!is.null(res)) return(as.matrix(res))
      }
    }
    return(NULL)
  }
  try_GSVAParameter <- function(){
    if(exists("GSVAParameter", where = "package:GSVA") || exists("GSVAParameter", mode="function")){
      if(verbose) message("Using GSVAParameter() -> gsva(expr, gset.idx.list, params=...) API.")
      params <- tryCatch(GSVAParameter(method = method, min.sz = min.sz, max.sz = max.sz, kcdf = kcdf),
                         error = function(e){
                           warning("GSVAParameter() construction failed: ", conditionMessage(e))
                           return(NULL)
                         })
      if(!is.null(params)){
        res <- tryCatch(gsva(expr_mat, gset.idx.list = pathway_list, params = params),
                        error = function(e){
                          warning("gsva(..., params=params) failed: ", conditionMessage(e))
                          return(NULL)
                        })
        if(!is.null(res)) return(as.matrix(res))
      }
    }
    return(NULL)
  }
  try_legacy <- function(){
    if(verbose) message("Trying legacy gsva(...) call (old API).")
    res <- tryCatch(gsva(expr = expr_mat, gset.idx.list = pathway_list, method = method,
                         kcdf = kcdf, min.sz = min.sz, max.sz = max.sz, verbose = verbose),
                    error = function(e){
                      warning("legacy gsva() failed: ", conditionMessage(e)); NULL
                    })
    if(!is.null(res)) return(as.matrix(res))
    return(NULL)
  }
  res <- try_new()
  if(is.null(res)) res <- try_GSVAParameter()
  if(is.null(res)) res <- try_legacy()
  if(is.null(res)){
    warning("All GSVA calls failed (probably due to GSVA API changes). Falling back to simple pathway scoring: mean z-score of genes in set per sample.")
    genes_all <- rownames(expr_mat)
    gene_med <- rowMedians(expr_mat, na.rm = TRUE)
    gene_mad <- apply(expr_mat, 1, mad, na.rm = TRUE)
    gene_mad[gene_mad == 0 | is.na(gene_mad)] <- apply(expr_mat, 1, sd, na.rm = TRUE)[gene_mad == 0 | is.na(gene_mad)]
    gene_mad[gene_mad == 0 | is.na(gene_mad)] <- 1
    expr_z_bygene <- (expr_mat - gene_med) / gene_mad
    res_mat <- matrix(NA_real_, nrow = length(pathway_list), ncol = ncol(expr_mat),
                      dimnames = list(names(pathway_list), colnames(expr_mat)))
    for(i in seq_along(pathway_list)){
      genes <- pathway_list[[i]]
      idx <- which(rownames(expr_mat) %in% genes)
      if(length(idx) == 0){
        idx <- which(toupper(rownames(expr_mat)) %in% toupper(genes))
      }
      if(length(idx) == 0){
        warning("No genes from pathway '", names(pathway_list)[i], "' found in expression matrix.")
        next
      }
      res_mat[i, ] <- colMeans(expr_z_bygene[idx, , drop = FALSE], na.rm = TRUE)
    }
    res <- res_mat
  }
  return(res)
}
gsva_res <- run_gsva_safe(expr_mat, pathway_list, method = "ssgsea", kcdf = "Gaussian", verbose = TRUE)
dim(gsva_res)
head(gsva_res[,1:6])
gsva_df <- as.data.frame(gsva_res)
gsva_df$Pathway <- rownames(gsva_res)
gsva_long <- gsva_df %>%
  pivot_longer(-Pathway, names_to = "Sample", values_to = "GSVA_score")
gsva_long <- gsva_long %>%
  mutate(Group = ifelse(grepl("^A[-_]?R", Sample), "R-A", "R-B")) %>%
  mutate(Patient = gsub("^[AB][-_]?R[-_]?","", Sample))
table(gsva_long$Group)
test_res <- gsva_long %>%
  group_by(Pathway) %>%
  summarise(
    p_ttest = tryCatch(
      t.test(GSVA_score[Group=="R-A"], GSVA_score[Group=="R-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    ),
    p_wilcox = tryCatch(
      wilcox.test(GSVA_score[Group=="R-A"], GSVA_score[Group=="R-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  mutate(FDR_t = p.adjust(p_ttest, method="fdr"),
         FDR_w = p.adjust(p_wilcox, method="fdr"))
plot_df <- gsva_long %>%
  group_by(Pathway, Group) %>%
  summarise(
    Mean = mean(GSVA_score, na.rm=TRUE),
    SD = sd(GSVA_score, na.rm=TRUE)
  ) %>%
  left_join(test_res, by="Pathway")
merged_df <- gsva_long %>%
  left_join(test_res, by = "Pathway")
write.csv(merged_df,
          file = "Figure1E_GSVA_scores_and_stats_merged.csv",
          row.names = FALSE)
pathway_order <- c(
  "PI3K-Akt signaling pathway",
  "Ras signaling pathway",
  "Focal adhesion / Cytoskeleton remodeling",
  "Complement and coagulation cascades",
  "Notch signaling pathway",
  "TNF / NOD-like receptor signaling"
)
library(ggplot2)
library(ggpubr)
library(dplyr)
test_res_for_plot <- test_res %>%
  mutate(p_plot = ifelse(!is.na(FDR_w), FDR_w, p_wilcox)) %>%
  select(Pathway, p_plot)
plot_data <- gsva_long %>%
  left_join(test_res_for_plot, by = "Pathway")
summary_df <- plot_data %>%
  group_by(Pathway, Group) %>%
  summarise(
    mean_score = mean(GSVA_score, na.rm = TRUE),
    sem = sd(GSVA_score, na.rm = TRUE) / sqrt(sum(!is.na(GSVA_score))),
    .groups = "drop"
  )
plot_data$Pathway <- factor(plot_data$Pathway, levels = names(pathway_list))
summary_df$Pathway <- factor(summary_df$Pathway, levels = names(pathway_list))
plot_single_pathway <- function(path_name){
  sub_data <- plot_data %>% filter(Pathway == path_name)
  sub_summary <- summary_df %>% filter(Pathway == path_name)
  pval <- unique(sub_data$p_plot)
  label <- ifelse(!is.na(pval),
                  paste0("p = ", formatC(pval, format = "e", digits = 2)),
                  "p = NA")
  ggplot() +
    geom_line(data = sub_data, aes(x = Group, y = GSVA_score, group = Patient),
              color = "grey50", linewidth = 0.3, alpha = 0.5) +
    geom_point(data = sub_data, aes(x = Group, y = GSVA_score),
               size = 2, alpha = 0.7, color = "black") +
    geom_bar(data = sub_summary, aes(x = Group, y = mean_score),
             stat = "identity", fill = "#87CEFA", width = 0.5, alpha = 0.7) +
    geom_errorbar(data = sub_summary,
                  aes(x = Group, ymin = mean_score - sem, ymax = mean_score + sem),
                  width = 0.1, color = "black") +
    theme_classic(base_size = 13) +
    labs(title = path_name, x = NULL, y = "GSVA score") +
    annotate("text", x = 1.5, y = max(sub_data$GSVA_score, na.rm = TRUE) * 1.05,
             label = label, size = 3.5, fontface = "italic") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_text(face = "bold"),
      axis.ticks.x = element_blank()
    )
}
plot_data$Group <- factor(plot_data$Group, levels = c("R-B", "R-A"))
summary_df$Group <- factor(summary_df$Group, levels = c("R-B", "R-A"))
plot_pathways <- setdiff(names(pathway_list), "Notch signaling pathway")
plots <- lapply(plot_pathways, plot_single_pathway)
fig1E <- ggarrange(plotlist = plots,
                   ncol = 3, nrow = 2,
                   labels = LETTERS[1:5],
                   common.legend = FALSE)
fig1E
ggsave("Figure1E_GSVA_barplots.png", fig1E, width = 20, height = 8, dpi = 300)
ggsave("Figure1E_GSVA_barplots.pdf", fig1E, width = 20, height = 8, dpi = 300)
pkgs_cran <- c("tidyverse","msigdbr","GSVA","matrixStats","ggpubr")
pkgs_bioc  <- c("clusterProfiler","org.Hs.eg.db")
install_if_missing <- function(pkgs, bioc=FALSE){
  for(p in pkgs){
    if(!suppressWarnings(requireNamespace(p, quietly = TRUE))){
      if(!bioc){
        install.packages(p, repos = "https://cloud.r-project.org")
      } else {
        if(!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
        BiocManager::install(p, update = FALSE, ask = FALSE)
      }
    }
  }
}
install_if_missing(pkgs_cran, bioc = FALSE)
install_if_missing(pkgs_bioc, bioc = TRUE)
library(tidyverse)
library(msigdbr)
library(GSVA)
library(matrixStats)
library(clusterProfiler)
library(org.Hs.eg.db)
targets <- list(
  "PI3K-Akt signaling pathway" = c("PI3K-Akt","PI3K","AKT","mTOR","Insulin"),
  "Ras signaling pathway" = c("Ras signaling","MAPK","Raf","Erk","Rap1","RAS"),
  "Focal adhesion / Cytoskeleton remodeling" = c("Focal adhesion","Cytoskeleton","Actin","Focal_adhesion","Cell adhesion"),
  "Complement and coagulation cascades" = c("Complement","Coagulation","Complement cascade","Coagulation"),
  "Notch signaling pathway" = c("Notch signaling","NOTCH"),
  "TNF / NOD-like receptor signaling" = c("TNF signaling","NOD-like","NOD","Inflammasome","NF-kB","NFKB")
)
m_df_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
m_df_reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "REACTOME")
m_df_kegg <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "KEGG")
c2_pool <- m_df_c2 %>% select(gs_name, gene_symbol) %>% distinct()
pool_all <- bind_rows(
  m_df_kegg %>% select(gs_name, gene_symbol),
  m_df_reactome %>% select(gs_name, gene_symbol),
  c2_pool
) %>% distinct()
build_expanded_set <- function(keywords, pool_df){
  matched_names <- unique(unlist(lapply(keywords, function(k) {
    pool_df$gs_name[grepl(k, pool_df$gs_name, ignore.case = TRUE)]
  })))
  if(length(matched_names) == 0){
    warning("No gene sets matched for keywords: ", paste(keywords, collapse = ", "))
    return(character(0))
  }
  genes <- pool_df %>% filter(gs_name %in% matched_names) %>% pull(gene_symbol) %>% unique()
  return(genes)
}
expanded_sets <- list()
for(name in names(targets)){
  kws <- targets[[name]]
  genes <- build_expanded_set(kws, pool_all)
  expanded_sets[[name]] <- unique(genes)
  message(sprintf("Pathway '%s' constructed with %d genes (merged sets matching keywords).", name, length(genes)))
}
if(!exists("expr_mat")) stop("Prepare 'expr_mat' in the environment first (rows = gene SYMBOL, columns = sample names).")
detected_genes <- toupper(rownames(expr_mat))
rownames_upper_map <- data.frame(original = rownames(expr_mat), up = toupper(rownames(expr_mat)), stringsAsFactors = FALSE)
expanded_sets_in_data <- lapply(expanded_sets, function(genes){
  genes_up <- toupper(genes)
  sel_idx <- which(rownames_upper_map$up %in% genes_up)
  sel <- rownames_upper_map$original[sel_idx]
  return(unique(sel))
})
sapply(names(expanded_sets_in_data), function(n) length(expanded_sets_in_data[[n]])) %>% print()
for(nm in names(expanded_sets_in_data)){
  if(length(expanded_sets_in_data[[nm]]) < 3){
    warning("Pathway '", nm, "' has <3 genes detected in your data. Consider manual expansion.")
  }
}
pathway_list <- expanded_sets_in_data
sapply(pathway_list, length)
gsva_res <- run_gsva_safe(expr_mat, pathway_list, method = "ssgsea", kcdf = "Gaussian", verbose = TRUE)
gsva_df <- as.data.frame(gsva_res)
gsva_df$Pathway <- rownames(gsva_res)
gsva_long <- gsva_df %>%
  pivot_longer(-Pathway, names_to = "Sample", values_to = "GSVA_score") %>%
  mutate(Group = ifelse(grepl("^A[-_]?R", Sample), "R-A", "R-B")) %>%
  mutate(Patient = gsub("^[AB][-_]?R[-_]?","", Sample))
test_res <- gsva_long %>%
  group_by(Pathway) %>%
  summarise(
    p_ttest = tryCatch(
      t.test(GSVA_score[Group=="R-A"], GSVA_score[Group=="R-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    ),
    p_wilcox = tryCatch(
      wilcox.test(GSVA_score[Group=="R-A"], GSVA_score[Group=="R-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  mutate(FDR_t = p.adjust(p_ttest, method="fdr"),
         FDR_w = p.adjust(p_wilcox, method="fdr"))
merged_df <- gsva_long %>%
  left_join(test_res, by = "Pathway")
write.csv(merged_df, "Figure1E_GSVA_scores_and_stats_merged_expanded.csv", row.names = FALSE)
pathway_order <- names(pathway_list)
plot_data$Pathway <- factor(plot_data$Pathway, levels = pathway_order)
summary_df$Pathway <- factor(summary_df$Pathway, levels = pathway_order)
library(ggplot2)
library(ggpubr)
library(dplyr)
summary_df <- gsva_long %>%
  group_by(Pathway, Group) %>%
  summarise(
    mean_score = mean(GSVA_score, na.rm = TRUE),
    sem = sd(GSVA_score, na.rm = TRUE) / sqrt(sum(!is.na(GSVA_score))),
    .groups = "drop"
  )
plot_data <- gsva_long
plot_data$Pathway <- factor(plot_data$Pathway, levels = names(pathway_list))
summary_df$Pathway <- factor(summary_df$Pathway, levels = names(pathway_list))
test_res_for_plot <- test_res %>%
  mutate(p_plot = ifelse(!is.na(FDR_w), FDR_w, p_wilcox)) %>%
  select(Pathway, p_plot)
plot_data <- plot_data %>%
  left_join(test_res_for_plot, by = "Pathway")
plot_data$Group <- factor(plot_data$Group, levels = c("R-B", "R-A"))
summary_df$Group <- factor(summary_df$Group, levels = c("R-B", "R-A"))
plot_single_pathway <- function(path_name){
  sub_data <- plot_data %>% filter(Pathway == path_name)
  sub_summary <- summary_df %>% filter(Pathway == path_name)
  pval <- unique(sub_data$p_plot)
  label <- ifelse(!is.na(pval),
                  paste0("p = ", formatC(pval, format = "e", digits = 2)),
                  "p = NA")
  ggplot() +
    geom_line(data = sub_data, aes(x = Group, y = GSVA_score, group = Patient),
              color = "grey50", linewidth = 0.3, alpha = 0.5) +
    geom_point(data = sub_data, aes(x = Group, y = GSVA_score),
               size = 2, alpha = 0.7, color = "black") +
    geom_bar(data = sub_summary, aes(x = Group, y = mean_score),
             stat = "identity", fill = "#87CEFA", width = 0.5, alpha = 0.7) +
    geom_errorbar(data = sub_summary,
                  aes(x = Group, ymin = mean_score - sem, ymax = mean_score + sem),
                  width = 0.1, color = "black") +
    theme_classic(base_size = 13) +
    labs(title = path_name, x = NULL, y = "GSVA score") +
    annotate("text", x = 1.5, y = max(sub_data$GSVA_score, na.rm = TRUE) * 1.05,
             label = label, size = 3.5, fontface = "italic") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_text(face = "bold"),
      axis.ticks.x = element_blank()
    )
}
plot_pathways <- setdiff(names(pathway_list), "Notch signaling pathway")
plots <- lapply(plot_pathways, plot_single_pathway)
fig1E <- ggarrange(plotlist = plots,
                   ncol = 3, nrow = 2,
                   labels = LETTERS[1:length(plots)],
                   common.legend = FALSE)
fig1E
ggsave("Figure1E_GSVA_barplots_expanded.png", fig1E, width = 20, height = 8, dpi = 300)
ggsave("Figure1E_GSVA_barplots_expanded.pdf", fig1E, width = 20, height = 8, dpi = 300)
pkgs <- c("httr","jsonlite","dplyr","igraph","tidygraph","ggraph","ggplot2")
for(p in pkgs){
  if(!requireNamespace(p, quietly = TRUE)) install.packages(p)
  library(p, character.only = TRUE)
}
up_genes <- c(
  "MGP","LTBP2","LECT2","TMA7","PPP1R14A","MMP24OS","MUC7","CFHR1","ARPP19",
  "CSRP3","PRSS3P2","TRIM34","PCOLCE2","DTD1","SLC35E2B","F11","SPON1","PYM1",
  "BROX","MCM6","DENR","TLL2","NRGN","JPT2","CEP41","KRTDAP","EIF4B","SPP2",
  "CD248","EIF4H","CDH1","ADH1A","RBM3","CHGB","ELN","CIRBP","IGF1","PHACTR2",
  "PLA1A","DST","NF2","PDAP1","NPNT","CST5","CSRP1","YBX3","C1QTNF3","PTPRB",
  "ANKRD33B","ZFYVE21","LIPC","OLFML3","LCP2","EIF2A","DAP","CDV3","PDIA5",
  "KNG1","ITGA9","FHL1","HABP2","TMEM263","INHBE","BMP1","VASP","IGF2",
  "FKBP3","MASP2","PON3","SUMO2","BDNF","LLGL2","ENO2","NOTUM","CCN2",
  "PRSS3","IGFBP5","ENSA","PIP5K1C","PCNP","CCDC9B","TTC9C","CXCL14","TNIK",
  "APOA4","BLMH"
)
down_genes <- c(
  "PFKFB4","NCOR2","FCGR3A","MYO5B","PRTN3","VNN2","BPI","S100A9","DEFA3",
  "CCDC141","RFC1","XIAP","GNG2","MYO1F","CTBS","ITPRIP","PLXNC1","DHX16",
  "SLC15A4","SUN2","NPC2","LGALS3","MINPP1","PHF3","DNAJC5","DGCR2","EIF4A3",
  "TMEM205","CLN3","SAP18","APH1A","STRADA","PECR","ARRB2","NINJ2","MIPEP",
  "CBLB","TAX1BP1","BPHL","ADGB","MRPS33","TES","TMX4","VAT1","DEGS1","RBM4",
  "SNX14","PEMT","PSMB1","LPGAT1","RIPK3","QSOX2","ANXA3","LAMP2","SMIM11",
  "NKIRAS2","SQOR"
)
all_genes <- unique(c(up_genes, down_genes))
library(jsonlite)
library(httr)
library(igraph)
map_api <- "https://string-db.org/api/json/get_string_ids"
map_list <- lapply(all_genes, function(g){
  res <- GET(map_api,
             query = list(
               identifiers = g,
               species = 9606
             ))
  json <- fromJSON(rawToChar(res$content))
  if(length(json)==0) return(NA)
  return(json$preferredName)
})
mapped <- unlist(map_list)
mapped <- mapped[!is.na(mapped)]
gene_list <- mapped
batches <- split(gene_list, ceiling(seq_along(gene_list) / 90))
ppi_list <- lapply(batches, get_ppi)
ppi <- do.call(rbind, ppi_list)
ppi <- ppi[!is.na(ppi$preferredName_A), ]
if(length(ppi)==0) stop("STRING API Returned result is empty; check gene names.")
edges <- data.frame(
  from = ppi$preferredName_A,
  to   = ppi$preferredName_B,
  score = ppi$score
)
g <- graph_from_data_frame(edges, directed = FALSE)
V(g)$regulation <- ifelse(
  V(g)$name %in% up_genes, "Up",
  ifelse(V(g)$name %in% down_genes, "Down","NA")
)
tg <- as_tbl_graph(g)
ggraph(tg, layout = "fr") +
  geom_edge_link(alpha=.2) +
  geom_node_point(aes(color=regulation), size=4) +
  scale_color_manual(values = c("Up"="red", "Down"="blue", "NA"="grey"))+
  theme_void() +
  ggtitle("PPI Network of Differential Proteins (STRING)")
deg  <- degree(g)
names(deg) <- V(g)$name
betw <- betweenness(g)
names(betw) <- V(g)$name
eig <- eigen_centrality(g)$vector
names(eig) <- V(g)$name
deg <- degree(g)
betw <- betweenness(g)
closeness_val <- closeness(g)
eig <- eigen_centrality(g)$vector
centrality_df <- data.frame(
  Gene = V(g)$name,
  Degree = deg,
  Betweenness = betw,
  Closeness = closeness_val,
  Eigenvector = eig,
  Regulation = V(g)$regulation
)
write.csv(centrality_df, "PPI_centrality.csv", row.names = FALSE)
n <- min(20, length(V(g)))
hub_by_degree <- names(sort(deg,  decreasing = TRUE))[1:n]
hub_by_betw   <- names(sort(betw, decreasing = TRUE))[1:n]
hub_by_eigen  <- names(sort(eig,  decreasing = TRUE))[1:n]
hub_genes <- unique(c(hub_by_degree, hub_by_betw, hub_by_eigen))
hub_genes
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
node_names <- V(g)$name
module_list <- split(node_names, membership_vec)
module_list
library(igraph)
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
node_names <- V(g)$name
module_list <- split(node_names, membership_vec)
module_sizes <- sapply(module_list, length)
top3_modules <- module_list[order(module_sizes, decreasing = TRUE)][1:3]
top3_modules
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
convert_to_entrez <- function(gene_vector){
  bitr(gene_vector, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
}
kegg_results_list <- lapply(top3_modules, function(module_genes){
  entrez_ids <- convert_to_entrez(module_genes)
  enrichKEGG(gene = entrez_ids,
             organism = "hsa",
             pvalueCutoff = 0.05,
             qvalueCutoff = 0.2)
})
kegg_results_list[[1]]
for(i in 1:3){
  write.csv(as.data.frame(kegg_results_list[[i]]), paste0("Module", i, "_KEGG.csv"), row.names = FALSE)
}
library(enrichplot)
dotplot(kegg_results_list[[1]], showCategory=10) + ggtitle("Module 1 KEGG Enrichment")
dotplot(kegg_results_list[[2]], showCategory=10) + ggtitle("Module 2 KEGG Enrichment")
dotplot(kegg_results_list[[3]], showCategory=10) + ggtitle("Module 3 KEGG Enrichment")
largest_module <- module_list[[which.max(sapply(module_list, length))]]
sub_g <- induced_subgraph(g, vids = largest_module)
ggraph(as_tbl_graph(sub_g), layout="fr") +
  geom_edge_link(alpha=.3) +
  geom_node_point(aes(color=regulation), size=4) +
  theme_void() +
  ggtitle("Largest Module (Walktrap)")
if(!requireNamespace("STRINGdb", quietly = TRUE)) BiocManager::install("STRINGdb")
library(STRINGdb)
library(igraph)
library(dplyr)
string_db <- STRINGdb$new(
  version="11.5",
  species=9606,
  score_threshold=700,
  input_directory=""
)
up_genes <- c(
  "MGP","LTBP2","LECT2","TMA7","PPP1R14A","MMP24OS","MUC7","CFHR1","ARPP19",
  "CSRP3","PRSS3P2","TRIM34","PCOLCE2","DTD1","SLC35E2B","F11","SPON1","PYM1",
  "BROX","MCM6","DENR","TLL2","NRGN","JPT2","CEP41","KRTDAP","EIF4B","SPP2",
  "CD248","EIF4H","CDH1","ADH1A","RBM3","CHGB","ELN","CIRBP","IGF1","PHACTR2",
  "PLA1A","DST","NF2","PDAP1","NPNT","CST5","CSRP1","YBX3","C1QTNF3","PTPRB",
  "ANKRD33B","ZFYVE21","LIPC","OLFML3","LCP2","EIF2A","DAP","CDV3","PDIA5",
  "KNG1","ITGA9","FHL1","HABP2","TMEM263","INHBE","BMP1","VASP","IGF2",
  "FKBP3","MASP2","PON3","SUMO2","BDNF","LLGL2","ENO2","NOTUM","CCN2",
  "PRSS3","IGFBP5","ENSA","PIP5K1C","PCNP","CCDC9B","TTC9C","CXCL14","TNIK",
  "APOA4","BLMH"
)
down_genes <- c(
  "PFKFB4","NCOR2","FCGR3A","MYO5B","PRTN3","VNN2","BPI","S100A9","DEFA3",
  "CCDC141","RFC1","XIAP","GNG2","MYO1F","CTBS","ITPRIP","PLXNC1","DHX16",
  "SLC15A4","SUN2","NPC2","LGALS3","MINPP1","PHF3","DNAJC5","DGCR2","EIF4A3",
  "TMEM205","CLN3","SAP18","APH1A","STRADA","PECR","ARRB2","NINJ2","MIPEP",
  "CBLB","TAX1BP1","BPHL","ADGB","MRPS33","TES","TMX4","VAT1","DEGS1","RBM4",
  "SNX14","PEMT","PSMB1","LPGAT1","RIPK3","QSOX2","ANXA3","LAMP2","SMIM11",
  "NKIRAS2","SQOR"
)
all_genes <- unique(c(up_genes, down_genes))
mapped_df <- string_db$map(data.frame(Gene=all_genes), "Gene", removeUnmappedRows = TRUE)
ppi_df <- string_db$get_interactions(mapped_df$STRING_id)
g <- graph_from_data_frame(
  d = data.frame(
    from = ppi_df$from,
    to = ppi_df$to,
    score = ppi_df$combined_score
  ),
  directed = FALSE
)
V(g)$name <- mapped_df$Gene[match(V(g)$name, mapped_df$STRING_id)]
V(g)$regulation <- ifelse(V(g)$name %in% up_genes, "Up",
                          ifelse(V(g)$name %in% down_genes, "Down","NA"))
centrality_df <- data.frame(
  Gene = V(g)$name,
  Degree = degree(g),
  Betweenness = betweenness(g),
  Closeness = closeness(g),
  Eigenvector = eigen_centrality(g)$vector,
  Regulation = V(g)$regulation
)
write.csv(centrality_df, "PPI_centrality_STRINGdb.csv", row.names = FALSE)
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
module_list <- split(V(g)$name, membership_vec)
library(clusterProfiler)
library(org.Hs.eg.db)
convert_to_entrez <- function(gene_vector){
  bitr(gene_vector, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
}
top3_modules <- module_list[order(sapply(module_list, length), decreasing = TRUE)][1:3]
kegg_results_list <- lapply(top3_modules, function(module_genes){
  entrez_ids <- convert_to_entrez(module_genes)
  enrichKEGG(gene = entrez_ids,
             organism = "hsa",
             pvalueCutoff = 0.05,
             qvalueCutoff = 0.2)
})
library(STRINGdb)
library(igraph)
library(dplyr)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=700)
up_genes <- c(
  "MGP","LTBP2","LECT2","TMA7","PPP1R14A","MMP24OS","MUC7","CFHR1","ARPP19",
  "CSRP3","PRSS3P2","TRIM34","PCOLCE2","DTD1","SLC35E2B","F11","SPON1","PYM1",
  "BROX","MCM6","DENR","TLL2","NRGN","JPT2","CEP41","KRTDAP","EIF4B","SPP2",
  "CD248","EIF4H","CDH1","ADH1A","RBM3","CHGB","ELN","CIRBP","IGF1","PHACTR2",
  "PLA1A","DST","NF2","PDAP1","NPNT","CST5","CSRP1","YBX3","C1QTNF3","PTPRB",
  "ANKRD33B","ZFYVE21","LIPC","OLFML3","LCP2","EIF2A","DAP","CDV3","PDIA5",
  "KNG1","ITGA9","FHL1","HABP2","TMEM263","INHBE","BMP1","VASP","IGF2",
  "FKBP3","MASP2","PON3","SUMO2","BDNF","LLGL2","ENO2","NOTUM","CCN2",
  "PRSS3","IGFBP5","ENSA","PIP5K1C","PCNP","CCDC9B","TTC9C","CXCL14","TNIK",
  "APOA4","BLMH"
)
down_genes <- c(
  "PFKFB4","NCOR2","FCGR3A","MYO5B","PRTN3","VNN2","BPI","S100A9","DEFA3",
  "CCDC141","RFC1","XIAP","GNG2","MYO1F","CTBS","ITPRIP","PLXNC1","DHX16",
  "SLC15A4","SUN2","NPC2","LGALS3","MINPP1","PHF3","DNAJC5","DGCR2","EIF4A3",
  "TMEM205","CLN3","SAP18","APH1A","STRADA","PECR","ARRB2","NINJ2","MIPEP",
  "CBLB","TAX1BP1","BPHL","ADGB","MRPS33","TES","TMX4","VAT1","DEGS1","RBM4",
  "SNX14","PEMT","PSMB1","LPGAT1","RIPK3","QSOX2","ANXA3","LAMP2","SMIM11",
  "NKIRAS2","SQOR"
)
all_genes <- unique(c(up_genes, down_genes))
mapped_df <- string_db$map(data.frame(Gene=all_genes), "Gene", removeUnmappedRows = TRUE)
ppi_df <- string_db$get_interactions(mapped_df$STRING_id)
g <- graph_from_data_frame(
  d = data.frame(from = ppi_df$from, to = ppi_df$to, score = ppi_df$combined_score),
  directed = FALSE
)
V(g)$symbol <- mapped_df$Gene[match(V(g)$name, mapped_df$STRING_id)]
V(g)$regulation <- ifelse(V(g)$symbol %in% up_genes, "Up",
                          ifelse(V(g)$symbol %in% down_genes, "Down", "NA"))
tg <- as_tbl_graph(g)
ggraph(tg, layout = "fr") +
  geom_edge_link(alpha=.15) +
  geom_node_point(aes(color=regulation), size=4) +
  scale_color_manual(values=c("Up"="red", "Down"="blue", "NA"="grey")) +
  theme_void() +
  ggtitle("PPI Network of Differential Proteins (STRINGdb)")
centrality_df <- data.frame(
  Gene = V(g)$symbol,
  Degree = degree(g),
  Betweenness = betweenness(g),
  Closeness = closeness(g),
  Eigenvector = eigen_centrality(g)$vector,
  Regulation = V(g)$regulation
)
centrality_df$Score =
  scale(centrality_df$Degree) +
  scale(centrality_df$Betweenness) +
  scale(centrality_df$Closeness) +
  scale(centrality_df$Eigenvector)
hub_genes <- centrality_df %>% arrange(desc(Score)) %>% head(20)
write.csv(centrality_df, "PPI_Centrality_All.csv", row.names = FALSE)
write.csv(hub_genes, "PPI_Hub_Genes_Top20.csv", row.names = FALSE)
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
module_df <- data.frame(
  Gene = V(g)$symbol,
  Module = membership_vec
)
write.csv(module_df, "All_Modules_Combined.csv", row.names = FALSE)
module_sizes <- sapply(module_list, length)
module_df <- data.frame(
  Module = names(module_sizes),
  Size = module_sizes
)
ggplot(module_df, aes(x=Module, y=Size)) +
  geom_col(fill="steelblue") +
  theme_classic() +
  ggtitle("Module Sizes (Walktrap)") +
  xlab("Module") + ylab("Gene Count")
convert_to_entrez <- function(x){
  bitr(x, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
}
top3 <- module_list[order(module_sizes, decreasing = TRUE)][1:3]
kegg_results <- list()
for(i in 1:3){
  eid <- convert_to_entrez(top3[[i]])
  ek <- enrichKEGG(
    gene = eid, organism = "hsa",
    pvalueCutoff = 0.05, qvalueCutoff = 0.2
  )
  kegg_results[[i]] <- ek
  write.csv(as.data.frame(ek), paste0("Top_Module_", i, "_KEGG.csv"), row.names = FALSE)
  print(
    dotplot(ek, showCategory=10) + ggtitle(paste0("Module ", i, " KEGG Enrichment"))
  )
}
largest_module <- top3[[1]]
sub_g <- induced_subgraph(g, vids = which(V(g)$symbol %in% largest_module))
ggraph(as_tbl_graph(sub_g), layout="fr") +
  geom_edge_link(alpha=.3) +
  geom_node_point(aes(color=regulation), size=4) +
  theme_void() +
  ggtitle("Largest Module (Walktrap)")
library(tidyverse)
library(ggrepel)
out_png <- "Figure2A_volcano_NRA_vs_NRB.png"
genes_to_label <- c("SH3BP2", "RASAL2","C15orf40","PRTN3",
                    "ISG15","PRF1","SF3B1")
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins.xlsx"))
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, x)
  x2 <- gsub(",", "", as.character(x2))
  x2 <- gsub("\\s+", "", x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
df <- df %>%
  mutate(
    Fold_Change_raw = Fold_Change,
    P_value_raw = P_value,
    Fold_Change = clean_num(Fold_Change),
    P_value = clean_num(P_value)
  )
bad_fc <- df %>% filter(is.na(Fold_Change) & !is.na(Fold_Change_raw))
bad_p  <- df %>% filter(is.na(P_value) & !is.na(P_value_raw))
if(nrow(bad_fc)>0){
  message("Note: Fold_Change could not be converted to numeric for these rows; check raw content (Fold_Change_raw column)::")
  print(bad_fc %>% select(Protein_ID, Gene_Name, Fold_Change_raw) %>% head(50))
}
if(nrow(bad_p)>0){
  message("Note: P_value could not be converted to numeric for these rows; check raw content (P_value_raw column)::")
  print(bad_p %>% select(Protein_ID, Gene_Name, P_value_raw) %>% head(50))
}
df <- df %>%
  mutate(
    log2FC = ifelse(is.na(Fold_Change) | Fold_Change <= 0, NA, log2(Fold_Change)),
    negLog10P = ifelse(is.na(P_value) | P_value <= 0, NA, -log10(P_value))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
df <- df %>%
  mutate(
    sig = case_when(
      !is.na(Fold_Change) & Fold_Change >= fc_up_thresh & !is.na(P_value) & P_value < p_thresh  ~ "Up",
      !is.na(Fold_Change) & Fold_Change <= fc_down_thresh & !is.na(P_value) & P_value < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = Gene_Name %in% genes_to_label
  )
plot_df <- df %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.8) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.4) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.4) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.5, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(data = filter(plot_df, is_label),
                  aes(label = Gene_Name),
                  size = 3.5,
                  box.padding = 0.3,
                  point.padding = 0.4,
                  segment.size = 0.35,
                  max.overlaps = 100) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot: NR-A vs NR-B (Non-Responder, post vs pre)",
    subtitle = paste0("Significance thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, "; Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    panel.grid.minor = element_blank()
  )
n_up <- sum(df$sig=="Up", na.rm=TRUE)
n_down <- sum(df$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)-0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)+0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 8, height = 6, dpi = 600)
p
out_png <- "Figure2B_volcano_metab_NRA_vs_NRB.png"
dfm <- read_excel(file.path(INPUT_DIR, "Diff_Metabolites.xlsx"))
label_names <- c(
  "Uracil",
  "Tetramethylammonium cation",
  "D-Desthiobiotin",
  "Linoleic acid",
  "1-Palmitoyl-2-linoleoyl-sn-glycero-3-phosphocholine",
  "Fa 18:2+2o",
  "PE 36:2",
  "Palmitoyl-L-carnitine"
)
find_col <- function(possible_names, df){
  found <- intersect(possible_names, colnames(df))
  if(length(found)==0) return(NA_character_)
  return(found[1])
}
fc_col <- find_col(c("Fold Change","Fold_Change","FoldChange","Fold Change (R-A/R-B)","FoldChange(R-A/R-B)"), dfm)
p_col  <- find_col(c("Pvalue","P_value","P-value","Pvalue","P-value (R-A vs R-B)"), dfm)
name_col <- find_col(c("Metabolite Name","Metabolite_Name","MetaboliteName","Metabolite","Name"), dfm)
if(is.na(fc_col) | is.na(p_col) | is.na(name_col)){
  stop("Required columns not found; ensure header includes 'Fold Change', Pvalue, Metabolite Name  etc. Current header:
\n", paste(colnames(dfm), collapse = ", "))
}
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, as.character(x))
  x2 <- gsub(",", "", x2)
  x2 <- gsub("\\s+", " ", x2)
  x2 <- trimws(x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
dfm <- dfm %>%
  mutate(
    MetName = as.character(!!sym(name_col)),
    FoldChange = clean_num(!!sym(fc_col)),
    Pvalue = clean_num(!!sym(p_col))
  )
dfm <- dfm %>%
  mutate(
    FoldChange_correct = 1 / FoldChange
  )
dfm <- dfm %>%
  mutate(FoldChange = FoldChange_correct) %>%
  select(-FoldChange_correct)
dfm <- dfm %>%
  mutate(
    log2FC = ifelse(is.na(FoldChange) | FoldChange <= 0, NA, log2(FoldChange)),
    negLog10P = ifelse(is.na(Pvalue) | Pvalue <= 0, NA, -log10(Pvalue))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
dfm <- dfm %>%
  mutate(MetName_trim = trimws(MetName))
label_names_trim <- trimws(label_names)
found_labels <- intersect(label_names_trim, unique(dfm$MetName_trim))
not_found_labels <- setdiff(label_names_trim, found_labels)
if(length(not_found_labels)>0){
  message("Note: metabolites to annotate were not found (check naming/whitespace/special characters):")
  message(paste(not_found_labels, collapse = "\n"))
}
dfm <- dfm %>%
  mutate(
    sig = case_when(
      !is.na(FoldChange) & FoldChange >= fc_up_thresh & !is.na(Pvalue) & Pvalue < p_thresh  ~ "Up",
      !is.na(FoldChange) & FoldChange <= fc_down_thresh & !is.na(Pvalue) & Pvalue < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = MetName_trim %in% label_names_trim,
    label_text = ifelse(is_label, MetName_trim, NA_character_)
  )
plot_df <- dfm %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.6) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.35) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.35) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.6, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(
    data = filter(plot_df, is_label),
    aes(label = label_text),
    size = 3.0,
    box.padding = 0.5,
    point.padding = 0.6,
    min.segment.length = 0,
    segment.size = 0.35,
    max.overlaps = Inf,
    force = 2,
    force_pull = 1,
    max.time = 5,
    max.iter = 2000,
    direction = "both",
    nudge_y = 0.2
  ) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot (Metabolites): NR-A vs NR-B (Non-Responder)",
    subtitle = paste0("Thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, "; Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )
n_up <- sum(dfm$sig=="Up", na.rm=TRUE)
n_down <- sum(dfm$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)+0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)-0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 8, height = 6, dpi = 600)
p
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(magrittr)
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins_heatmap.xlsx"))
out_png <- "Figure2C_heatmap_ordered_modules.png"
pre_pattern  <- "B-NR"
post_pattern <- "A-NR"
modules <- list(
  "Interferon_Antiviral" = c(
    "ISG15","IFITM3","MX2","BST2","IFI30"
  ),
  "T_NK_Cytotoxicity" = c(
    "PRF1","GZMM","ITGAX","LCP1","LSP1",
    "LILRB1","LILRB2","CD14","SIGLEC5"
  ),
  "Neutrophil_Activation_Degranulation" = c(
    "PADI4","ELANE","PRTN3","FCAR","CYBA",
    "NCF1","RNASE2","PGLYRP1","LGALS3"
  ),
  "RNA_Processing_Spliceosome" = c(
    "SF3B1","RBM39","SRSF11","NUP98"
  ),
  "Cell_Proliferation_Signaling" = c(
    "RASAL2","SH3BP2","CABLES1",
    "RASAL3","RASGRP4"
  ),
  "Barrier_and_Tight_Junction" = c(
    "TJP2","ITGA4","VCAN"
  ),
  "Neuroendocrine_Response" = c(
    "TJP2","NRGN","C15orf40"
  ),
  "DNA_Repair_Homologous_Recombination" = c(
    "RAD21","XRCC5","RAD50","PRKDC","ATM","TOP1","TOP2B"
  )
)
row_order <- unlist(modules, use.names = FALSE)
row_order <- unique(row_order)
all_cols <- colnames(df)
pre_cols  <- grep(pre_pattern, all_cols, value = TRUE)
post_cols <- grep(post_pattern, all_cols, value = TRUE)
if(length(pre_cols)==0 && length(post_cols)==0){
  stop("Could not identify any sample columns. Check whether sample names contain ''", pre_pattern, "' or '", post_pattern, "'。Example column names in current data frame:\n",
       paste(head(all_cols,50), collapse = ", "))
}
sample_cols <- c(pre_cols, post_cols)
message("Pre (before-treatment) columns found: ", length(pre_cols), "; Post (after-treatment) columns: ", length(post_cols))
if(!"Gene_Name" %in% colnames(df)){
  stop("Data frame has no 'Gene_Name'  column; please check your data header.")
}
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows)>0){
  message("Note: the following proteins were not found (check naming/case/aliases):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows)==0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
scale_rows <- function(m){
  t( scale( t(m), center = TRUE, scale = TRUE ) )
}
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod)==0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
if(!requireNamespace("RColorBrewer", quietly = TRUE)) install.packages("RColorBrewer")
library(RColorBrewer)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
if(length(base_pal) < nmods){
  pal_use <- colorRampPalette(base_pal)(nmods)
} else {
  pal_use <- base_pal[1:nmods]
}
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]NR[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
post_cols_raw <- grep("^\\s*A[-_ ]NR[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
if(length(pre_cols_raw)==0)  pre_cols_raw  <- grep("B-NR", all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep("A-NR", all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0) return(NA_integer_)
    return(as.integer(m))
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
if(!all(is.na(pre_idx))){
  pre_ordered <- pre_cols_raw[order(pre_idx, na.last = TRUE)]
} else {
  pre_ordered <- pre_cols_raw
}
if(!all(is.na(post_idx))){
  post_ordered <- post_cols_raw[order(post_idx, na.last = TRUE)]
} else {
  post_ordered <- post_cols_raw
}
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected)>0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
col_group <- ifelse(grepl("^\\s*B[-_ ]NR", colnames(expr_z)), "Before", "After")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Before", "After")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Before = "#6BAED6", After = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Before and After Treatment)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "z-score", legend_height = unit(4, "cm"))
)
png(out_png, width = 2200, height = 1600, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
out_png <- "Figure1C_heatmap_winsor_zscore.png"
pre_pattern  <- "B-R"
post_pattern <- "A-R"
p_lower <- 0.05
p_upper <- 0.95
modules <- list(
  "ECM_remodeling" = c("MGP","LTBP2","ELN","PCOLCE2","BMP1"),
  "Growth_factor"   = c("IGF1","IGF2","IGFBP5","BDNF"),
  "Cold_shock"      = c("RBM3","CIRBP","YBX3","SUMO2"),
  "Inflammation_Neutrophil" = c("S100A9","DEFA3","PRTN3","BPI","FCGR3A"),
  "Innate_IFN"      = c("TRIM34","DAP","MASP2","C1QTNF3","CFHR1",
                        "XIAP","CBLB","ARRB2","TAX1BP1","STRADA"),
  "Metabolic_lipid" = c("LIPC","APOA4","PON3","ADH1A","PLA1A","DEGS1","PEMT","LPGAT1","SQOR","VAT1"),
  "Cytoskeleton_Adhesion" = c("DST","NF2","FHL1","CSRP1","MYO5B","MYO1F","TES"),
  "RNA_protein_processing" = c("PCNP","PDAP1","TMEM263","FKBP3","EIF4A3","MINPP1","DNAJC5","TMX4"),
  "Apolipoprotein_lipid_transport" = c("APOA4","PON3","LIPC")
)
row_order <- unique(unlist(modules, use.names = FALSE))
if(!exists("df")) stop("Data frame 'df' not found. Load data into 'df' first, including Gene_Name and sample columns.")
if(!"Gene_Name" %in% colnames(df)) stop("df must contain 'Gene_Name'  column.")
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
post_cols_raw <- grep("^\\s*A[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
if(length(pre_cols_raw)==0) pre_cols_raw <- grep(pre_pattern, all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep(post_pattern, all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0 || nchar(m)==0) return(NA_integer_)
    as.integer(m)
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
pre_ordered  <- if(!all(is.na(pre_idx))) pre_cols_raw[order(pre_idx, na.last = TRUE)] else pre_cols_raw
post_ordered <- if(!all(is.na(post_idx))) post_cols_raw[order(post_idx, na.last = TRUE)] else post_cols_raw
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected) > 0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows) > 0){
  message("Note: the following proteins were not found (excluded from heatmap):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows) == 0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
winsorized_row_z <- function(mat, p_lower = 0.05, p_upper = 0.95, na.rm = TRUE){
  if(!is.matrix(mat)) mat <- as.matrix(mat)
  nr <- nrow(mat); nc <- ncol(mat)
  out <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(mat), colnames(mat)))
  for(i in seq_len(nr)){
    r <- mat[i, ]
    q_low  <- as.numeric(quantile(r, probs = p_lower, na.rm = na.rm, names = FALSE, type = 7))
    q_high <- as.numeric(quantile(r, probs = p_upper, na.rm = na_rm <- na.rm, names = FALSE, type = 7))
    if(all(is.na(r))){
      out[i, ] <- NA_real_
      next
    }
    r_w <- r
    r_w[!is.na(r_w) & r_w < q_low]  <- q_low
    r_w[!is.na(r_w) & r_w > q_high] <- q_high
    mu <- mean(r_w, na.rm = na.rm)
    s  <- sd(r_w, na.rm = na.rm)
    if(is.na(s) || s == 0){
      out[i, ] <- 0
    } else {
      out[i, ] <- (r_w - mu) / s
    }
  }
  return(out)
}
expr_z <- winsorized_row_z(as.matrix(expr_mat), p_lower = p_lower, p_upper = p_upper)
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod) == 0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
pal_use <- if(length(base_pal) < nmods) colorRampPalette(base_pal)(nmods) else base_pal[1:nmods]
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Pre", "Post")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Pre","Post")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Pre = "#6BAED6", Post = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "z-score_winsor",
  col = colorRamp2(c(-3,0,3), c("navy","white","firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Pre then Post)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "z-score (winsorized)", legend_height = unit(4, "cm"))
)
png(out_png, width = 2600, height = 1800, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
out_png <- "Figure1C_heatmap_ordered_modules_robustZ.png"
pre_pattern  <- "B-R"
post_pattern <- "A-R"
row_order <- unique(unlist(modules, use.names = FALSE))
if(!exists("df")) stop("Data frame 'df' not found; load data into variable 'df' first (include Gene_Name and sample columns).")
if(!"Gene_Name" %in% colnames(df)) stop("Data frame 'df' must contain 'Gene_Name'  column.")
all_cols <- colnames(df)
pre_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
post_cols_raw <- grep("^\\s*A[-_ ]R[-_ ]?\\d", all_cols, value = TRUE)
if(length(pre_cols_raw)==0)  pre_cols_raw  <- grep(pre_pattern, all_cols, value = TRUE)
if(length(post_cols_raw)==0) post_cols_raw <- grep(post_pattern, all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0 || nchar(m)==0) return(NA_integer_)
    return(as.integer(m))
  })
}
pre_idx  <- extract_index(pre_cols_raw)
post_idx <- extract_index(post_cols_raw)
if(!all(is.na(pre_idx)))  pre_ordered  <- pre_cols_raw[order(pre_idx, na.last = TRUE)] else pre_ordered  <- pre_cols_raw
if(!all(is.na(post_idx))) post_ordered <- post_cols_raw[order(post_idx, na.last = TRUE)] else post_ordered <- post_cols_raw
desired_sample_cols <- c(pre_ordered, post_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected) > 0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows) > 0){
  message("Note: the following proteins were not found (check naming/case/aliases):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows) == 0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
robust_row_z <- function(mat, constant = 1.4826){
  if(!is.matrix(mat)) mat <- as.matrix(mat)
  nr <- nrow(mat); nc <- ncol(mat)
  out <- matrix(NA_real_, nrow = nr, ncol = nc, dimnames = list(rownames(mat), colnames(mat)))
  for(i in seq_len(nr)){
    r <- mat[i, ]
    r_med <- median(r, na.rm = TRUE)
    r_mad <- mad(r, constant = constant, na.rm = TRUE)
    if(is.na(r_mad) || r_mad == 0){
      out[i, ] <- 0
    } else {
      out[i, ] <- (r - r_med) / r_mad
    }
  }
  return(out)
}
expr_z <- robust_row_z(as.matrix(expr_mat), constant = 1.4826)
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod) == 0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
pal_use <- if(length(base_pal) < nmods) colorRampPalette(base_pal)(nmods) else base_pal[1:nmods]
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Pre", "Post")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Pre", "Post")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c(Pre = "#6BAED6", Post = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "robust_z",
  col = colorRamp2(c(-3, 0, 3), c("navy", "white", "firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Pre then Post)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "robust z-score", legend_height = unit(4, "cm"))
)
png(out_png, width = 2600, height = 1800, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
library(tidyverse)
library(ggrepel)
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins.xlsx"))
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
required <- c("tidyverse","clusterProfiler","org.Hs.eg.db","ggrepel")
to_install <- required[!required %in% installed.packages()[,"Package"]]
if(length(to_install)>0){
  message("Installing dependencies: ", paste(to_install, collapse=", "))
  install.packages(setdiff(to_install, c("clusterProfiler","org.Hs.eg.db")))
  if(!"clusterProfiler" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
  }
  if(!"org.Hs.eg.db" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
  }
}
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)
library(dplyr)
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
arrange <- dplyr::arrange
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
p_thresh <- 0.05
target_keywords <- c("Ras signaling pathway","Natural killer cell mediated cytotoxicity","Tight junction","Vibrio cholerae infection","linoleic acid metabolism","spliceosome","Ribosome","mRNA surveillance pathway","Nucleocytoplasmic transport","Homologous Recombination","Non-homologous end-joining")
topN <- 10
df2 <- df %>%
  mutate(Fold_Change = as.numeric(Fold_Change),
         P_value = as.numeric(P_value))
up_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                               Fold_Change >= fc_up_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
down_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                                 Fold_Change <= fc_down_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
message("Up genes (n): ", length(up_genes_sym), "; Down genes (n): ", length(down_genes_sym))
sym2entrez <- function(symbols){
  if(length(symbols)==0) return(character(0))
  mapped <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  if(nrow(mapped)==0){
    warning("Could not map any SYMBOL to ENTREZID (check gene name format)")
    return(character(0))
  }
  unmapped <- setdiff(symbols, mapped$SYMBOL)
  if(length(unmapped)>0) message("Example of unmapped genes: ", paste(head(unmapped, 20), collapse=", "))
  return(unique(mapped$ENTREZID))
}
up_entrez   <- sym2entrez(up_genes_sym)
down_entrez <- sym2entrez(down_genes_sym)
kegg_up <- NULL; kegg_down <- NULL
if(length(up_entrez) >= 3){
  kegg_up <- enrichKEGG(gene = up_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_up <- as.data.frame(kegg_up)
} else {
  message("Up-regulated gene count: < 3，Skipping up-regulated KEGG enrichment.")
}
if(length(down_entrez) >= 3){
  kegg_down <- enrichKEGG(gene = down_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_down <- as.data.frame(kegg_down)
} else {
  message("Down-regulated gene count: < 3，Skipping down-regulated KEGG enrichment.")
}
if((is.null(kegg_up) || nrow(kegg_up)==0) && (is.null(kegg_down) || nrow(kegg_down)==0)){
  stop("No significant KEGG pathways found in up/down gene sets (or too few samples).")
}
collect_terms <- function(kdf, label){
  if(is.null(kdf) || nrow(kdf)==0) return(tibble())
  kdf2 <- kdf %>%
    dplyr::mutate(
      Description = as.character(Description),
      p.adjust = ifelse(is.na(p.adjust), pvalue, p.adjust)
    ) %>%
    dplyr::arrange(p.adjust)
  sig_terms <- kdf2 %>%
    dplyr::filter(p.adjust < 0.1) %>%
    pull(Description)
  matched <- unique(unlist(lapply(target_keywords, function(k)
    kdf2$Description[grepl(k, kdf2$Description, ignore.case = TRUE)])))
  sel_terms <- unique(c(sig_terms, matched))
  kdf2 %>%
    dplyr::filter(Description %in% sel_terms) %>%
    dplyr::mutate(Direction = label) %>%
    dplyr::select(ID, Description, Count, GeneRatio, pvalue, p.adjust, Direction)
}
up_df_plot <- collect_terms(kegg_up, "Up")
down_df_plot <- collect_terms(kegg_down, "Down")
plot_df <- bind_rows(up_df_plot, down_df_plot)
if(nrow(plot_df)==0) stop("No pathways selected from up/down enrichment (keywords may not match, or topN too small).")
plot_df <- plot_df %>%
  mutate(plot_val = -log10(p.adjust + 1e-100),
         plot_val = if_else(Direction == "Down", -plot_val, plot_val),
         shortDesc = Description)
plot_df <- plot_df %>%
  mutate(abs_val = abs(plot_val))
up_order <- plot_df %>%
  filter(Direction == "Up") %>%
  arrange(plot_val) %>%
  pull(Description) %>%
  unique()
down_order <- plot_df %>%
  filter(Direction == "Down") %>%
  arrange(desc(plot_val)) %>%
  pull(Description) %>%
  unique()
final_order <- c(up_order, down_order)
plot_df$Description <- factor(plot_df$Description, levels = final_order)
is_target <- sapply(plot_df$Description, function(d) any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE))))
plot_df$highlight <- ifelse(is_target, "target", plot_df$Direction)
plot_df$highlight <- factor(plot_df$highlight, levels = c("target","Up","Down"))
plot_df <- plot_df %>% arrange(Description, desc(plot_val))
library(ggplot2)
theme_set(theme_minimal(base_size = 12))
plot_df$Direction <- factor(plot_df$Direction, levels = c("Up","Down"))
fill_colors <- c("Up" = "#F39B7F", "Down" = "#3A8FB7")
p <- ggplot(plot_df, aes(x = Description, y = plot_val, fill = Direction)) +
  geom_col(width = 0.8, color = "black", size = 0.15) +
  coord_flip() +
  scale_fill_manual(values = fill_colors) +
  labs(
    x = NULL,
    y = expression(-log[10](p.adjust)),
    title = "KEGG enrichment (Non-responder NR-A vs NR-B) - butterfly"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    legend.title = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  ) +
  geom_hline(yintercept = 0, color = "black", size = 0.4) +
  scale_y_continuous(
    limits = c(-max(abs(plot_df$plot_val)) * 1.15,
               max(abs(plot_df$plot_val)) * 1.15),
    breaks = pretty(c(-max(abs(plot_df$plot_val)),
                      max(abs(plot_df$plot_val)))),
    labels = function(x) abs(x)
  )
is_target <- sapply(plot_df$Description, function(d)
  any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE)))
)
y_labels <- levels(plot_df$Description)
y_labels_colored <- ifelse(
  is_target[match(y_labels, plot_df$Description)],
  paste0("<b style='color:#E64B35;'>", y_labels, "</b>"),
  y_labels
)
p <- p +
  scale_x_discrete(labels = y_labels_colored) +
  theme(
    axis.text.y = element_markdown(size = 10)
  )
print(p)
ggsave("Figure2D_KEGG_butterfly.png", p, width = 10, height = max(3, 0.35 * length(unique(plot_df$Description))), dpi = 600)
message("Saved: Figure2D_KEGG_butterfly.png")
pkgs_cran <- c("tidyverse","msigdbr","GSVA","matrixStats","ggpubr")
pkgs_bioc  <- c("clusterProfiler","org.Hs.eg.db")
install_if_missing <- function(pkgs, bioc=FALSE){
  for(p in pkgs){
    if(!suppressWarnings(requireNamespace(p, quietly = TRUE))){
      if(!bioc){
        install.packages(p, repos = "https://cloud.r-project.org")
      } else {
        if(!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
        BiocManager::install(p, update = FALSE, ask = FALSE)
      }
    }
  }
}
install_if_missing(pkgs_cran, bioc = FALSE)
install_if_missing(pkgs_bioc, bioc = TRUE)
library(tidyverse)
library(msigdbr)
library(GSVA)
library(matrixStats)
library(clusterProfiler)
library(org.Hs.eg.db)
if(!"Gene_Name" %in% colnames(df)) stop("df  does not contain 'Gene_Name'  column; please check.")
all_cols <- colnames(df)
sample_cols <- unique(c(
  grep("^\\s*A[-_ ]?NR", all_cols, value = TRUE, perl = TRUE),
  grep("^\\s*B[-_ ]?NR", all_cols, value = TRUE, perl = TRUE)
))
if(length(sample_cols) == 0) stop("No sample columns starting with A-NR or B-NR found; check column name format. Example:", paste(head(all_cols,40), collapse = ", "))
df2 <- df %>%
  mutate(Gene_Name = as.character(Gene_Name)) %>%
  mutate(Gene_Name = trimws(Gene_Name)) %>%
  mutate(Gene_Name = ifelse(Gene_Name == "" , NA, Gene_Name)) %>%
  filter(!is.na(Gene_Name))
removed_n <- nrow(df) - nrow(df2)
if(removed_n > 0) message("Note: removing ", removed_n, "  rows because Gene_Name is invalid.")
keep_cols <- c("Gene_Name", sample_cols)
df_sub <- df2 %>% dplyr::select(any_of(keep_cols))
clean_num <- function(x){
  x_chr <- as.character(x)
  x_chr[is.na(x_chr)] <- NA
  x_chr <- gsub(",", "", x_chr)
  x_chr <- gsub("\\s+", "", x_chr)
  x_chr[x_chr == ""] <- NA
  suppressWarnings(as.numeric(x_chr))
}
for(col in sample_cols){
  if(col %in% colnames(df_sub)){
    df_sub[[col]] <- clean_num(df_sub[[col]])
  } else {
    warning("Expected sample columns missing:", col)
  }
}
expr_aggregated <- df_sub %>%
  group_by(Gene_Name) %>%
  summarise(across(all_of(sample_cols), ~ if(all(is.na(.))) NA_real_ else mean(., na.rm = TRUE)),
            .groups = "drop")
if(any(is.na(expr_aggregated$Gene_Name))){
  stop("Gene_Name still NA after aggregation; check data.")
}
expr_mat <- expr_aggregated %>%
  column_to_rownames(var="Gene_Name") %>%
  as.matrix()
if(any(duplicated(rownames(expr_mat)))) stop("Duplicate row names remain after aggregation; please check.")
if(any(is.na(rownames(expr_mat)))) stop("NA present in row names; please check.")
message("Expression matrix built: rows=", nrow(expr_mat), ", columns=", ncol(expr_mat))
target_names <- c(
  "KEGG_NATURAL_KILLER_CELL_MEDIATED_CYTOTOXICITY",
  "REACTOME_INTERFERON_SIGNALING",
  "KEGG_RAS_SIGNALING_PATHWAY",
  "KEGG_TIGHT_JUNCTION",
  "KEGG_RIBOSOME",
  "KEGG_SPLICEOSOME",
  "KEGG_HOMOLOGOUS_RECOMBINATION",
  "KEGG_LINOLEIC_ACID_METABOLISM"
)
m_df_c2 <- msigdbr(species="Homo sapiens", category="C2")
pathway_list_raw <- m_df_c2 %>%
  filter(gs_name %in% target_names) %>%
  dplyr::select(gs_name, gene_symbol)
detected <- rownames(expr_mat)
pathway_list <- split(pathway_list_raw$gene_symbol,
                      pathway_list_raw$gs_name) %>%
  lapply(function(genes){
    intersect(toupper(genes), toupper(detected)) |>
      (\(x) detected[match(x, toupper(detected))])()
  })
names(pathway_list) <- c(
  "NK cell cytotoxicity",
  "Interferon signaling",
  "Ras signaling",
  "Tight junction",
  "Ribosome",
  "Spliceosome",
  "Homologous recombination"
)
sapply(pathway_list, length)
run_gsva_safe <- function(expr_mat, pathway_list, method = "gsva", kcdf = "Gaussian",
                          min.sz = 1, max.sz = Inf, verbose = FALSE){
  if(!is.matrix(expr_mat)) stop("expr_mat must be a matrix.")
  if(!is.numeric(expr_mat)) storage.mode(expr_mat) <- "numeric"
  try_new <- function(){
    if(exists("gsvaParam", where = "package:GSVA") || exists("gsvaParam", mode="function")){
      if(verbose) message("Using gsvaParam() -> gsva(param) new API.")
      gp <- tryCatch(gsvaParam(expr_mat, pathway_list, method = method, kcdf = kcdf,
                               min.sz = min.sz, max.sz = max.sz),
                     error = function(e){
                       warning("gsvaParam() call failed: ", conditionMessage(e))
                       return(NULL)
                     })
      if(!is.null(gp)){
        res <- tryCatch(gsva(gp), error = function(e){
          warning("gsva(param) failed: ", conditionMessage(e)); NULL
        })
        if(!is.null(res)) return(as.matrix(res))
      }
    }
    return(NULL)
  }
  try_GSVAParameter <- function(){
    if(exists("GSVAParameter", where = "package:GSVA") || exists("GSVAParameter", mode="function")){
      if(verbose) message("Using GSVAParameter() -> gsva(expr, gset.idx.list, params=...) API.")
      params <- tryCatch(GSVAParameter(method = method, min.sz = min.sz, max.sz = max.sz, kcdf = kcdf),
                         error = function(e){
                           warning("GSVAParameter() construction failed: ", conditionMessage(e))
                           return(NULL)
                         })
      if(!is.null(params)){
        res <- tryCatch(gsva(expr_mat, gset.idx.list = pathway_list, params = params),
                        error = function(e){
                          warning("gsva(..., params=params) failed: ", conditionMessage(e))
                          return(NULL)
                        })
        if(!is.null(res)) return(as.matrix(res))
      }
    }
    return(NULL)
  }
  try_legacy <- function(){
    if(verbose) message("Trying legacy gsva(...) call (old API).")
    res <- tryCatch(gsva(expr = expr_mat, gset.idx.list = pathway_list, method = method,
                         kcdf = kcdf, min.sz = min.sz, max.sz = max.sz, verbose = verbose),
                    error = function(e){
                      warning("legacy gsva() failed: ", conditionMessage(e)); NULL
                    })
    if(!is.null(res)) return(as.matrix(res))
    return(NULL)
  }
  res <- try_new()
  if(is.null(res)) res <- try_GSVAParameter()
  if(is.null(res)) res <- try_legacy()
  if(is.null(res)){
    warning("All GSVA calls failed (probably due to GSVA API changes). Falling back to simple pathway scoring: mean z-score of genes in set per sample.")
    genes_all <- rownames(expr_mat)
    gene_med <- rowMedians(expr_mat, na.rm = TRUE)
    gene_mad <- apply(expr_mat, 1, mad, na.rm = TRUE)
    gene_mad[gene_mad == 0 | is.na(gene_mad)] <- apply(expr_mat, 1, sd, na.rm = TRUE)[gene_mad == 0 | is.na(gene_mad)]
    gene_mad[gene_mad == 0 | is.na(gene_mad)] <- 1
    expr_z_bygene <- (expr_mat - gene_med) / gene_mad
    res_mat <- matrix(NA_real_, nrow = length(pathway_list), ncol = ncol(expr_mat),
                      dimnames = list(names(pathway_list), colnames(expr_mat)))
    for(i in seq_along(pathway_list)){
      genes <- pathway_list[[i]]
      idx <- which(rownames(expr_mat) %in% genes)
      if(length(idx) == 0){
        idx <- which(toupper(rownames(expr_mat)) %in% toupper(genes))
      }
      if(length(idx) == 0){
        warning("No genes from pathway '", names(pathway_list)[i], "' found in expression matrix.")
        next
      }
      res_mat[i, ] <- colMeans(expr_z_bygene[idx, , drop = FALSE], na.rm = TRUE)
    }
    res <- res_mat
  }
  return(res)
}
gsva_res <- run_gsva_safe(expr_mat, pathway_list, method = "ssgsea", kcdf = "Gaussian", verbose = TRUE)
gsva_df <- as.data.frame(gsva_res)
gsva_df$Pathway <- rownames(gsva_res)
gsva_long <- gsva_df %>%
  pivot_longer(-Pathway, names_to = "Sample", values_to = "GSVA_score") %>%
  mutate(Group = ifelse(grepl("^A[-_]?NR", Sample), "NR-A", "NR-B")) %>%
  mutate(Patient = gsub("^[AB][-_]?NR[-_]?","", Sample))
test_res <- gsva_long %>%
  group_by(Pathway) %>%
  summarise(
    p_ttest = tryCatch(
      t.test(GSVA_score[Group=="NR-A"], GSVA_score[Group=="NR-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    ),
    p_wilcox = tryCatch(
      wilcox.test(GSVA_score[Group=="NR-A"], GSVA_score[Group=="NR-B"], paired=TRUE)$p.value,
      error = function(e) NA_real_
    )
  ) %>%
  mutate(FDR_t = p.adjust(p_ttest, method="fdr"),
         FDR_w = p.adjust(p_wilcox, method="fdr"))
merged_df <- gsva_long %>%
  left_join(test_res, by = "Pathway")
write.csv(merged_df, "Figure2E_GSVA_scores_and_stats_merged_expanded.csv", row.names = FALSE)
pathway_order <- names(pathway_list)
library(ggplot2)
library(ggpubr)
library(dplyr)
test_res_for_plot <- test_res %>%
  mutate(p_plot = ifelse(!is.na(FDR_w), FDR_w, p_wilcox)) %>%
  dplyr::select(Pathway, p_plot)
plot_data <- gsva_long %>%
  left_join(test_res_for_plot, by = "Pathway")
summary_df <- plot_data %>%
  group_by(Pathway, Group) %>%
  summarise(
    mean_score = mean(GSVA_score, na.rm = TRUE),
    sem = sd(GSVA_score, na.rm = TRUE) / sqrt(sum(!is.na(GSVA_score))),
    .groups = "drop"
  )
plot_data$Pathway <- factor(plot_data$Pathway, levels = names(pathway_list))
summary_df$Pathway <- factor(summary_df$Pathway, levels = names(pathway_list))
plot_single_pathway <- function(path_name){
  sub_data <- plot_data %>% filter(Pathway == path_name)
  sub_summary <- summary_df %>% filter(Pathway == path_name)
  pval <- unique(sub_data$p_plot)
  label <- ifelse(!is.na(pval),
                  paste0("p = ", formatC(pval, format = "e", digits = 2)),
                  "p = NA")
  ggplot() +
    geom_line(data = sub_data, aes(x = Group, y = GSVA_score, group = Patient),
              color = "grey50", linewidth = 0.3, alpha = 0.5) +
    geom_point(data = sub_data, aes(x = Group, y = GSVA_score),
               size = 2, alpha = 0.7, color = "black") +
    geom_bar(data = sub_summary, aes(x = Group, y = mean_score),
             stat = "identity", fill = "#87CEFA", width = 0.5, alpha = 0.7) +
    geom_errorbar(data = sub_summary,
                  aes(x = Group, ymin = mean_score - sem, ymax = mean_score + sem),
                  width = 0.1, color = "black") +
    theme_classic(base_size = 13) +
    labs(title = path_name, x = NULL, y = "GSVA score") +
    annotate("text", x = 1.5, y = max(sub_data$GSVA_score, na.rm = TRUE) * 1.05,
             label = label, size = 3.5, fontface = "italic") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_text(face = "bold"),
      axis.ticks.x = element_blank()
    )
}
plot_data$Group <- factor(plot_data$Group, levels = c("NR-B", "NR-A"))
summary_df$Group <- factor(summary_df$Group, levels = c("NR-B", "NR-A"))
plots <- lapply(plot_pathways, plot_single_pathway)
fig2E <- ggarrange(plotlist = plots,
                   ncol = 4, nrow = 2,
                   labels = LETTERS[1:5],
                   common.legend = FALSE)
fig2E
ggsave("Figure2E_GSVA_barplots.png", fig2E, width = 20, height = 8, dpi = 300)
ggsave("Figure2E_GSVA_barplots.pdf", fig2E, width = 20, height = 8, dpi = 300)
plot_data$Pathway <- factor(plot_data$Pathway, levels = pathway_order)
summary_df$Pathway <- factor(summary_df$Pathway, levels = pathway_order)
library(ggplot2)
library(ggpubr)
library(dplyr)
summary_df <- gsva_long %>%
  group_by(Pathway, Group) %>%
  summarise(
    mean_score = mean(GSVA_score, na.rm = TRUE),
    sem = sd(GSVA_score, na.rm = TRUE) / sqrt(sum(!is.na(GSVA_score))),
    .groups = "drop"
  )
plot_data <- gsva_long
plot_data$Pathway <- factor(plot_data$Pathway, levels = names(pathway_list))
summary_df$Pathway <- factor(summary_df$Pathway, levels = names(pathway_list))
test_res_for_plot <- test_res %>%
  mutate(p_plot = ifelse(!is.na(FDR_w), FDR_w, p_wilcox)) %>%
  select(Pathway, p_plot)
plot_data <- plot_data %>%
  left_join(test_res_for_plot, by = "Pathway")
plot_data$Group <- factor(plot_data$Group, levels = c("R-B", "R-A"))
summary_df$Group <- factor(summary_df$Group, levels = c("R-B", "R-A"))
plot_single_pathway <- function(path_name){
  sub_data <- plot_data %>% filter(Pathway == path_name)
  sub_summary <- summary_df %>% filter(Pathway == path_name)
  pval <- unique(sub_data$p_plot)
  label <- ifelse(!is.na(pval),
                  paste0("p = ", formatC(pval, format = "e", digits = 2)),
                  "p = NA")
  ggplot() +
    geom_line(data = sub_data, aes(x = Group, y = GSVA_score, group = Patient),
              color = "grey50", linewidth = 0.3, alpha = 0.5) +
    geom_point(data = sub_data, aes(x = Group, y = GSVA_score),
               size = 2, alpha = 0.7, color = "black") +
    geom_bar(data = sub_summary, aes(x = Group, y = mean_score),
             stat = "identity", fill = "#87CEFA", width = 0.5, alpha = 0.7) +
    geom_errorbar(data = sub_summary,
                  aes(x = Group, ymin = mean_score - sem, ymax = mean_score + sem),
                  width = 0.1, color = "black") +
    theme_classic(base_size = 13) +
    labs(title = path_name, x = NULL, y = "GSVA score") +
    annotate("text", x = 1.5, y = max(sub_data$GSVA_score, na.rm = TRUE) * 1.05,
             label = label, size = 3.5, fontface = "italic") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      axis.text.x = element_text(face = "bold"),
      axis.ticks.x = element_blank()
    )
}
plot_pathways <- setdiff(names(pathway_list), "Notch signaling pathway")
plots <- lapply(plot_pathways, plot_single_pathway)
fig1E <- ggarrange(plotlist = plots,
                   ncol = 3, nrow = 2,
                   labels = LETTERS[1:length(plots)],
                   common.legend = FALSE)
fig1E
ggsave("Figure1E_GSVA_barplots_expanded.png", fig1E, width = 20, height = 8, dpi = 300)
ggsave("Figure1E_GSVA_barplots_expanded.pdf", fig1E, width = 20, height = 8, dpi = 300)
library(STRINGdb)
library(igraph)
library(dplyr)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=700)
up_genes <- c(
  "RASAL2", "UBR3", "NRGN", "C15orf40", "SH3BP2", "PRSS50",
  "CABLES1", "TJP2", "CCDC28B"
)
down_genes <- c(
  "PADI4", "FCAR", "ELANE", "CYBA", "PRTN3", "ICAM3", "CP",
  "P2RY13", "OS9", "DDX39A", "LGALS3", "ITIH3", "CR1", "IFITM3",
  "FBL", "ALOX5AP", "LILRB2", "RAD21", "SPI1", "LSP1", "GOLGA8M",
  "RNASE2", "IMPDH1", "NRM", "LCP1", "PGLYRP1", "ITGAX", "SF3B5",
  "CKAP4", "PADI2", "PRF1", "KDM1A", "MMP25", "MBD2", "ALS2CL",
  "THEMIS2", "TOP1", "BST2", "IFI30", "SIRPB1", "DKC1", "MYO5B",
  "SORL1", "NFAM1", "XRCC5", "GIMAP5", "LRRC25", "ERO1A", "SP100",
  "MX2", "RASSF2", "RNPS1", "SLFN5", "ADAM8", "RPA2", "SUN2",
  "DHX15", "RPL18A", "SNRPF", "GZMM", "NBR1", "SRSF11", "HP1BP3",
  "SIGLEC5", "TRIM28", "GPAT3", "SAMHD1", "LPCAT2", "SAP18",
  "ADGRE2", "NCF1", "BUD31", "FGL2", "GAR1", "CNPY2", "DRAM2",
  "SAFB", "PIGK", "PRPF8", "PML", "GPAA1", "FKBP2", "SNRNP40",
  "ARRB2", "SSRP1", "LUC7L2", "TXNDC12", "CTSZ", "TM7SF3",
  "TERF2", "RPS3", "NPM1", "SF3B3", "PLS1", "SYTL1", "NUP160",
  "ADAR", "EFHD2", "POFUT1", "DEK", "CEBPB", "POGLUT3", "FAM8A1",
  "PRKDC", "SNRPD3", "NUP155", "ISG15", "RETN", "BAZ1B", "RPL9",
  "NUP62", "LILRB1", "SLC11A1", "RPS4X", "MTA2", "LMBR1", "CNPY3",
  "MAGOH", "PDS5A", "ENY2", "POC5", "SF3B1", "DYNLT1", "GABPA",
  "SMARCA5", "ITGA4", "SF3A3", "RPL38", "RPL19", "ZC3H4",
  "SUPT16H", "RPS15A", "HNRNPM", "FMNL1", "BCLAF1", "RBM25",
  "PSPC1", "NPC2", "RPL35A", "NUP93", "NCBP1", "RASAL3", "RPS6",
  "SNU13", "AK4", "SOAT1", "FUCA1", "IMPDH2", "GRN", "PRPF19",
  "KCTD12", "NUP107", "ARHGAP9", "RPL27A", "CTSS", "GIMAP8",
  "RCE1", "RPS11", "CARHSP1", "CD14", "BRI3BP", "PARP1", "NAMPT",
  "NUDT21", "MRPS7", "NUP43", "RPS5", "RPL8", "RPL23", "MED14",
  "PIK3AP1", "AMBP", "RBM12B", "RPL21", "TMF1", "NUP98", "LPXN",
  "WBP11", "RBM8A", "RPS26", "NUP205", "RASGRP4", "HACD2",
  "RBM12", "TOP2B", "CPSF6", "OGFR", "SMARCD2", "RBM39",
  "NOP58", "TPR", "TPRG1L", "VCAN", "RECQL", "CMPK2", "ATM",
  "RPL5", "SLC25A44", "S100A10", "SAFB2", "CTBS", "GATB",
  "PIGU", "POGLUT1", "MTMR1", "CCAR2", "CYP2S1", "SCARB2",
  "TMC8", "RPS23", "NCKAP5L", "POLR2B", "SON", "GDAP2",
  "SEC11C", "SLC66A3", "NSUN5", "HNRNPH1", "RACK1", "MRPL28",
  "ACAD10", "SRP54", "TTC13", "LETMD1", "STK11IP", "CHERP",
  "CMAS", "COA1", "C11orf54", "GLG1", "MFSD5", "RMDN1",
  "CD22", "GTPBP4", "DBR1", "TOR1A", "DHRS1", "PHF1",
  "NSUN2", "NDUFAF7", "UBE2I", "RAD50", "RAPGEF6", "RNASET2",
  "HDHD5"
)
all_genes <- unique(c(up_genes, down_genes))
mapped_df <- string_db$map(data.frame(Gene=all_genes), "Gene", removeUnmappedRows = TRUE)
ppi_df <- string_db$get_interactions(mapped_df$STRING_id)
g <- graph_from_data_frame(
  d = data.frame(from = ppi_df$from, to = ppi_df$to, score = ppi_df$combined_score),
  directed = FALSE
)
V(g)$symbol <- mapped_df$Gene[match(V(g)$name, mapped_df$STRING_id)]
V(g)$regulation <- ifelse(V(g)$symbol %in% up_genes, "Up",
                          ifelse(V(g)$symbol %in% down_genes, "Down", "NA"))
tg <- as_tbl_graph(g)
ggraph(tg, layout = "fr") +
  geom_edge_link(alpha=.15) +
  geom_node_point(aes(color=regulation), size=4) +
  scale_color_manual(values=c("Up"="red", "Down"="blue", "NA"="grey")) +
  theme_void() +
  ggtitle("PPI Network of Differential Proteins (STRINGdb)")
centrality_df <- data.frame(
  Gene = V(g)$symbol,
  Degree = degree(g),
  Betweenness = betweenness(g),
  Closeness = closeness(g),
  Eigenvector = eigen_centrality(g)$vector,
  Regulation = V(g)$regulation
)
centrality_df$Score =
  scale(centrality_df$Degree) +
  scale(centrality_df$Betweenness) +
  scale(centrality_df$Closeness) +
  scale(centrality_df$Eigenvector)
hub_genes <- centrality_df %>% arrange(desc(Score)) %>% head(20)
write.csv(centrality_df, "PPI_Centrality_All.csv", row.names = FALSE)
write.csv(hub_genes, "PPI_Hub_Genes_Top20.csv", row.names = FALSE)
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
module_list <- split(V(g)$symbol, membership_vec)
module_df <- data.frame(
  Gene = V(g)$symbol,
  Module = membership_vec
)
write.csv(module_df, "All_Modules_Combined.csv", row.names = FALSE)
module_sizes <- sapply(module_list, length)
module_df <- data.frame(
  Module = names(module_sizes),
  Size = module_sizes
)
ggplot(module_df, aes(x=Module, y=Size)) +
  geom_col(fill="steelblue") +
  theme_classic() +
  ggtitle("Module Sizes (Walktrap)") +
  xlab("Module") + ylab("Gene Count")
convert_to_entrez <- function(x){
  bitr(x, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
}
top4 <- module_list[order(module_sizes, decreasing = TRUE)][1:4]
kegg_results <- list()
for(i in 1:4){
  eid <- convert_to_entrez(top4[[i]])
  ek <- enrichKEGG(
    gene = eid, organism = "hsa",
    pvalueCutoff = 0.05, qvalueCutoff = 0.2
  )
  kegg_results[[i]] <- ek
  write.csv(as.data.frame(ek), paste0("Top_Module_", i, "_KEGG.csv"), row.names = FALSE)
  print(
    dotplot(ek, showCategory=10) + ggtitle(paste0("Module ", i, " KEGG Enrichment"))
  )
}
largest_module <- top4[[1]]
sub_g <- induced_subgraph(g, vids = which(V(g)$symbol %in% largest_module))
ggraph(as_tbl_graph(sub_g), layout="fr") +
  geom_edge_link(alpha=.3) +
  geom_node_point(aes(color=regulation), size=4) +
  theme_void() +
  ggtitle("Largest Module (Walktrap)")
library(readxl)
protein_R_df <- read_excel(file.path(INPUT_DIR, "Figure1/Diff_Proteins.xlsx"))
meta_R_df <- read_excel(file.path(INPUT_DIR, "Figure1/Diff_Metabolites.xlsx"))
protein_NR_df <- read_excel(file.path(INPUT_DIR, "Figure2/Diff_Proteins.xlsx"))
meta_NR_df <- read_excel(file.path(INPUT_DIR, "Figure2/Diff_Metabolites.xlsx"))
clinical_df <- read_excel(file.path(INPUT_DIR, "clinical_data.xlsx"))
library(dplyr)
library(tibble)
res_prot <- protein_R_df %>%
  mutate(
    feature = Gene_Name,
    log2FC = log2(Fold_Change),
    type = "Protein"
  ) %>%
  select(feature, type, Fold_Change, log2FC, P_value, FDR)
res_meta <- meta_R_df %>%
  mutate(
    feature = ifelse(`Metabolite Name` == "" | is.na(`Metabolite Name`),
                     `Met ID`, `Metabolite Name`),
    log2FC = log2(`Fold Change`),
    type = "Metabolite"
  ) %>%
  select(feature, type, Fold_Change = `Fold Change`, log2FC,
         P_value = Pvalue, FDR)
res_meta_named <- res_meta %>%
  filter(!is.na(feature) & !grepl("^M\\d+", feature))
res_deg <- bind_rows(res_prot, res_meta_named)
nr_prot <- protein_NR_df %>%
  mutate(
    feature = Gene_Name,
    log2FC = log2(Fold_Change),
    type = "Protein"
  ) %>%
  select(feature, type, Fold_Change, log2FC, P_value, FDR)
nr_meta <- meta_NR_df %>%
  mutate(
    feature = ifelse(`Metabolite Name` == "" | is.na(`Metabolite Name`),
                     `Met ID`, `Metabolite Name`),
    log2FC = log2(`Fold Change`),
    type = "Metabolite"
  ) %>%
  select(feature, type, Fold_Change = `Fold Change`, log2FC,
         P_value = Pvalue, FDR)
nr_meta_named <- nr_meta %>%
  filter(!is.na(feature) & !grepl("^M\\d+", feature))
nonres_deg <- bind_rows(nr_prot, nr_meta_named)
res_deg %>% count(feature) %>% filter(n > 1)
nonres_deg %>% count(feature) %>% filter(n > 1)
inner_join(
  res_deg %>% count(feature) %>% filter(n > 1),
  nonres_deg %>% count(feature) %>% filter(n > 1),
  by = "feature"
)
collapse_dup <- function(df){
  df %>%
    group_by(feature, type) %>%
    summarise(
      Fold_Change = mean(Fold_Change, na.rm = TRUE),
      log2FC = mean(log2FC, na.rm = TRUE),
      P_value = min(P_value, na.rm = TRUE),
      FDR = min(FDR, na.rm = TRUE),
      .groups = "drop"
    )
}
res_deg2 <- collapse_dup(res_deg)
nonres_deg2 <- collapse_dup(nonres_deg)
merged_direction <- full_join(
  res_deg2 %>% select(feature, R_log2FC = log2FC),
  nonres_deg2 %>% select(feature, NR_log2FC = log2FC),
  by = "feature"
) %>%
  mutate(
    direction = case_when(
      !is.na(R_log2FC) & !is.na(NR_log2FC) &
        sign(R_log2FC) == sign(NR_log2FC) ~ "Same direction",
      !is.na(R_log2FC) & !is.na(NR_log2FC) &
        sign(R_log2FC) != sign(NR_log2FC) ~ "Opposite direction",
      !is.na(R_log2FC) & is.na(NR_log2FC)  ~ "Only R changed",
      is.na(R_log2FC) & !is.na(NR_log2FC)  ~ "Only NR changed",
      TRUE ~ "Unknown"
    )
  )
p_thresh <- 0.05
fc_up <- 1.5
fc_down <- 0.66
res_deg_sig <- res_deg2 %>%
  filter(
    P_value < p_thresh & (Fold_Change > fc_up | Fold_Change < fc_down)
  )
nonres_deg_sig <- nonres_deg2 %>%
  filter(
    P_value < p_thresh & (Fold_Change > fc_up | Fold_Change < fc_down)
  )
library(dplyr)
library(ggplot2)
library(VennDiagram)
library(ggpubr)
library(tidyr)
library(reshape2)
library(ggrepel)
library(ggvenn)
res_prot_sig <- res_deg_sig %>% filter(type=="Protein") %>% pull(feature)
nr_prot_sig  <- nonres_deg_sig %>% filter(type=="Protein") %>% pull(feature)
res_meta_sig <- res_deg_sig %>% filter(type=="Metabolite") %>% pull(feature)
nr_meta_sig  <- nonres_deg_sig %>% filter(type=="Metabolite") %>% pull(feature)
prot_list <- list(
  Responder = res_prot_sig,
  Non_responder = nr_prot_sig
)
ggvenn(prot_list, show_percentage = FALSE, fill_color = c("skyblue", "orange"))
meta_list <- list(
  Responder = res_meta_sig,
  Non_responder = nr_meta_sig
)
ggvenn(meta_list, show_percentage = FALSE, fill_color = c("lightgreen", "pink"))
library(dplyr)
library(ggplot2)
library(ggrepel)
merged_plot_df <- inner_join(
  res_deg_sig %>% select(feature, R_log2FC = log2FC, R_p = P_value),
  nonres_deg_sig %>% select(feature, NR_log2FC = log2FC, NR_p = P_value),
  by = "feature"
) %>%
  mutate(
    direction = case_when(
      R_log2FC > 0 & NR_log2FC > 0 ~ "Same Up",
      R_log2FC < 0 & NR_log2FC < 0 ~ "Same Down",
      R_log2FC > 0 & NR_log2FC < 0 ~ "R Up & NR Down",
      R_log2FC < 0 & NR_log2FC > 0 ~ "R Down & NR Up"
    ),
    max_abs_fc = pmax(abs(R_log2FC), abs(NR_log2FC))
  )
dir_colors <- c(
  "Same Up" = "#E64B35",
  "Same Down" = "#4DBBD5",
  "R Up & NR Down" = "#F39B7F",
  "R Down & NR Up" = "#91D1C2",
  "Only R changed" = "#7E6148",
  "Only NR changed" = "#8491B4",
  "Unknown" = "grey70"
)
label_df <- merged_plot_df %>%
  arrange(desc(max_abs_fc)) %>%
  slice(1:12)
p3B <- ggplot(merged_plot_df, aes(x=R_log2FC, y=NR_log2FC, color=direction, size=max_abs_fc)) +
  geom_point(alpha=0.8) +
  geom_vline(xintercept=0, linetype="dashed", color="grey50") +
  geom_hline(yintercept=0, linetype="dashed", color="grey50") +
  geom_text_repel(data=label_df, aes(label=feature),
                  size=3, max.overlaps=30, box.padding=0.4) +
  scale_color_manual(values=dir_colors) +
  scale_size(range = c(2,6)) +
  theme_bw(base_size=14) +
  theme(
    legend.position = "right",
    panel.grid = element_blank()
  ) +
  labs(
    x = "Responder log2FC",
    y = "Non-responder log2FC",
    color = "Direction"
  )
p3B
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(purrr)
extract_pairwise_log2fc <- function(df, type_label = c("Protein","Metabolite")) {
  stopifnot(is.data.frame(df))
  cols <- colnames(df)
  a_cols <- cols[grepl("^A-", cols)]
  if(length(a_cols) == 0) return(tibble(feature = character(), patient = character(), log2FC = numeric(), type = character()))
  res_list <- vector("list", length(a_cols))
  i <- 1
  for(a_col in a_cols){
    b_col <- sub("^A-", "B-", a_col)
    if(!b_col %in% cols) next
    patient_id <- a_col
    a_vals <- suppressWarnings(as.numeric(df[[a_col]]))
    b_vals <- suppressWarnings(as.numeric(df[[b_col]]))
    valid_idx <- which(!is.na(a_vals) & !is.na(b_vals) & b_vals > 0 & a_vals > 0)
    log2fc_vec <- rep(NA_real_, nrow(df))
    if(length(valid_idx) > 0){
      log2fc_vec[valid_idx] <- log2(a_vals[valid_idx] / b_vals[valid_idx])
    }
    res_list[[i]] <- tibble(
      feature = as.character(df$Gene_Name %||% df$`Metabolite Name` %||% df$`Met ID`),
      patient = patient_id,
      log2FC = log2fc_vec,
      type = type_label[1]
    )
    i <- i + 1
  }
  out <- bind_rows(res_list) %>% filter(!is.na(feature))
  return(out)
}
`%||%` <- function(a, b) if(!is.null(a)) a else b
protR_long <- extract_pairwise_log2fc(protein_R_df %>% mutate(Gene_Name = as.character(Gene_Name)),
                                      type_label = "Protein")
protNR_long <- extract_pairwise_log2fc(protein_NR_df %>% mutate(Gene_Name = as.character(Gene_Name)),
                                       type_label = "Protein")
meta_R_df <- meta_R_df %>%
  mutate(
    feature = ifelse(`Metabolite Name` == "" | is.na(`Metabolite Name`),
                     `Met ID`, `Metabolite Name`),
    log2FC = log2(`Fold Change`),
    type = "Metabolite"
  )%>%
  filter(!is.na(feature) & !grepl("^M\\d+", feature))
meta_NR_df <- meta_NR_df %>%
  mutate(
    feature = ifelse(`Metabolite Name` == "" | is.na(`Metabolite Name`),
                     `Met ID`, `Metabolite Name`),
    log2FC = log2(`Fold Change`),
    type = "Metabolite"
  )%>%
  filter(!is.na(feature) & !grepl("^M\\d+", feature))
metaR_df2 <- meta_R_df %>% mutate(
  `Metabolite Name` = ifelse(is.na(`Metabolite Name`) | `Metabolite Name` == "", `Met ID`, `Metabolite Name`)
)
metaNR_df2 <- meta_NR_df %>% mutate(
  `Metabolite Name` = ifelse(is.na(`Metabolite Name`) | `Metabolite Name` == "", `Met ID`, `Metabolite Name`)
)
metaR_long <- extract_pairwise_log2fc(metaR_df2 %>% mutate(`Metabolite Name` = as.character(`Metabolite Name`)),
                                      type_label = "Metabolite")
metaNR_long <- extract_pairwise_log2fc(metaNR_df2 %>% mutate(`Metabolite Name` = as.character(`Metabolite Name`)),
                                       type_label = "Metabolite")
long_all <- bind_rows(
  protR_long,
  protNR_long,
  metaR_long,
  metaNR_long
) %>%
  rename(feature = feature, patient = patient, log2FC = log2FC, type = type) %>%
  filter(!is.na(feature) & !is.na(patient)) %>%
  mutate(feature = as.character(feature), patient = as.character(patient), type = as.character(type))
message("long_all rows:", nrow(long_all), " unique features:", n_distinct(long_all$feature),
        " unique patients:", n_distinct(long_all$patient))
clin <- clinical_df %>% mutate(Number = as.character(Number))
long_all2 <- long_all %>% left_join(clin, by = c("patient" = "Number"))
matched_pct <- mean(!is.na(long_all2$`Baseline SALT`))
message("Matched clinical fields proportion among long rows: ", round(matched_pct*100,2), "%")
clin_vars <- c(
  "Age at first onset",
  "Disease duration",
  "Baseline SALT",
  "Reduction in SALT score at 3 months post-treatment",
  "Reduction in SALT score at 6 months post-treatment"
)
missing_clin <- setdiff(clin_vars, colnames(long_all2))
if(length(missing_clin) > 0) {
  stop("These clinical columns were not found in long_all2:", paste(missing_clin, collapse = ", "),
       "\nEnsure column names exactly match those in clinical_df (case-sensitive).")
}
library(purrr)
calc_cor_for_feature_var <- function(df_feature, varname){
  x <- df_feature$log2FC
  y <- df_feature[[varname]]
  ok <- which(!is.na(x) & !is.na(y))
  if(length(ok) < 3) return(tibble(r = NA_real_, p = NA_real_, n = length(ok)))
  ct <- cor.test(x[ok], y[ok], method = "pearson")
  tibble(r = unname(ct$estimate), p = ct$p.value, n = length(ok))
}
features <- sort(unique(long_all2$feature))
res_list <- vector("list", length(features))
for(i in seq_along(features)){
  feat <- features[i]
  df_f <- long_all2 %>% filter(feature == feat)
  out_vars <- map_df(clin_vars, function(v){
    tmp <- calc_cor_for_feature_var(df_f, v)
    tmp %>% mutate(feature = feat, clinical_var = v, type = unique(df_f$type)[1])
  })
  res_list[[i]] <- out_vars
}
cor_df_all <- bind_rows(res_list) %>%
  mutate(R2 = r^2, minuslog10p = -log10(p))
saveRDS(cor_df_all,  "cor_df_all.rds")
cor_df_all <- cor_df_all %>% filter(!is.na(p) & n >= 3)
top_list <- list()
for (v in clin_vars) {
  tmp <- cor_df_all %>%
    filter(clinical_var == v)
  top_prot <- tmp %>%
    filter(type == "Protein") %>%
    arrange(p) %>%
    slice_head(n = 5)
  top_meta <- tmp %>%
    filter(type == "Metabolite") %>%
    arrange(p) %>%
    slice_head(n = 5)
  top_list[[v]] <- bind_rows(top_prot, top_meta)
}
top_df_all <- bind_rows(top_list)
features_to_plot <- unique(top_df_all$feature)
bubble_df <- cor_df_all %>%
  filter(feature %in% features_to_plot)
feat_order <- top_df_all %>%
  group_by(feature) %>%
  summarise(min_p = min(p, na.rm = TRUE)) %>%
  arrange(min_p) %>%
  pull(feature)
bubble_df$feature <- factor(bubble_df$feature,
                            levels = rev(feat_order))
bubble_df$clinical_var <- factor(bubble_df$clinical_var, levels = clin_vars)
saveRDS(bubble_df, "bubble_df_fig3c.rds")
p_bubble <- ggplot(bubble_df, aes(x = clinical_var, y = feature)) +
  geom_point(aes(size = R2, color = minuslog10p, shape = type), alpha = 0.9) +
  scale_color_gradient(low = "blue", high = "red", na.value = "grey80") +
  scale_size_continuous(range = c(2, 8)) +
  scale_shape_manual(values = c(16, 17)) +
  theme_bw(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 25, hjust = 1),
    panel.grid = element_blank()
  ) +
  labs(x = NULL, y = NULL,
       color = expression(-log[10](p)),
       size = expression(R^2),
       shape = "Type",
       title = "Figure 3C — Correlation (per-feature change vs clinical variables)") +
  geom_vline(xintercept = seq_along(clin_vars) + 0.5, color = NA)
print(p_bubble)
write.csv(cor_df_all, "Figure3C_correlation_all_features.csv", row.names = FALSE)
message("Finished. Top features used for bubble plot: ", paste(feat_order, collapse = ", "))
library(dplyr)
library(ggplot2)
library(ggrepel)
library(purrr)
library(cowplot)
key_features <- c("XIAP", "PHIP", "LILRB1", "AMFR", "IFI30",
                  "JAK2","PDGFRB","SMAD4","GNAQ","Lichesterinic acid",
                  "Neochlorogenic acid")
plot_scatter_single <- function(df, feature_name, y_var){
  df_f <- df %>% filter(feature == feature_name)
  if(nrow(df_f) < 3) return(NULL)
  ok <- which(!is.na(df_f$log2FC) & !is.na(df_f[[y_var]]))
  if(length(ok) < 3) return(NULL)
  cor_test <- cor.test(df_f$log2FC[ok], df_f[[y_var]][ok], method = "pearson")
  r_val <- round(cor_test$estimate, 3)
  p_val <- formatC(cor_test$p.value, format = "e", digits = 2)
  ggplot(df_f, aes(x = log2FC, y = .data[[y_var]])) +
    geom_point(alpha = 0.8, size = 3, color = "#377EB8") +
    geom_smooth(method = "lm", se = TRUE, color = "red", linewidth = 0.8) +
    theme_bw(base_size = 12) +
    labs(
      title = paste0(feature_name, " vs ", y_var),
      x = "log2(Fold Change)",
      y = y_var,
      subtitle = paste0("Pearson r = ", r_val, ", p = ", p_val)
    ) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 11)
    )
}
y_vars <- c(
  "Reduction in SALT score at 3 months post-treatment",
  "Reduction in SALT score at 6 months post-treatment"
)
plot_list <- list()
for (feat in key_features) {
  for (yv in y_vars) {
    p <- plot_scatter_single(long_all2, feat, yv)
    if(!is.null(p)) plot_list[[paste(feat, yv)]] <- p
  }
}
fig3D <- plot_grid(plotlist = plot_list, ncol = 2, align = "hv")
print(fig3D)
ggsave("Figure3D_scatter.12.02.png", fig3D, width = 15, height = 65, dpi = 300, limitsize = FALSE)
library(patchwork)
library(fgsea)
library(msigdbr)
library(vegan)
library(GSVA)
library(patchwork)
library(fgsea)
library(msigdbr)
library(vegan)
library(GSVA)
library(ggforce)
library(pheatmap)
library(ggrepel)
library(dplyr)
library(tidyr)
library(ggplot2)
lm_fit <- lm(Delta_NonResponder ~ Delta_Responder, data = merged_results)
slope_est <- coef(lm_fit)[2]
slope_ci <- confint(lm_fit)[2, ]
pearson_r <- cor(merged_results$Delta_Responder, merged_results$Delta_NonResponder, method = "pearson")
slope_p <- summary(lm_fit)$coefficients[2, 4]
se_slope <- summary(lm_fit)$coefficients[2, 2]
t_slope1 <- (slope_est - 1) / se_slope
p_slope1 <- 2 * pt(abs(t_slope1), df = lm_fit$df.residual, lower.tail = FALSE)
shared_sig <- merged_results %>%
  left_join(res_R %>% select(Protein_ID, P.Value) %>% rename(P_R = P.Value), by = "Protein_ID") %>%
  left_join(res_NR %>% select(Protein_ID, P.Value) %>% rename(P_NR = P.Value), by = "Protein_ID") %>%
  mutate(is_shared = (P_R < 0.01) & (P_NR < 0.01) &
           sign(Delta_Responder) == sign(Delta_NonResponder))
merged_results_plot <- merged_results %>%
  left_join(shared_sig %>% select(Protein_ID, is_shared), by = "Protein_ID")
n_shared <- sum(merged_results_plot$is_shared, na.rm = TRUE)
merged_results_plot$abs_deviation <- abs(merged_results_plot$Delta_Responder - merged_results_plot$Delta_NonResponder)
top_deviate <- merged_results_plot %>% arrange(desc(abs_deviation)) %>% head(8) %>% pull(Protein_ID)
p_A <- ggplot(merged_results_plot, aes(x = Delta_Responder, y = Delta_NonResponder)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.7) +
  geom_smooth(method = "lm", se = TRUE, color = "#2196F3", fill = "#2196F3", alpha = 0.1, linewidth = 0.8) +
  geom_point(aes(color = is_shared), alpha = 0.6, size = 1.8) +
  scale_color_manual(values = c("TRUE" = "#FF9800", "FALSE" = "grey75"),
                     labels = c(paste0("Shared (nom.p<0.01, n=", n_shared, ")"), "Not shared"), name = "") +
  geom_text_repel(data = filter(merged_results_plot, Protein_ID %in% top_deviate),
                  aes(label = Gene_Name), size = 2.8, max.overlaps = 20, color = "black") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.3,
           label = sprintf("Pearson r = %.3f\nSlope = %.2f [%.2f, %.2f]\nH₀:β=1 p = %.3f",
                           pearson_r, slope_est, slope_ci[1], slope_ci[2], p_slope1),
           size = 3.5, fontface = "bold") +
  labs(x = expression(Delta~"Responder (Post − Pre, log"[2]~"FC)"),
       y = expression(Delta~"Non-Responder (Post − Pre, log"[2]~"FC)")) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 16))
ggsave("Fig3A_Delta_Scatter_Shared_V2.png", p_A, width = 8, height = 7.5, dpi = 300)
all_patients <- unique(sample_info$PatientID)
delta_mat_full <- matrix(NA, nrow = nrow(expr_matrix_log2), ncol = length(all_patients))
rownames(delta_mat_full) <- rownames(expr_matrix_log2)
colnames(delta_mat_full) <- as.character(all_patients)
for (pt in all_patients) {
  col_pre <- sample_info %>% filter(PatientID == pt, Time == "Pre") %>% pull(SampleID)
  col_post <- sample_info %>% filter(PatientID == pt, Time == "Post") %>% pull(SampleID)
  if (length(col_pre) == 1 && length(col_post) == 1) {
    delta_mat_full[, as.character(pt)] <- expr_matrix_log2[, col_post] - expr_matrix_log2[, col_pre]
  }
}
delta_t <- t(delta_mat_full)
delta_t <- delta_t[complete.cases(delta_t), ]
cat("PCA/PERMANOVA Number of patients used: :", nrow(delta_t), "(Expected 23)\n")
stopifnot(nrow(delta_t) == 23)
pca_res <- prcomp(delta_t, center = TRUE, scale. = FALSE)
var_explained <- round(summary(pca_res)$importance[2, ] * 100, 1)
sample_info_post <- sample_info[sample_info$Time == "Post", ]
pca_df <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  PatientID = rownames(delta_t),
  Group = sample_info_post$Group[match(rownames(delta_t),
                                       as.character(sample_info_post$PatientID))]
)
stopifnot(sum(is.na(pca_df$Group)) == 0)
cat("Group distribution:\n")
print(table(pca_df$Group))
d_eucl <- dist(delta_t, method = "euclidean")
set.seed(42)
pm_eucl <- adonis2(
  d_eucl ~ Group,
  data = pca_df,
  permutations = 9999,
  method = "euclidean"
)
cat("===== Panel B PERMANOVA (Euclidean) =====\n")
print(pm_eucl)
cat("R² =", round(pm_eucl$R2[1], 4), "\n")
cat("P   =", pm_eucl$`Pr(>F)`[1], "\n")
library(ggplot2)
library(scales)
r2_val <- round(pm_eucl$R2[1], 4)
p_val <- pm_eucl$`Pr(>F)`[1]
p_text <- ifelse(p_val < 0.001, "P < 0.001", paste0("P = ", round(p_val, 3)))
label_text <- paste0("PERMANOVA (Euclidean)\n",
                     "R² = ", r2_val, "\n",
                     p_text)
p_panelB <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 1, alpha = 0.8) +
  stat_ellipse(level = 0.80, linewidth = 0.8) +
  stat_summary(aes(shape = Group), fun = mean, size = 1, stroke = 1.5) +
  annotate("text",
           x = max(pca_df$PC1) * 0.95,
           y = max(pca_df$PC2) * 0.95,
           label = label_text,
           hjust = 1, vjust = 1,
           size = 3.8, lineheight = 1.3,
           color = "black") +
  scale_color_manual(values = c("NonResponder" = "#E64B35", "Responder" = "#4DBBD5")) +
  scale_shape_manual(values = c("NonResponder" = 17, "Responder" = 16)) +
  labs(
    x = paste0("PC1 (", var_explained[1], "%)"),
    y = paste0("PC2 (", var_explained[2], "%)"),
    color = "Group"
  ) +
  theme_bw(base_size = 14) +
  theme(legend.position = "bottom")
ggsave("Fig3B_PCA_PERMANOVA_fixed.pdf", p_panelB, width = 8, height = 6)
ggsave("Fig3B_PCA_PERMANOVA_fixed.png", p_panelB, width = 8, height = 6, dpi = 300)
write.csv(as.data.frame(pm_eucl), "Fig3B_PERMANOVA_euclidean.csv", row.names = TRUE)
res_interaction_full <- topTable(fit, coef = "Interaction_GxT", number = Inf, sort.by = "none") %>%
  tibble::rownames_to_column("Protein_ID")
top10_int <- res_interaction_full %>% arrange(P.Value) %>% head(10)
top10_labels <- top10_int %>% left_join(annot %>% select(Protein_ID, Gene_Name), by = "Protein_ID")
p_C1 <- ggplot(res_interaction_full, aes(x = logFC, y = -log10(P.Value))) +
  geom_point(color = "grey60", alpha = 0.5, size = 1.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.6) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.3,
           label = "Nominal p = 0.05\n(All FDR ≈ 0.99)", size = 3, color = "red", fontface = "italic") +
  geom_text_repel(data = top10_labels, aes(label = Gene_Name), size = 2.5, max.overlaps = 15) +
  labs(x = expression("log"[2]~"FC (Interaction)"), y = expression("-log"[10]~"(nominal p-value)")
       ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 14))
ks_test <- ks.test(res_interaction_full$P.Value, "punif")
expected_count <- nrow(res_interaction_full) / 10
p_C2 <- ggplot(data.frame(p = res_interaction_full$P.Value), aes(x = p)) +
  geom_histogram(binwidth = 0.1, fill = "#90CAF9", color = "white", boundary = 0) +
  geom_hline(yintercept = expected_count, linetype = "dashed", color = "red", linewidth = 0.8) +
  annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.3,
           label = sprintf("KS test D=%.3f\n(Expected uniform)", ks_test$statistic, ks_test$p.value),
           size = 3, fontface = "bold") +
  labs(x = "Interaction p-value", y = "Count") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", size = 14))
p_C <- p_C1 / p_C2 + plot_annotation(theme = theme(plot.title = element_text(face = "bold", size = 16)))
ggsave("Fig3C_Interaction_Volcano_KS_V2.png", p_C, width = 7, height = 7, dpi = 300)
id_map <- annot %>% select(Protein_ID, Gene_Name) %>% filter(!is.na(Gene_Name))
rank_vec <- res_interaction_full$t
names(rank_vec) <- res_interaction_full$Protein_ID
rank_vec_mapped <- rank_vec[names(rank_vec) %in% id_map$Protein_ID]
names(rank_vec_mapped) <- id_map$Gene_Name[match(names(rank_vec_mapped), id_map$Protein_ID)]
rank_df <- data.frame(symbol = names(rank_vec_mapped), t = rank_vec_mapped)
rank_df <- rank_df %>% group_by(symbol) %>% slice_max(abs(t), n = 1) %>% ungroup()
rank_vec_clean <- rank_df$t
names(rank_vec_clean) <- rank_df$symbol
rank_vec_clean <- sort(rank_vec_clean, decreasing = TRUE)
hallmark <- msigdbr(species = "Homo sapiens", category = "H") %>%
  split(x = .$gene_symbol, f = .$gs_name)
set.seed(42)
fgsea_res <- fgsea(pathways = hallmark, stats = rank_vec_clean, minSize = 10, maxSize = 500)
data.table::fwrite(fgsea_res, "Fig3D_GSEA_Hallmark_Results.csv")
cat("[OK] GSEAResults saved; leadingEdge column auto-collapsed to comma-separated string\n")
fgsea_top <- fgsea_res %>% arrange(pval) %>% head(15)
p_D1 <- ggplot(fgsea_top, aes(x = NES, y = reorder(pathway, NES), fill = NES)) +
  geom_col() +
  scale_fill_gradient2(low = "#2196F3", mid = "white", high = "#F44336", midpoint = 0, name = "NES") +
  geom_text(aes(label = sprintf("FDR=%.2f", padj)), hjust = -0.1, size = 2.5, color = "white", fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  labs(x = "Normalized Enrichment Score", y = "", title = "D1: GSEA (Hallmark)") +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 12))
clean_rn <- gsub("[^A-Za-z0-9_.\\-]", "_", rownames(expr_for_ssgsea))
if (any(duplicated(clean_rn))) clean_rn <- make.unique(clean_rn, sep = "_dup")
rownames(expr_for_ssgsea) <- clean_rn
ssgsea_param <- ssgseaParam(
  exprData = expr_for_ssgsea,
  geneSets = selected_pathways,
  minSize = 10, maxSize = 500, normalize = TRUE
)
set.seed(42)
ssgsea_res <- gsva(ssgsea_param, verbose = TRUE)
cat("[OK] ssGSEARun successful！ dimensions:", dim(ssgsea_res), "\n\n")
sample_ids <- colnames(ssgsea_res)
clinical_data <- tibble(SampleID = sample_ids) %>%
  mutate(
    parts = str_split(SampleID, "-", n = 3),
    tp_raw = map_chr(parts, ~ .x[1]),
    resp_raw = map_chr(parts, ~ .x[2]),
    pat_id = map_chr(parts, ~ .x[3]),
    Timepoint = case_when(tp_raw == "A" ~ "Post", tp_raw == "B" ~ "Pre"),
    Response = resp_raw,
    PatientID = pat_id
  ) %>%
  select(-parts, -tp_raw, -resp_raw, -pat_id) %>%
  filter(!is.na(Timepoint) & !is.na(Response) & !is.na(PatientID))
cat("[OK] Parsed ", nrow(clinical_data), " valid samples\n")
print(table(clinical_data$Timepoint, clinical_data$Response))
cat("\n")
ssgsea_long <- as.data.frame(ssgsea_res) %>%
  mutate(Pathway = rownames(.)) %>%
  pivot_longer(cols = -Pathway, names_to = "SampleID", values_to = "Score") %>%
  inner_join(clinical_data, by = "SampleID")
delta_df <- ssgsea_long %>%
  select(Pathway, PatientID, Response, Timepoint, Score) %>%
  pivot_wider(names_from = Timepoint, values_from = Score) %>%
  filter(!is.na(Pre) & !is.na(Post)) %>%
  mutate(Delta = Post - Pre)
cat("[OK] Successfully computed ", nrow(delta_df), " patient-pathway pairs of Δ values\n")
wilcox_results <- delta_df %>%
  group_by(Pathway) %>%
  do({
    r_vals <- .$Delta[.$Response == "R"]
    nr_vals <- .$Delta[.$Response == "NR"]
    if (length(r_vals) >= 2 && length(nr_vals) >= 2) {
      test <- wilcox.test(r_vals, nr_vals, exact = FALSE)
      data.frame(
        Pathway = .$Pathway[1],
        Mean_Delta_R = mean(r_vals), Mean_Delta_NR = mean(nr_vals),
        Diff_Mean = mean(r_vals) - mean(nr_vals),
        P_value = test$p.value,
        N_R = length(r_vals), N_NR = length(nr_vals)
      )
    } else {
      data.frame(Pathway = .$Pathway[1], Mean_Delta_R = NA_real_,
                 Mean_Delta_NR = NA_real_, Diff_Mean = NA_real_,
                 P_value = NA_real_, N_R = length(r_vals), N_NR = length(nr_vals))
    }
  }) %>%
  ungroup() %>%
  mutate(P_adj = p.adjust(P_value, method = "BH")) %>%
  arrange(P_value)
cat("[OK] WilcoxonTest complete; significant pathways: (P_adj<0.05):", sum(wilcox_results$P_adj < 0.05, na.rm = TRUE), "\n")
print(head(wilcox_results, 10))
write.csv(delta_df, "Fig3_ssGSEA_Delta_Values.csv", row.names = FALSE)
write.csv(wilcox_results, "Fig3_ssGSEA_Wilcoxon_Results.csv", row.names = FALSE)
cat("[OK] Results saved\n")
fgsea_top <- fgsea_res %>%
  arrange(pval) %>%
  head(15)
p_D1 <- ggplot(fgsea_top, aes(x = NES, y = reorder(pathway, NES), fill = NES)) +
  geom_col(width = 0.7) +
  scale_fill_gradient2(
    low = "#2196F3", mid = "white", high = "#F44336",
    midpoint = 0, name = "NES"
  ) +
  geom_text(
    aes(
      label = sprintf("FDR=%.2f", padj),
      color = ifelse(NES >= 0, "dark_text", "light_text")
    ),
    hjust = -0.1, size = 2.5, fontface = "bold"
  ) +
  scale_color_manual(
    values = c("dark_text" = "#333333", "light_text" = "white"),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.20))) +
  labs(x = "Normalized Enrichment Score", y = "", title = "GSEA (Hallmark)") +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    axis.text.y = element_text(size = 8),
    legend.position = "bottom"
  )
top6_pathways <- wilcox_results %>%
  filter(!is.na(P_adj)) %>%
  arrange(P_adj) %>%
  head(6) %>%
  pull(Pathway)
delta_plot_data <- delta_df %>%
  filter(Pathway %in% top6_pathways) %>%
  mutate(
    Pathway = factor(Pathway, levels = top6_pathways),
    Response = factor(Response, levels = c("R", "NR"))
  )
sig_labels <- wilcox_results %>%
  filter(Pathway %in% top6_pathways) %>%
  mutate(
    label = case_when(
      P_adj < 0.001 ~ "***",
      P_adj < 0.01  ~ "**",
      P_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  select(Pathway, label)
p_D2 <- ggplot(delta_plot_data, aes(x = Response, y = Delta, fill = Response)) +
  geom_boxplot(alpha = 0.4, outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.8) +
  geom_text(
    data = sig_labels,
    aes(x = 1.5, y = Inf, label = label),
    inherit.aes = FALSE,
    vjust = 1.5, size = 4, fontface = "bold"
  ) +
  scale_fill_manual(values = c("R" = "#E64B35", "NR" = "#4DBBD5")) +
  facet_wrap(~ Pathway, scales = "free_y", ncol = 3,
             labeller = labeller(Pathway = function(x) gsub("HALLMARK_", "", x))) +
  labs(x = "Response Group", y = expression(Delta ~ "ssGSEA Score (Post - Pre)"),
       title = "ssGSEA Pathway Δ (R vs NR)") +
  theme_bw(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 12),
    strip.text = element_text(size = 8, face = "italic"),
    legend.position = "none",
    axis.text.x = element_text(size = 9)
  )
p_panelD <- p_D1 / p_D2 + plot_layout(heights = c(1, 1.5))
ggsave("Fig3_PanelD_GSEA_ssGSEA.pdf", p_panelD, width = 12, height = 14)
ggsave("Fig3_PanelD_GSEA_ssGSEA_V2.png", p_panelD, width = 12, height = 14, dpi = 300)
if (any(fgsea_top$padj < 0.1)) {
  sig_pathways <- fgsea_top %>% filter(padj < 0.1) %>% head(3) %>% pull(pathway)
  pw_genes <- unlist(hallmark[sig_pathways])
  heatmap_proteins <- intersect(pw_genes, id_map$Gene_Name)
  heatmap_protein_ids <- id_map$Protein_ID[id_map$Gene_Name %in% heatmap_proteins]
  heatmap_protein_ids <- res_interaction_full %>%
    filter(Protein_ID %in% heatmap_protein_ids) %>%
    arrange(P.Value) %>% head(50) %>% pull(Protein_ID)
  cat("[OK] Panel E: From ", length(sig_pathways), " significant pathways, selected ", length(heatmap_protein_ids), " proteins(cap 50)\n")
} else {
  heatmap_protein_ids <- res_interaction_full %>% arrange(P.Value) %>% head(30) %>% pull(Protein_ID)
  cat("⚠️ GSEANo significant pathways; Panel E falls back to top-30 interaction-term proteins\n")
}
delta_mat_E <- matrix(NA, nrow = length(heatmap_protein_ids), ncol = length(all_patients))
rownames(delta_mat_E) <- heatmap_protein_ids
colnames(delta_mat_E) <- as.character(all_patients)
for (pt in all_patients) {
  col_pre <- sample_info %>% filter(PatientID == pt, Time == "Pre") %>% pull(SampleID)
  col_post <- sample_info %>% filter(PatientID == pt, Time == "Post") %>% pull(SampleID)
  if (length(col_pre) == 1 && length(col_post) == 1) {
    delta_mat_E[, as.character(pt)] <- expr_matrix_log2[heatmap_protein_ids, col_post] -
      expr_matrix_log2[heatmap_protein_ids, col_pre]
  }
}
delta_mat_E_z <- t(scale(t(delta_mat_E)))
gene_labels_E <- annot %>% filter(Protein_ID %in% heatmap_protein_ids) %>%
  select(Protein_ID, Gene_Name) %>% tibble::column_to_rownames("Protein_ID")
new_rownames <- ifelse(is.na(gene_labels_E[heatmap_protein_ids, "Gene_Name"]),
                       heatmap_protein_ids, gene_labels_E[heatmap_protein_ids, "Gene_Name"])
rownames(delta_mat_E_z) <- new_rownames
patient_groups_E <- sample_info %>%
  tibble::as_tibble() %>%
  distinct(PatientID, Group) %>%
  mutate(PatientID = as.character(PatientID)) %>%
  tibble::column_to_rownames("PatientID") %>%
  arrange(Group)
delta_mat_E_z <- delta_mat_E_z[, rownames(patient_groups_E)]
ann_colors_E <- list(Group = c(NonResponder = "#377EB8", Responder = "#E41A1C"))
max_abs <- max(abs(delta_mat_E_z), na.rm = TRUE)
symmetric_breaks <- seq(-max_abs, max_abs, length.out = 101)
png("Fig3E_Top_Protein_Heatmap_V2.png", width = 12, height = 9, units = "in", res = 300)
pheatmap(delta_mat_E_z,
         color = colorRampPalette(c("#377EB8", "white", "#E41A1C"))(100),
         breaks = symmetric_breaks,
         cluster_cols = FALSE, cluster_rows = TRUE,
         annotation_col = patient_groups_E, annotation_colors = ann_colors_E,
         show_colnames = TRUE, fontsize_col = 7, angle_col = 45, fontsize_row = 8,
         main = "Treatment-Induced Δ (Z-scored)\nProteins from Enriched Pathways",
         border_color = NA, treeheight_col = 0)
dev.off()
cat("[OK] Panel E Heatmap saved\n")
summary_stats <- data.frame(
  Metric = c("PanelA_Pearson_r", "PanelA_Slope", "PanelA_Slope_H0_beta1_p",
             "PanelA_Shared_n", "PanelB_PERMANOVA_R2", "PanelB_PERMANOVA_p",
             "PanelB_betadisper_p", "PanelC_KS_D", "PanelC_KS_p",
             "PanelD_GSEA_top_FDR", "PanelD_GSEA_top_NES"),
  Value = c(pearson_r, slope_est, p_slope1, n_shared,
            perm_r2, perm_p, betadisp_p,
            ks_test$statistic, ks_test$p.value,
            fgsea_top$padj[1], fgsea_top$NES[1])
)
write.csv(summary_stats, "Fig3_Summary_Statistics.csv", row.names = FALSE)
cat("[OK] All key statistics saved to Fig3_Summary_Statistics.csv\n")
library(readxl)
library(limma)
library(ggplot2)
library(dplyr)
clinical <- read_excel(file.path(INPUT_DIR, "clinical_data.xlsx"))
clinical$PatientID_num <- gsub("^.*-(\\d+)$", "\\1", clinical$PatientID)
salt_map <- clinical %>%
  select(PatientID_num, `Baseline SALT`) %>%
  distinct(PatientID_num, .keep_all = TRUE) %>%
  rename(PatientID = PatientID_num, BaselineSALT = `Baseline SALT`)
cat(sprintf("salt_mapRows after deduplication: : %d（ should be 23)\n", nrow(salt_map)))
stopifnot(nrow(salt_map) == 23)
sample_info_sens <- merge(
  sample_info,
  salt_map,
  by = "PatientID",
  all.x = TRUE
)
sample_info_sens$PatientID <- as.character(sample_info_sens$PatientID)
n_missing <- sum(is.na(sample_info_sens$BaselineSALT))
cat(sprintf("Missing BaselineSALT count after merging: : %d / %d\n", n_missing, nrow(sample_info_sens)))
stopifnot(n_missing == 0)
cat("=== BaselineSALT vs Group relationship test: ===\n")
salt_by_group <- t.test(BaselineSALT ~ Group,
                        data = sample_info_sens[sample_info_sens$Time == "Pre", ])
cat(sprintf("Responder Mean BaselineSALT: = %.1f\nNonResponder Mean BaselineSALT: = %.1f\nP = %.4f\n",
            mean(salt_by_group$estimate[1]),
            mean(salt_by_group$estimate[2]),
            salt_by_group$p.value))
design_sens <- model.matrix(~ Group * Time + BaselineSALT * Time,
                            data = sample_info_sens)
cor_sens <- duplicateCorrelation(expr_matrix_log2, design_sens,
                                 block = sample_info_sens$PatientID)
fit_sens <- lmFit(expr_matrix_log2, design_sens,
                  block = sample_info_sens$PatientID,
                  correlation = cor_sens$consensus)
fit_sens <- eBayes(fit_sens)
interaction_col <- grep("GroupResponder:TimePost", colnames(design_sens))
cat("\n=== Full-sample model Group×Time Interaction term column index: :", interaction_col, "===\n")
cat(" column name:", colnames(design_sens)[interaction_col], "\n")
res_sens_full <- topTable(fit_sens, coef = interaction_col, number = Inf, adjust.method = "BH")
sig_sens_full <- sum(res_sens_full$adj.P.Val < 0.05)
cat(sprintf("FDR<0.05 Protein count: = %d / %d\n", sig_sens_full, nrow(res_sens_full)))
rownames(res_interaction) <- res_interaction$Protein_ID
common_proteins <- intersect(rownames(res_sens_full), rownames(res_interaction))
cor_logfc <- cor(res_sens_full[common_proteins, "logFC"],
                 res_interaction[common_proteins, "logFC"],
                 use = "complete.obs")
cat(sprintf("Adjusted vs original logFC Pearson r: = %.4f (n=%d)\n",
            cor_logfc, length(common_proteins)))
delta_long <- data.frame(
  PatientID = rownames(delta_t),
  Delta_mean = rowMeans(delta_t, na.rm = TRUE)
)
delta_long <- merge(delta_long, salt_map, by = "PatientID")
delta_long$Group <- sample_info_post$Group[match(delta_long$PatientID,
                                                 as.character(sample_info_post$PatientID))]
fit_delta <- lm(Delta_mean ~ Group + BaselineSALT, data = delta_long)
cat("\n=== ΔModel ANCOVA summary: ===\n")
print(summary(fit_delta))
p_delta_ancova <- ggplot(delta_long, aes(x = BaselineSALT, y = Delta_mean, color = Group)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.8) +
  scale_color_manual(values = c("NonResponder" = "#E64B35", "Responder" = "#4DBBD5")) +
  labs(x = "Baseline SALT Score", y = "Mean Δ-Proteomic Profile",
       title = paste0("ANCOVA: Group P=", round(summary(fit_delta)$coefficients["GroupResponder", "Pr(>|t|)"], 3))) +
  theme_bw(base_size = 14)
ggsave("Fig3_Sensitivity_Delta_ANCOVA.pdf", p_delta_ancova, width = 7, height = 6)
ggsave("Fig3_Sensitivity_Delta_ANCOVA.png", p_delta_ancova, width = 7, height = 6, dpi = 300)
delta_df_sens <- merge(delta_df, salt_map, by = "PatientID")
delta_df_sens$Response <- ifelse(delta_df_sens$Response == "R",
                                 "Responder", "NonResponder")
delta_df_sens$Response <- factor(delta_df_sens$Response,
                                 levels = c("NonResponder", "Responder"))
cat(sprintf("Response  level: %s\n", paste(levels(delta_df_sens$Response), collapse = ", ")))
ancova_pathway <- delta_df_sens %>%
  group_by(Pathway) %>%
  do({
    fit <- lm(Delta ~ Response + BaselineSALT, data = .)
    s <- summary(fit)
    coef_names <- rownames(s$coefficients)
    grp_idx <- grep("^ResponseResponder$", coef_names)
    if (length(grp_idx) == 1) {
      grp_coef <- s$coefficients[grp_idx, "Estimate"]
      grp_p    <- s$coefficients[grp_idx, "Pr(>|t|)"]
    } else {
      grp_coef <- NA_real_
      grp_p    <- NA_real_
    }
    salt_idx <- grep("^BaselineSALT$", coef_names)
    if (length(salt_idx) == 1) {
      salt_p <- s$coefficients[salt_idx, "Pr(>|t|)"]
    } else {
      salt_p <- NA_real_
    }
    data.frame(
      Pathway        = .$Pathway[1],
      Group_coef     = grp_coef,
      Group_P        = grp_p,
      BaselineSALT_P = salt_p,
      stringsAsFactors = FALSE
    )
  }) %>%
  ungroup() %>%
  mutate(P_adj = p.adjust(Group_P, method = "BH"))
cat("\n=== Pathway ANCOVA results: ===\n")
print(as.data.frame(ancova_pathway))
p_pathway_forest <- ggplot(ancova_pathway, aes(x = reorder(Pathway, Group_coef), y = Group_coef)) +
  geom_point(aes(color = P_adj < 0.05), size = 3) +
  geom_errorbar(aes(ymin = Group_coef - 1.96 * abs(Group_coef / qnorm(Group_P/2)),
                    ymax = Group_coef + 1.96 * abs(Group_coef / qnorm(Group_P/2)),
                    color = P_adj < 0.05), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  scale_color_manual(values = c("TRUE" = "#E64B35", "FALSE" = "grey60"),
                     labels = c("FDR ≥ 0.05", "FDR < 0.05"), name = "Significance") +
  coord_flip() +
  labs(x = "Pathway", y = "Adjusted Group Effect (β)",
       title = "Sensitivity: Pathway ANCOVA controlling for Baseline SALT") +
  theme_bw(base_size = 13)
ggsave("Fig3_Sensitivity_Pathway_ANCOVA_Forest.pdf", p_pathway_forest, width = 8, height = 5)
ggsave("Fig3_Sensitivity_Pathway_ANCOVA_Forest.png", p_pathway_forest, width = 8, height = 5, dpi = 300)
cat("\n========== Sensitivity analysis summary: ==========\n")
cat(sprintf("1. BaselineSALT between-group difference: P = %.4f\n", salt_by_group$p.value))
cat(sprintf("2. Full-sample model FDR<0.05 Protein count: %d\n", sig_sens_full))
cat(sprintf("3. logFCCorrelation: (Adjusted vs original): r = %.4f\n", cor_logfc))
cat(sprintf("4. Pathway ANCOVA FDR<0.05 Pathway count: %d / %d\n",
            sum(ancova_pathway$P_adj < 0.05), nrow(ancova_pathway)))
cat("====================================\n")
get_consensus <- function(cf) {
  if (!is.null(cf$consensus.correlation)) cf$consensus.correlation else cf$consensus
}
if (!exists("corfit")) {
  corfit <- duplicateCorrelation(expr_matrix_log2, design,
                                 block = sample_info$PatientID)
}
consensus_main <- get_consensus(corfit)
cat("=== Primary model: ~ Group * Time ===\n")
cat("consensus correlation (block = PatientID) =",
    round(consensus_main, 4), "\n\n")
if (exists("cor_sens")) {
  cat("=== Sensitivity model: ~ Group * Time + BaselineSALT * Time ===\n")
  cat("consensus correlation =",
      round(get_consensus(cor_sens), 4), "\n\n")
}
shared_df <- merged_results %>%
  left_join(res_R  %>% select(Protein_ID, P.Value, logFC) %>%
              rename(P_R = P.Value, dR = logFC), by = "Protein_ID") %>%
  left_join(res_NR %>% select(Protein_ID, P.Value, logFC) %>%
              rename(P_NR = P.Value, dN = logFC), by = "Protein_ID") %>%
  mutate(sig_R   = P_R < 0.01,
         sig_NR   = P_NR < 0.01,
         same_dir = sign(dR) == sign(dN),
         is_shared = sig_R & sig_NR & same_dir)
N <- nrow(shared_df)
K <- sum(shared_df$sig_R)
n <- sum(shared_df$sig_NR)
x_overlap <- sum(shared_df$sig_R & shared_df$sig_NR)
x_shared  <- sum(shared_df$is_shared)
expected <- K * n / N
p_hyper  <- phyper(x_shared - 1, K, N - K, n, lower.tail = FALSE)
concordant <- mean(sign(shared_df$dR) == sign(shared_df$dN))
mean_abs_R  <- mean(abs(shared_df$dR), na.rm = TRUE)
mean_abs_NR <- mean(abs(shared_df$dN), na.rm = TRUE)
cat("=== Shared proteins and hypergeometric test (threshold: both groups nominal P<0.01）===\n")
cat(sprintf("Background protein count N: = %d\n", N))
cat(sprintf("Responder-selected K: = %d；Non-responder-selected n: = %d\n", K, n))
cat(sprintf("Threshold intersection (ignoring direction): = %d；Of which direction-consistent: = %d\n", x_overlap, x_shared))
cat(sprintf("Random expected intersection: = K*n/N = %.2f\n", expected))
cat(sprintf("Hypergeometric one-sided P: = %.2e\n", p_hyper))
cat(sprintf("Whole-proteome same-direction proportion: = %.1f%%\n", 100 * concordant))
cat(sprintf("Mean: |Δ|：Responder: = %.3f，Non-responder: = %.3f（log2  units)\n",
            mean_abs_R, mean_abs_NR))
shared51 <- shared_df %>%
  filter(is_shared) %>%
  transmute(Protein_ID, Gene_Name,
            Delta_Responder = round(dR, 3),
            Delta_NonResponder = round(dN, 3),
            P_R = signif(P_R, 3), P_NR = signif(P_NR, 3),
            Direction = ifelse(dR > 0, "up_in_both", "down_in_both")) %>%
  arrange(desc(Delta_Responder))
cat("\nShared protein up/down counts:\n"); print(table(shared51$Direction))
write.csv(shared51, "Fig3A_51_shared_proteins.csv", row.names = FALSE)
cat("Saved: Fig3A_51_shared_proteins.csv\n")
library(tidyverse)
library(ggrepel)
library(openxlsx)
out_png <- "Figure4A_volcano_RB_vs_NRB.png"
out_excel <- "Diff_Proteins_BR_vs_BNR.xlsx"
genes_to_label <- c("TXNRD2","ALDH9A1","AGK","PRPF4","THOC1","RRP1B",
                    "FRZB","SFRP2","GAS6","APOA1","BGN","VWF")
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, x)
  x2 <- gsub(",", "", as.character(x2))
  x2 <- gsub("\\s+", "", x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
df <- df %>%
  mutate(
    Fold_Change_raw = Fold_Change,
    P_value_raw = P_value,
    Fold_Change = clean_num(Fold_Change),
    P_value = clean_num(P_value)
  )
bad_fc <- df %>% filter(is.na(Fold_Change) & !is.na(Fold_Change_raw))
bad_p  <- df %>% filter(is.na(P_value) & !is.na(P_value_raw))
if(nrow(bad_fc)>0){
  message("Note: Fold_Change could not be converted to numeric for these rows; check raw content (Fold_Change_raw column)::")
  print(bad_fc %>% select(Protein_ID, Gene_Name, Fold_Change_raw) %>% head(50))
}
if(nrow(bad_p)>0){
  message("Note: P_value could not be converted to numeric for these rows; check raw content (P_value_raw column)::")
  print(bad_p %>% select(Protein_ID, Gene_Name, P_value_raw) %>% head(50))
}
df <- df %>%
  mutate(
    log2FC = ifelse(is.na(Fold_Change) | Fold_Change <= 0, NA, log2(Fold_Change)),
    negLog10P = ifelse(is.na(P_value) | P_value <= 0, NA, -log10(P_value))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
df <- df %>%
  mutate(
    sig = case_when(
      !is.na(Fold_Change) & Fold_Change >= fc_up_thresh & !is.na(P_value) & P_value < p_thresh  ~ "Up",
      !is.na(Fold_Change) & Fold_Change <= fc_down_thresh & !is.na(P_value) & P_value < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = Gene_Name %in% genes_to_label
  )
export_df <- df %>%
  select(Gene_Name, Protein_ID, Fold_Change, P_value, log2FC, negLog10P, sig)
write.xlsx(export_df, file = out_excel, rowNames = FALSE)
message(paste("Differential-protein results exported to:", out_excel))
plot_df <- df %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.8) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.4) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.4) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.5, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(data = filter(plot_df, is_label),
                  aes(label = Gene_Name),
                  size = 3.5,
                  box.padding = 0.3,
                  point.padding = 0.4,
                  segment.size = 0.35,
                  max.overlaps = 100) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot: R-B vs NR-B (Pre-treatment,responder vs non-responder)",
    subtitle = paste0("Significance thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, "; Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 14),
    plot.subtitle = element_text(size = 10),
    panel.grid.minor = element_blank()
  )
n_up <- sum(df$sig=="Up", na.rm=TRUE)
n_down <- sum(df$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)-0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)+0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 10, height = 6, dpi = 600)
p
out_png <- "Figure4B_volcano_metab_RB_vs_NRB.png"
label_names <- c(
  "3-(Methoxycarbonyl)phenylboronic acid",
  "Linolenic acid",
  "Iromycin A",
  "2-Ethylhexyl sebacate",
  "Deoxycholic acid",
  "Oleamide",	"Octanoylcarnitine", "Decanoyl-L-carnitine", "3-Chloro-1-(3,4-dimethoxyphenyl)-1-propanone"
  )
find_col <- function(possible_names, df){
  found <- intersect(possible_names, colnames(df))
  if(length(found)==0) return(NA_character_)
  return(found[1])
}
fc_col <- find_col(c("Fold Change","Fold_Change","FoldChange","Fold Change (R-A/R-B)","FoldChange(R-A/R-B)"), dfm)
p_col  <- find_col(c("Pvalue","P_value","P-value","Pvalue","P-value (R-A vs R-B)"), dfm)
name_col <- find_col(c("Metabolite Name","Metabolite_Name","MetaboliteName","Metabolite","Name"), dfm)
if(is.na(fc_col) | is.na(p_col) | is.na(name_col)){
  stop("Required columns not found; ensure header includes 'Fold Change', Pvalue, Metabolite Name  etc. Current header:
\n", paste(colnames(dfm), collapse = ", "))
}
clean_num <- function(x){
  x2 <- ifelse(is.na(x), NA, as.character(x))
  x2 <- gsub(",", "", x2)
  x2 <- gsub("\\s+", " ", x2)
  x2 <- trimws(x2)
  x2[x2==""] <- NA
  suppressWarnings(as.numeric(x2))
}
dfm <- dfm %>%
  mutate(
    MetName = as.character(!!sym(name_col)),
    FoldChange = clean_num(!!sym(fc_col)),
    Pvalue = clean_num(!!sym(p_col))
  )
dfm <- dfm %>%
  mutate(
    log2FC = ifelse(is.na(FoldChange) | FoldChange <= 0, NA, log2(FoldChange)),
    negLog10P = ifelse(is.na(Pvalue) | Pvalue <= 0, NA, -log10(Pvalue))
  )
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
log2fc_thresh <- log2(fc_up_thresh)
p_thresh <- 0.05
neglog10p_thresh <- -log10(p_thresh)
dfm <- dfm %>%
  mutate(MetName_trim = trimws(MetName))
label_names_trim <- trimws(label_names)
found_labels <- intersect(label_names_trim, unique(dfm$MetName_trim))
not_found_labels <- setdiff(label_names_trim, found_labels)
if(length(not_found_labels)>0){
  message("Note: metabolites to annotate were not found (check naming/whitespace/special characters):")
  message(paste(not_found_labels, collapse = "\n"))
}
dfm <- dfm %>%
  mutate(
    sig = case_when(
      !is.na(FoldChange) & FoldChange >= fc_up_thresh & !is.na(Pvalue) & Pvalue < p_thresh  ~ "Up",
      !is.na(FoldChange) & FoldChange <= fc_down_thresh & !is.na(Pvalue) & Pvalue < p_thresh ~ "Down",
      TRUE ~ "NS"
    ),
    is_label = MetName_trim %in% label_names_trim,
    label_text = ifelse(is_label, MetName_trim, NA_character_)
  )
plot_df <- dfm %>%
  mutate(
    plot_log2FC = ifelse(is.na(log2FC), 0, log2FC),
    plot_negLog10P = ifelse(is.na(negLog10P), 0, negLog10P)
  )
p <- ggplot(plot_df, aes(x = plot_log2FC, y = plot_negLog10P)) +
  geom_point(aes(color = sig, alpha = sig), size = 1.6) +
  scale_color_manual(values = c("Up" = "#E64B35", "Down" = "#3A8FB7", "NS" = "grey70")) +
  scale_alpha_manual(values = c("Up" = 1, "Down" = 1, "NS" = 0.6)) +
  geom_vline(xintercept = c(-log2fc_thresh, log2fc_thresh), linetype = "dashed", color = "black", size = 0.35) +
  geom_hline(yintercept = neglog10p_thresh, linetype = "dashed", color = "black", size = 0.35) +
  geom_point(data = filter(plot_df, is_label), aes(x = plot_log2FC, y = plot_negLog10P),
             size = 3.6, shape = 21, stroke = 0.9, fill = "yellow") +
  geom_text_repel(
    data = filter(plot_df, is_label),
    aes(label = label_text),
    size = 3.0,
    box.padding = 0.5,
    point.padding = 0.6,
    min.segment.length = 0,
    segment.size = 0.35,
    max.overlaps = Inf,
    force = 2,
    force_pull = 1,
    max.time = 5,
    max.iter = 2000,
    direction = "both",
    nudge_y = 0.2
  ) +
  labs(
    x = expression(log[2]~Fold~Change),
    y = expression(-log[10](Adjusted~P~value)),
    title = "Volcano plot: R-B vs NR-B (Pre-treatment,responder vs non-responder)",
    subtitle = paste0("Thresholds: FC >= ", fc_up_thresh, " or <= ", fc_down_thresh, ";Adjusted p < ", p_thresh)
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 13),
    panel.grid.minor = element_blank()
  )
n_up <- sum(dfm$sig=="Up", na.rm=TRUE)
n_down <- sum(dfm$sig=="Down", na.rm=TRUE)
summary_text <- paste0("Up: ", n_up, "    Down: ", n_down)
p <- p + annotate("text", x = min(plot_df$plot_log2FC, na.rm=TRUE)+0.2, y = max(plot_df$plot_negLog10P, na.rm=TRUE)-0.5,
                  label = summary_text, hjust = 0, size = 3.5)
ggsave(filename = out_png, plot = p, width = 10, height = 6, dpi = 600)
p
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(magrittr)
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins_heatmap.xlsx"))
out_png <- "Figure4C_heatmap_ordered_modules.png"
res_pattern  <- "B-R"
nres_pattern <- "B-NR"
modules <- list(
  "Transcription_RNA_Processing" = c(
    "BRPF1","PRPF4","RRP1B","PSIP1","THOC1",
    "DIDO1","RPP30"
  ),
  "Proteostasis_Ubiquitin" = c(
    "FBXO7","MED30","MED12","YBX3"
  ),
  "Mitochondrial_Metabolic" = c(
    "TXNRD2","PC","NIPSNAP1","AGK","ALDH9A1"
  ),
  "ECM_Structural" = c(
    "ELN","BGN","DCN","ASPN","SPON1",
    "NPNT","FBLN7"
  ),
  "Coagulation_Complement" = c(
    "F11","PROZ","VWF","F8","PLG",
    "PLAT","HRG","KNG1"
  ),
  "Lipid_Apolipoprotein" = c(
    "APOA1","APOA4","APOA5","APOB","APOC2",
    "APOM","APOF","PON1"
  ),
  "Proteases_Secreted_Enzymes" = c(
    "PLA2G2A","PLA1A","PLA2G12B","PRSS3","PRSS1",
    "HTRA1","ADAM22"
  ),
  "Innate_Inflammation" = c(
    "CCL18","SAA4","GAS6","GPNMB","LBP",
    "PIGR"
  )
)
row_order <- unlist(modules, use.names = FALSE)
row_order <- unique(row_order)
all_cols <- colnames(df)
res_cols  <- grep(res_pattern, all_cols, value = TRUE)
nres_cols <- grep(nres_pattern, all_cols, value = TRUE)
if(length(res_cols)==0 && length(nres_cols)==0){
  stop("Could not identify any sample columns. Check whether sample names contain ''", res_pattern, "' or '", nres_pattern, "'。Example column names in current data frame:\n",
       paste(head(all_cols,50), collapse = ", "))
}
sample_cols <- c(res_cols, nres_cols)
message("Found res columns: ", length(res_cols), "; nres columns: ", length(nres_cols))
if(!"Gene_Name" %in% colnames(df)){
  stop("Data frame has no 'Gene_Name'  column; please check your data header.")
}
present_rows <- row_order[row_order %in% df$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows)>0){
  message("Note: the following proteins were not found (check naming/case/aliases):")
  message(paste(missing_rows, collapse = ", "))
}
if(length(present_rows)==0) stop("No specified proteins were found; check the Gene_Name column and module list.")
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
na_rows <- apply(expr_mat, 1, function(r) all(is.na(r)))
if(any(na_rows)){
  message("Note: the following rows have all-NA samples and will be removed:")
  message(paste(rownames(expr_mat)[na_rows], collapse = ", "))
  expr_mat <- expr_mat[!na_rows, , drop = FALSE]
}
scale_rows <- function(m){
  t( scale( t(m), center = TRUE, scale = TRUE ) )
}
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
gene2module <- sapply(rownames(expr_z), function(g){
  mod <- names(which(sapply(modules, function(v) g %in% v)))
  if(length(mod)==0) return(NA_character_)
  return(mod[1])
}, USE.NAMES = FALSE)
gene2module[is.na(gene2module)] <- "Other"
annotation_row <- data.frame(Module = factor(gene2module, levels = c(names(modules), "Other")))
rownames(annotation_row) <- rownames(expr_z)
mod_levels <- levels(annotation_row$Module)
nmods <- length(mod_levels)
if(!requireNamespace("RColorBrewer", quietly = TRUE)) install.packages("RColorBrewer")
library(RColorBrewer)
base_pal <- RColorBrewer::brewer.pal(min(max(3, nmods), 12), "Set3")
if(length(base_pal) < nmods){
  pal_use <- colorRampPalette(base_pal)(nmods)
} else {
  pal_use <- base_pal[1:nmods]
}
module_colors <- setNames(pal_use, mod_levels)
message("Module levels: ", paste(mod_levels, collapse = ", "))
message("Gene count per module:")
print(table(annotation_row$Module))
all_cols <- colnames(df)
res_cols_raw  <- grep("^\\s*B[-_ ]R[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
nres_cols_raw <- grep("^\\s*B[-_ ]NR[-_ ]?\\d", all_cols, value = TRUE, ignore.case = FALSE)
if(length(res_cols_raw)==0)  res_cols_raw  <- grep("B-R", all_cols, value = TRUE)
if(length(nres_cols_raw)==0) nres_cols_raw <- grep("B-NR", all_cols, value = TRUE)
extract_index <- function(names_vec){
  sapply(names_vec, function(n){
    m <- regmatches(n, regexpr("(\\d+)(?!.*\\d)", n, perl=TRUE))
    if(length(m)==0) return(NA_integer_)
    return(as.integer(m))
  })
}
res_idx  <- extract_index(res_cols_raw)
nres_idx <- extract_index(nres_cols_raw)
if(!all(is.na(res_idx))){
  res_ordered <- res_cols_raw[order(res_idx, na.last = TRUE)]
} else {
  res_ordered <- res_cols_raw
}
if(!all(is.na(nres_idx))){
  nres_ordered <- nres_cols_raw[order(nres_idx, na.last = TRUE)]
} else {
  nres_ordered <- nres_cols_raw
}
desired_sample_cols <- c(res_ordered, nres_ordered)
missing_expected <- setdiff(desired_sample_cols, colnames(df))
if(length(missing_expected)>0){
  message("Note: expected column names not found in data (will be ignored):")
  message(paste(missing_expected, collapse = ", "))
  desired_sample_cols <- intersect(desired_sample_cols, colnames(df))
}
sample_cols <- desired_sample_cols
message("Final column order (total ", length(sample_cols), "  columns):")
print(sample_cols)
expr_mat <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  select(all_of(sample_cols)) %>%
  as.data.frame()
rownames(expr_mat) <- df %>%
  filter(Gene_Name %in% present_rows) %>%
  mutate(Gene_Name = factor(Gene_Name, levels = row_order)) %>%
  arrange(Gene_Name) %>%
  pull(Gene_Name)
expr_mat[] <- lapply(expr_mat, function(x) suppressWarnings(as.numeric(x)))
expr_z <- scale_rows(as.matrix(expr_mat))
expr_z[is.na(expr_z)] <- 0
expr_z[is.infinite(expr_z)] <- 0
col_group <- ifelse(grepl("^\\s*B[-_ ]R", colnames(expr_z)), "Responder", "Non-responder")
annotation_col <- data.frame(Treatment = factor(col_group, levels = c("Responder", "Non-responder")))
rownames(annotation_col) <- colnames(expr_z)
col_colors <- list(Treatment = c("Responder" = "#6BAED6", "Non-responder" = "#FD8D3C"))
ht <- Heatmap(
  expr_z,
  name = "z-score",
  col = colorRamp2(c(-2, 0, 2), c("navy", "white", "firebrick")),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  show_column_names = TRUE,
  column_title = "Patients (Responder and Non-responder)",
  row_title = "Proteins (by module)",
  row_split = annotation_row$Module,
  row_gap = unit(2, "mm"),
  left_annotation = rowAnnotation(df = annotation_row, col = list(Module = module_colors)),
  top_annotation = HeatmapAnnotation(df = annotation_col, col = col_colors),
  heatmap_legend_param = list(title = "z-score", legend_height = unit(4, "cm"))
)
png(out_png, width = 2200, height = 2000, res = 200)
draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
dev.off()
message("Heatmap saved: ", out_png)
library(tidyverse)
library(ggrepel)
df <- read_excel(file.path(INPUT_DIR, "Diff_Proteins.xlsx"))
req_cols <- c("Gene_Name","Fold_Change","P_value")
missing <- setdiff(req_cols, colnames(df))
if(length(missing)>0) stop("Input file missing required columns: ", paste(missing, collapse=", "))
if(!"Gene_Name" %in% colnames(df)) stop("Data frame has no 'Gene_Name'  column; please check column names.")
df$Gene_Name <- as.character(df$Gene_Name)
required <- c("tidyverse","clusterProfiler","org.Hs.eg.db","ggrepel")
to_install <- required[!required %in% installed.packages()[,"Package"]]
if(length(to_install)>0){
  message("Installing dependencies: ", paste(to_install, collapse=", "))
  install.packages(setdiff(to_install, c("clusterProfiler","org.Hs.eg.db")))
  if(!"clusterProfiler" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("clusterProfiler", update = FALSE, ask = FALSE)
  }
  if(!"org.Hs.eg.db" %in% installed.packages()[,"Package"]){
    if(!requireNamespace("BiocManager", quietly=TRUE)) install.packages("BiocManager")
    BiocManager::install("org.Hs.eg.db", update = FALSE, ask = FALSE)
  }
}
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggrepel)
library(dplyr)
select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
arrange <- dplyr::arrange
fc_up_thresh  <- 1.5
fc_down_thresh <- 0.66
p_thresh <- 0.05
target_keywords <- c(
"Glycerolipid metabolism",
"Pyruvate metabolism",
"D-Amino acid metabolism",
"Histidine metabolism",
"Spliceosome",
"Fat digestion and absorption",
"Complement and coagulation cascades",
"Neuroactive ligand-receptor interaction",
"Linoleic acid metabolism",
"TGF-beta signaling pathway"
                     )
topN <- 10
df2 <- df %>%
  mutate(Fold_Change = as.numeric(Fold_Change),
         P_value = as.numeric(P_value))
up_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                               Fold_Change >= fc_up_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
down_genes_sym <- df2 %>% filter(!is.na(Fold_Change), !is.na(P_value),
                                 Fold_Change <= fc_down_thresh, P_value < p_thresh) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
message("Up genes (n): ", length(up_genes_sym), "; Down genes (n): ", length(down_genes_sym))
sym2entrez <- function(symbols){
  if(length(symbols)==0) return(character(0))
  mapped <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  if(nrow(mapped)==0){
    warning("Could not map any SYMBOL to ENTREZID (check gene name format)")
    return(character(0))
  }
  unmapped <- setdiff(symbols, mapped$SYMBOL)
  if(length(unmapped)>0) message("Example of unmapped genes: ", paste(head(unmapped, 20), collapse=", "))
  return(unique(mapped$ENTREZID))
}
up_entrez   <- sym2entrez(up_genes_sym)
down_entrez <- sym2entrez(down_genes_sym)
kegg_up <- NULL; kegg_down <- NULL
if(length(up_entrez) >= 3){
  kegg_up <- enrichKEGG(gene = up_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_up <- as.data.frame(kegg_up)
} else {
  message("Up-regulated gene count: < 3，Skipping up-regulated KEGG enrichment.")
}
if(length(down_entrez) >= 3){
  kegg_down <- enrichKEGG(gene = down_entrez, organism = "hsa", pvalueCutoff = 0.5, qvalueCutoff = 0.5)
  kegg_down <- as.data.frame(kegg_down)
} else {
  message("Down-regulated gene count: < 3，Skipping down-regulated KEGG enrichment.")
}
if((is.null(kegg_up) || nrow(kegg_up)==0) && (is.null(kegg_down) || nrow(kegg_down)==0)){
  stop("No significant KEGG pathways found in up/down gene sets (or too few samples).")
}
collect_terms <- function(kdf, label){
  if(is.null(kdf) || nrow(kdf)==0) return(tibble())
  kdf2 <- kdf %>%
    dplyr::mutate(
      Description = as.character(Description),
      p.adjust = ifelse(is.na(p.adjust), pvalue, p.adjust)
    ) %>%
    dplyr::arrange(p.adjust)
  sig_terms <- kdf2 %>%
    dplyr::filter(p.adjust < 0.1) %>%
    pull(Description)
  matched <- unique(unlist(lapply(target_keywords, function(k)
    kdf2$Description[grepl(k, kdf2$Description, ignore.case = TRUE)])))
  sel_terms <- unique(c(sig_terms, matched))
  kdf2 %>%
    dplyr::filter(Description %in% sel_terms) %>%
    dplyr::mutate(Direction = label) %>%
    dplyr::select(ID, Description, Count, GeneRatio, pvalue, p.adjust, Direction)
}
up_df_plot <- collect_terms(kegg_up, "Up")
down_df_plot <- collect_terms(kegg_down, "Down")
plot_df <- bind_rows(up_df_plot, down_df_plot)
if(nrow(plot_df)==0) stop("No pathways selected from up/down enrichment (keywords may not match, or topN too small).")
plot_df <- plot_df %>%
  mutate(plot_val = -log10(p.adjust + 1e-100),
         plot_val = if_else(Direction == "Down", -plot_val, plot_val),
         shortDesc = Description)
plot_df <- plot_df %>%
  mutate(abs_val = abs(plot_val))
up_order <- plot_df %>%
  filter(Direction == "Up") %>%
  arrange(plot_val) %>%
  pull(Description) %>%
  unique()
down_order <- plot_df %>%
  filter(Direction == "Down") %>%
  arrange(desc(plot_val)) %>%
  pull(Description) %>%
  unique()
final_order <- unique(c(up_order, down_order))
plot_df$Description <- factor(plot_df$Description, levels = final_order)
is_target <- sapply(plot_df$Description, function(d) any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE))))
plot_df$highlight <- ifelse(is_target, "target", plot_df$Direction)
plot_df$highlight <- factor(plot_df$highlight, levels = c("target","Up","Down"))
plot_df <- plot_df %>% arrange(Description, desc(plot_val))
library(ggplot2)
theme_set(theme_minimal(base_size = 12))
plot_df$Direction <- factor(plot_df$Direction, levels = c("Up","Down"))
fill_colors <- c("Up" = "#F39B7F", "Down" = "#3A8FB7")
p <- ggplot(plot_df, aes(x = Description, y = plot_val, fill = Direction)) +
  geom_col(width = 0.8, color = "black", size = 0.15) +
  coord_flip() +
  scale_fill_manual(values = fill_colors) +
  labs(
    x = NULL,
    y = expression(-log[10](p.adjust)),
    title = "KEGG enrichment (Responder vs Non-responder, before treatment R-B vs NR-B) - butterfly"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y = element_text(size = 10),
    legend.title = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "right"
  ) +
  geom_hline(yintercept = 0, color = "black", size = 0.4) +
  scale_y_continuous(
    limits = c(-max(abs(plot_df$plot_val)) * 1.15,
               max(abs(plot_df$plot_val)) * 1.15),
    breaks = pretty(c(-max(abs(plot_df$plot_val)),
                      max(abs(plot_df$plot_val)))),
    labels = function(x) abs(x)
  )
is_target <- sapply(plot_df$Description, function(d)
  any(sapply(target_keywords, function(k) grepl(k, d, ignore.case = TRUE)))
)
y_labels <- levels(plot_df$Description)
y_labels_colored <- ifelse(
  is_target[match(y_labels, plot_df$Description)],
  paste0("<b style='color:#E64B35;'>", y_labels, "</b>"),
  y_labels
)
library(ggtext)
p <- p +
  scale_x_discrete(labels = y_labels_colored) +
  theme(
    axis.text.y = element_markdown(size = 10)
  )
print(p)
ggsave("Figure4D_KEGG_butterfly.png", p, width = 10, height = max(3, 0.35 * length(unique(plot_df$Description))), dpi = 600)
message("Saved: Figure4D_KEGG_butterfly.png")
library(STRINGdb)
library(igraph)
library(dplyr)
library(ggraph)
library(tidygraph)
library(ggplot2)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
string_db <- STRINGdb$new(version="11.5", species=9606, score_threshold=700)
up_genes <- c(
  "BRPF1", "CCDC141", "HLA-H", "DMAC1", "DIDO1", "PRPF4", "UBR3",
  "SH3BP2", "RRP1B", "PSIP1", "TXNRD2", "PC", "NIPSNAP1", "DGLUCY",
  "AGK", "ALDH9A1", "THOC1", "RPP30"
)
down_genes <- c(
  "F11", "OLFML3", "IGFBP2", "C1QTNF3", "PROZ", "SBSN", "VWF",
  "PLA2G2A", "MED30", "CHGB", "SPON1", "ASS1", "SPP2", "SCGB3A1",
  "IGF2", "BPIFB1", "ELN", "CFHR1", "KNG1", "CDH1", "PRSS3P2",
  "APOA5", "NPNT", "METRNL", "SEMA3B", "GPNMB", "SFRP2", "BGN",
  "PRAP1", "MUC7", "CST5", "CPS1", "LBP", "IGFBP4", "F8", "ACY1",
  "GRM1", "FBXO7", "PGAP6", "COLEC10", "COLEC11", "KRT72", "FRZB",
  "DCN", "PRSS3", "CCL18", "NMNAT1", "C3orf85", "PKP3", "APOA4",
  "HTRA1", "GAS6", "PLA2G12B", "ECM2", "APOC2", "CCN5", "HRG",
  "ASPN", "GRAMD1A", "PLA1A", "GOT1", "MED12", "IHH", "APOA1",
  "CCDC88C", "PLAT", "LPIN2", "APOF", "APOM", "HABP2", "ANGPTL6",
  "PIGR", "ABCB9", "APOB", "COMMD7", "TRIM34", "SAA4", "ADAM22",
  "INHBE", "PON3", "BAIAP3", "PRSS1", "DST", "PPP1R14A", "YBX3",
  "HAGH", "KRT86", "FGL1", "PLG", "CEP41", "BROX", "TTC21B",
  "TRIQK", "TSPAN2", "PAXX", "GIPC1", "PGM3", "PON1", "THSD4",
  "CLIP1", "SELENOP", "ANTXR2", "NUDCD2", "SNX15", "ENO3", "MASP2",
  "CDK16", "C1QTNF1", "FBLN7", "WDFY4", "ZFYVE21", "ADGRV1"
)
all_genes <- unique(c(up_genes, down_genes))
mapped_df <- string_db$map(data.frame(Gene=all_genes), "Gene", removeUnmappedRows = TRUE)
ppi_df <- string_db$get_interactions(mapped_df$STRING_id)
g <- graph_from_data_frame(
  d = data.frame(from = ppi_df$from, to = ppi_df$to, score = ppi_df$combined_score),
  directed = FALSE
)
V(g)$symbol <- mapped_df$Gene[match(V(g)$name, mapped_df$STRING_id)]
V(g)$regulation <- ifelse(V(g)$symbol %in% up_genes, "Up",
                          ifelse(V(g)$symbol %in% down_genes, "Down", "NA"))
tg <- as_tbl_graph(g)
ggraph(tg, layout = "fr") +
  geom_edge_link(alpha=.15) +
  geom_node_point(aes(color=regulation), size=4) +
  scale_color_manual(values=c("Up"="red", "Down"="blue", "NA"="grey")) +
  theme_void() +
  ggtitle("PPI Network of Differential Proteins (STRINGdb)")
centrality_df <- data.frame(
  Gene = V(g)$symbol,
  Degree = degree(g),
  Betweenness = betweenness(g),
  Closeness = closeness(g),
  Eigenvector = eigen_centrality(g)$vector,
  Regulation = V(g)$regulation
)
centrality_df$Score =
  scale(centrality_df$Degree) +
  scale(centrality_df$Betweenness) +
  scale(centrality_df$Closeness) +
  scale(centrality_df$Eigenvector)
hub_genes <- centrality_df %>% arrange(desc(Score)) %>% head(20)
write.csv(centrality_df, "PPI_Centrality_All.csv", row.names = FALSE)
write.csv(hub_genes, "PPI_Hub_Genes_Top20.csv", row.names = FALSE)
wc <- cluster_walktrap(g)
membership_vec <- membership(wc)
module_list <- split(V(g)$symbol, membership_vec)
module_df <- data.frame(
  Gene = V(g)$symbol,
  Module = membership_vec
)
write.csv(module_df, "All_Modules_Combined.csv", row.names = FALSE)
module_sizes <- sapply(module_list, length)
module_df <- data.frame(
  Module = names(module_sizes),
  Size = module_sizes
)
ggplot(module_df, aes(x=Module, y=Size)) +
  geom_col(fill="steelblue") +
  theme_classic() +
  ggtitle("Module Sizes (Walktrap)") +
  xlab("Module") + ylab("Gene Count")
convert_to_entrez <- function(x){
  bitr(x, fromType="SYMBOL", toType="ENTREZID", OrgDb=org.Hs.eg.db)$ENTREZID
}
top4 <- module_list[order(module_sizes, decreasing = TRUE)][1:4]
kegg_results <- list()
for(i in 1:4){
  eid <- convert_to_entrez(top4[[i]])
  eid <- as.integer(convert_to_entrez(top4[[1]]))
  ek <- enrichKEGG(
    gene = eid, organism = "hsa",
    pvalueCutoff = 0.05, qvalueCutoff = 0.2
  )
  kegg_results[[i]] <- ek
  write.csv(as.data.frame(ek), paste0("Top_Module_", i, "_KEGG.csv"), row.names = FALSE)
  print(
    dotplot(ek, showCategory=10) + ggtitle(paste0("Module ", i, " KEGG Enrichment"))
  )
}
largest_module <- top4[[1]]
sub_g <- induced_subgraph(g, vids = which(V(g)$symbol %in% largest_module))
ggraph(as_tbl_graph(sub_g), layout="fr") +
  geom_edge_link(alpha=.3) +
  geom_node_point(aes(color=regulation), size=4) +
  theme_void() +
  ggtitle("Largest Module (Walktrap)")
library(tidyverse)
library(clusterProfiler)
library(org.Hs.eg.db)
INPUT_FILE    <- file.path(INPUT_DIR, "Diff_Proteins_NR_A.vs.NR_B.xlsx")
OUTPUT_PREFIX <- "Figure2D.NRA.vs.NRB"
FC_UP   <- 1.5
FC_DOWN <- 0.66
P_THRESH <- 0.05
KEGG_PADJ_CUTOFF <- 0.05
df <- readxl::read_excel(INPUT_FILE)
clean_num <- function(x) {
  x2 <- ifelse(is.na(x), NA, as.character(x))
  x2 <- gsub(",", "", x2); x2 <- gsub("\\s+", "", x2)
  x2[x2 == ""] <- NA
  suppressWarnings(as.numeric(x2))
}
df <- df %>%
  mutate(Fold_Change = clean_num(Fold_Change),
         P_value = clean_num(P_value),
         FDR = clean_num(FDR),
         Gene_Name = as.character(Gene_Name))
all_gene_symbols <- df %>% filter(!is.na(Gene_Name), Gene_Name != "") %>%
  pull(Gene_Name) %>% unique()
all_map <- bitr(all_gene_symbols, fromType = "SYMBOL", toType = "ENTREZID",
                OrgDb = org.Hs.eg.db)
all_quantified_entrez <- unique(all_map$ENTREZID)
message("Universe: ", length(all_quantified_entrez), " ENTREZ IDs")
gsea_merged <- merge(
  x = gsea_input,
  y = gsea_map,
  by.x = "Gene_Name",
  by.y = "SYMBOL",
  all.x = FALSE
)
message("Total rows after merging: ", nrow(gsea_merged))
message("Unique ENTREZID count after merging: ", length(unique(gsea_merged$ENTREZID)))
gene_list <- gsea_merged$log2FC
names(gene_list) <- gsea_merged$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)
message("===== Final GSEA input vector validation =====")
message("Vector length: ", length(gene_list))
message("Top 5 up-regulated genes (ENTREZID): ", paste(names(head(gene_list)), collapse = ", "))
message("Top 5 log2FC values: ", paste(round(head(gene_list), 3), collapse = ", "))
message("Bottom 5 down-regulated genes (ENTREZID): ", paste(names(tail(gene_list)), collapse = ", "))
message("Any NA present: ", any(is.na(gene_list)))
message("Any duplicated names: ", any(duplicated(names(gene_list))))
set.seed(123)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(readr)
if (!is.numeric(gene_list) || is.null(names(gene_list))) {
  stop("gene_list format is incorrect; check the previous conversion step")
}
gene_list <- sort(gene_list, decreasing = TRUE)
msigdb_hallmark <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, entrez_gene)
message("Hallmark gene sets loaded, containing ", length(unique(msigdb_hallmark$gs_name)), "  pathways")
gsea_res <- GSEA(
  geneList      = gene_list,
  TERM2GENE     = msigdb_hallmark,
  minGSSize     = 15,
  maxGSSize     = 500,
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  verbose       = TRUE
)
message("Significant enriched Pathway count: ", nrow(as.data.frame(gsea_res)))
print(head(as.data.frame(gsea_res), 10))
saveRDS(gsea_res, file = "Fig.2D.NRA.vs.NRB.gsea_hallmark_result.rds")
gsea_df <- as.data.frame(gsea_res) %>%
  arrange(p.adjust)
write_csv(gsea_df, file = "Fig.2D.NRA.vs.NRB.gsea_hallmark_results.csv")
message("GSEAResults saved to  gsea_hallmark_results.csv")
p_gsea_multi <- dotplot(gsea_res, showCategory = 8) +
  scale_color_gradientn(
    colours = c("#2166AC", "#FFFFFF", "#B2182B"),
    name = "NES"
  ) +
  theme_bw(base_size = 14) +
  labs(title = "GSEA Hallmark Pathways")
ggsave("Fig.2D.NRA.vs.NRB.gsea_dotplot_top8.pdf", p_gsea_multi, width = 10, height = 7)
sym2entrez <- function(symbols) {
  if (length(symbols) == 0) return(character(0))
  mapped <- bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                 OrgDb = org.Hs.eg.db)
  if (nrow(mapped) == 0) return(character(0))
  unique(mapped$ENTREZID)
}
up_genes_sym <- df %>% filter(!is.na(Fold_Change), !is.na(P_value),
                              Fold_Change >= FC_UP, P_value < P_THRESH) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
down_genes_sym <- df %>% filter(!is.na(Fold_Change), !is.na(P_value),
                                Fold_Change <= FC_DOWN, P_value < P_THRESH) %>%
  pull(Gene_Name) %>% unique() %>% na.omit()
run_ora_full <- function(gene_entrez, label) {
  if (length(gene_entrez) < 3) return(tibble())
  ek <- enrichKEGG(gene = gene_entrez, organism = "hsa",
                   pvalueCutoff = 1, qvalueCutoff = 1,
                   pAdjustMethod = "BH",
                   universe = all_quantified_entrez,
                   minGSSize = 3, maxGSSize = 500)
  as.data.frame(ek) %>%
    mutate(Direction = label) %>%
    select(ID, Description, Count, GeneRatio, pvalue, p.adjust, qvalue, Direction)
}
ora_up   <- run_ora_full(sym2entrez(up_genes_sym),   "Up")
ora_down <- run_ora_full(sym2entrez(down_genes_sym), "Down")
ora_all  <- bind_rows(ora_up, ora_down)
if (nrow(ora_all) > 0) {
  ora_all <- ora_all %>% arrange(p.adjust)
  write.csv(ora_all, paste0(OUTPUT_PREFIX, "_ORA_KEGG_full.csv"), row.names = FALSE)
  sig   <- ora_all %>% filter(p.adjust < KEGG_PADJ_CUTOFF)
  trend <- ora_all %>% filter(pvalue < 0.05) %>%
    mutate(p.adjust = round(p.adjust, 3))
  message("ORA significant (adj.P<0.05): ", nrow(sig))
  message("ORA nominal (raw P<0.05): ", nrow(trend))
  print(trend %>% select(Description, pvalue, p.adjust, Direction))
} else {
  message("ORA: no terms at all")
}
library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)
vis_data <- ora_all %>%
  filter(pvalue < 0.05) %>%
  group_by(Direction) %>%
  slice_min(order_by = p.adjust, n = 15) %>%
  ungroup() %>%
  mutate(
    p.adjust = ifelse(p.adjust == 0, min(p.adjust[p.adjust > 0], na.rm = TRUE), p.adjust),
    logP   = -log10(p.adjust),
    Count  = as.numeric(Count),
    Dir_Label = factor(Direction, levels = c("Up", "Down"))
  ) %>%
  arrange(Dir_Label, p.adjust) %>%
  mutate(Description = factor(Description, levels = unique(Description)))
if (nrow(vis_data) == 0) {
  message("No terms with pvalue < 0.05 for visualization.")
} else {
  p <- ggplot(vis_data, aes(x = logP, y = Description)) +
    geom_point(aes(size = Count, color = Dir_Label), alpha = 0.85) +
    scale_color_manual(values = c("Up" = "#E63946", "Down" = "#457B9D"),
                       labels = c("Up-regulated", "Down-regulated")) +
    scale_size_continuous(range = c(3, 10), name = "Gene Count") +
    facet_wrap(~ Dir_Label, scales = "free_x", ncol = 2) +
    theme_bw(base_size = 12) +
    theme(
      strip.background = element_rect(fill = "grey90"),
      strip.text = element_text(face = "bold", size = 13),
      axis.text.y = element_text(size = 10),
      legend.position = "bottom",
      panel.grid.major.y = element_blank()
    ) +
    labs(
      x = expression(-log[10]("adjusted P-value")),
      y = NULL,
      title = "ORA KEGG Enrichment (Up vs Down)",
      subtitle = paste0("Significant terms (raw P Top15) | ",
                        "Adj.P cutoff: ", KEGG_PADJ_CUTOFF)
    )
  print(p)
  ggsave(paste0(OUTPUT_PREFIX, "_ORA_KEGG_bubble.pdf"),
         plot = p, width = 12, height = max(6, nrow(vis_data) * 0.35))
  ggsave(paste0(OUTPUT_PREFIX, "_ORA_KEGG_bubble.png"),
         plot = p, width = 12, height = max(6, nrow(vis_data) * 0.35), dpi = 300)
}
p <- p +
  geom_vline(xintercept = -log10(KEGG_PADJ_CUTOFF),
             linetype = "dashed", color = "grey40", linewidth = 0.6) +
  annotate("text", x = -log10(KEGG_PADJ_CUTOFF) + 0.1, y = Inf,
           label = paste0(""),
           hjust = 0, vjust = 1.5, size = 3.5, color = "grey40")
ggsave(paste0(OUTPUT_PREFIX, "_ORA_KEGG_bubble.pdf"),
       plot = p, width = 15, height = max(6, nrow(vis_data) * 0.35))
ggsave(paste0(OUTPUT_PREFIX, "_ORA_KEGG_bubble.png"),
       plot = p, width = 15, height = max(6, nrow(vis_data) * 0.35), dpi = 300)
library(tidyverse)
library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
prot_raw <- read.table(
  "protein_expression.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE
)
colnames(prot_raw)
sample_cols <- grep("^B-(R|NR)-", colnames(prot_raw), value = TRUE)
expr <- prot_raw %>%
  dplyr::select(Gene_Name, all_of(sample_cols)) %>%
  filter(!is.na(Gene_Name)) %>%
  distinct(Gene_Name, .keep_all = TRUE)
expr_mat <- expr %>%
  column_to_rownames("Gene_Name") %>%
  as.data.frame()
datExpr <- t(expr_mat)
dim(datExpr)
rownames(datExpr)
colnames(datExpr)[1:5]
datExpr <- datExpr[, colMeans(is.na(datExpr)) < 0.3]
datExpr <- apply(datExpr, 2, function(x){
  x[is.na(x)] <- median(x, na.rm = TRUE)
  x
}) %>% as.data.frame()
vars <- apply(datExpr, 2, var)
datExpr <- datExpr[, vars > quantile(vars, 0.5)]
dim(datExpr)
library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()
gsg <- goodSamplesGenes(datExpr, verbose = 3)
gsg$allOK
clinical <- read_excel(file.path(INPUT_DIR, "Figure3/clinical_data.xlsx"))
clinical <- clinical %>%
  mutate(
    Number = as.character(Number),
    Number = str_trim(Number)
  ) %>%
  filter(Number %in% rownames(datExpr))
table(clinical$Number)
nrow(clinical)
trait <- clinical %>%
  select(
    Number,
    `Disease duration`,
    `Age at first onset`,
    `Baseline SALT`,
    `Reduction in SALT score at 3 months post-treatment`,
    `Reduction in SALT score at 6 months post-treatment`,
    `Nail involvement`,
    `Atopic comorbidities`,
    `Total IgE level`,
    `25-OH-VD level`
  ) %>%
  as.data.frame()
trait <- trait[match(rownames(datExpr), trait$Number), ]
rownames(trait) <- trait$Number
trait$Number <- NULL
all(rownames(datExpr) == rownames(trait))
powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  networkType = "signed",
  corFnc = "bicor",
  verbose = 5
)
softPower <- 14
plot(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab = "Soft Threshold (power)",
     ylab = "Scale Free Topology Model Fit",
     type = "n")
text(sft$fitIndices[,1],
     -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels = powers,
     col = "red")
net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "signed",
  corType = "bicor",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  numericLabels = TRUE,
  saveTOMs = FALSE,
  verbose = 3
)
moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
MEs <- orderMEs(net$MEs)
length(moduleLabels) == ncol(datExpr)
length(moduleColors) == ncol(datExpr)
nrow(datExpr) == nrow(MEs)
moduleTraitCor <- cor(MEs, trait, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))
moduleTraitCor
moduleTraitPvalue
library(tidyverse)
cor_df  <- moduleTraitCor  %>%
  as.data.frame() %>%
  rownames_to_column("Module")
pval_df <- moduleTraitPvalue %>%
  as.data.frame() %>%
  rownames_to_column("Module")
cor_long  <- pivot_longer(cor_df,  -Module, names_to = "Trait", values_to = "Correlation")
pval_long <- pivot_longer(pval_df, -Module, names_to = "Trait", values_to = "Pvalue")
moduleTrait <- left_join(cor_long, pval_long, by = c("Module", "Trait"))
write.csv(moduleTrait, "moduleTraitCor_Pvalue.csv", row.names = FALSE)
me_numbers <- as.numeric(sub("ME", "", colnames(MEs)))
me_colors <- labels2colors(me_numbers)
data.frame(
  ME = colnames(MEs),
  Color = me_colors
)
par(mar = c(15, 8, 2, 2))
labeledHeatmap(
  Matrix       = moduleTraitCor,
  xLabels      = colnames(trait),
  yLabels      = yLabels_color,
  ySymbols     = yLabels_color,
  colorLabels  = FALSE,
  colors       = blueWhiteRed(50),
  textMatrix   = paste0(
    signif(moduleTraitCor, 2), "\n(",
    signif(moduleTraitPvalue, 1), ")"
  ),
  setStdMargins= FALSE,
  cex.text     = 0.6,
  cex.lab      = 0.8,
  zlim         = c(-1, 1)
)
kME <- signedKME(datExpr, MEs, corFnc = "bicor")
kME_df <- as.data.frame(kME)
kME_df$Gene <- colnames(datExpr)
kME_df$ModuleColor <- moduleColors
hub_all <- lapply(unique(moduleColors), function(col){
  if(col == "grey") return(NULL)
  me_col  <- paste0("ME", which(labels2colors(sort(unique(moduleLabels))) == col) - 1)
  kme_col <- paste0("kME", sub("ME", "", me_col))
  idx <- which(kME_df$ModuleColor == col)
  if(length(idx) == 0) return(NULL)
  data.frame(
    Gene   = kME_df$Gene[idx],
    Module = col,
    kME    = kME_df[idx, kme_col],
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(abs(kME) > 0.8)
}) |> dplyr::bind_rows()
write.csv(hub_all, "WGCNA_hub_proteins_kME0.8.csv", row.names = FALSE)
library(ggplot2)
plot_kME_bar <- function(module_color, top_n = 20){
  df <- hub_all %>%
    filter(Module == module_color) %>%
    arrange(desc(abs(kME))) %>%
    head(top_n)
  ggplot(df, aes(x = reorder(Gene, kME), y = kME)) +
    geom_col(fill = module_color) +
    coord_flip() +
    labs(
      title = paste0("Top Hub Proteins in ", module_color, " module"),
      x = NULL,
      y = "kME"
    ) +
    theme_bw()
}
pdf("Figure_kME_barplot_blue.pdf", width = 6, height = 5)
plot_kME_bar("blue", 20)
dev.off()
pdf("Figure_kME_barplot_green.pdf", width = 6, height = 5)
plot_kME_bar("green", 20)
dev.off()
TOM <- TOMsimilarityFromExpr(datExpr, power = softPower)
colnames(TOM) <- rownames(TOM) <- colnames(datExpr)
module <- "blue"
probes <- colnames(datExpr)
inModule <- moduleColors == module
modProbes <- probes[inModule]
modTOM <- TOM[inModule, inModule]
cyt <- exportNetworkToCytoscape(
  modTOM,
  edgeFile = paste0("CytoscapeInput_edges_", module, ".txt"),
  nodeFile = paste0("CytoscapeInput_nodes_", module, ".txt"),
  weighted = TRUE,
  threshold = 0.1,
  nodeNames = modProbes,
  nodeAttr = moduleColors[inModule]
)
library(igraph)
library(ggraph)
library(tidygraph)
TOM <- TOMsimilarityFromExpr(datExpr, power = softPower)
module      <- "green"
inModule    <- moduleColors == module
modProbes   <- colnames(datExpr)[inModule]
modTOM      <- TOM[inModule, inModule]
edge_df <- as.data.frame(as.table(modTOM)) %>%
  filter(Freq > 0.1) %>%
  rename(from = Var1, to = Var2, weight = Freq)
g <- graph_from_data_frame(edge_df, directed = FALSE)
V(g)$degree  <- degree(g)
V(g)$name    <- modProbes
V(g)$color   <- "green"
ggraph(g, layout = "fr") +
  geom_edge_link(aes(width = weight), alpha = 0.5, colour = "grey60") +
  scale_edge_width(range = c(0.3, 3)) +
  geom_node_point(aes(size = degree), fill = "green", shape = 21) +
  scale_size_continuous(range = c(3, 12)) +
  geom_node_text(aes(label = name), size = 2.5, repel = TRUE) +
  theme_graph() +
  labs(title = "WGCNA green module network (TOM > 0.1)")
ggsave("green_module_static.pdf", width = 8, height = 8)
library(clusterProfiler)
library(org.Hs.eg.db)
hub_genes <- hub_all %>%
  filter(Module == "green") %>%
  pull(Gene)
gene_entrez <- bitr(
  hub_genes,
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)
kegg <- enrichKEGG(
  gene = gene_entrez$ENTREZID,
  organism = "hsa",
  pvalueCutoff = 0.05
)
pdf("Figure_KEGG_green_hub.pdf", width = 7, height = 5)
dotplot(kegg, showCategory = 15)
dev.off()
library(tidyverse)
library(WGCNA)
library(glmnet)
library(randomForest)
library(caret)
library(patchwork)
dim(datExpr)
head(hub_all)
hub_genes <- unique(hub_all$Gene)
expr_hub <- datExpr[, hub_genes, drop = FALSE]
y_3m <- trait$`Reduction in SALT score at 3 months post-treatment`
y_6m <- trait$`Reduction in SALT score at 6 months post-treatment`
hub_cor <- data.frame(
  Gene = colnames(expr_hub),
  Cor_3m = NA,
  P_3m   = NA,
  Cor_6m = NA,
  P_6m   = NA
)
for (g in hub_cor$Gene) {
  x <- expr_hub[, g]
  hub_cor[hub_cor$Gene == g, "Cor_3m"] <- bicor(x, y_3m, use = "pairwise.complete.obs")
  hub_cor[hub_cor$Gene == g, "P_3m"]   <- corPvalueStudent(
    hub_cor[hub_cor$Gene == g, "Cor_3m"],
    nSamples = sum(!is.na(x) & !is.na(y_3m))
  )
  hub_cor[hub_cor$Gene == g, "Cor_6m"] <- bicor(x, y_6m, use = "pairwise.complete.obs")
  hub_cor[hub_cor$Gene == g, "P_6m"]   <- corPvalueStudent(
    hub_cor[hub_cor$Gene == g, "Cor_6m"],
    nSamples = sum(!is.na(x) & !is.na(y_6m))
  )
}
hub_sig_3m <- hub_cor %>%
  filter(abs(Cor_3m) > 0.3)
hub_sig_6m <- hub_cor %>%
  filter(abs(Cor_6m) > 0.3)
X_3m <- expr_hub[, hub_sig_3m$Gene, drop = FALSE]
X_6m <- expr_hub[, hub_sig_6m$Gene, drop = FALSE]
X_3m <- scale(X_3m)
X_6m <- scale(X_6m)
set.seed(123)
cv_lasso_3m <- cv.glmnet(
  x = as.matrix(X_3m),
  y = y_3m,
  alpha = 1,
  family = "gaussian",
  nfolds = 5
)
coef_3m <- coef(cv_lasso_3m, s = "lambda.min")
lasso_genes_3m <- rownames(coef_3m)[coef_3m[,1] != 0]
lasso_genes_3m <- setdiff(lasso_genes_3m, "(Intercept)")
lasso_genes_3m
lambda_loose <- cv_lasso_3m$lambda.min * 0.5
coef_loose <- coef(cv_lasso_3m$glmnet.fit, s = lambda_loose)
lasso_genes_3m <- rownames(coef_loose)[coef_loose[,1] != 0]
lasso_genes_3m <- setdiff(lasso_genes_3m, "(Intercept)")
lasso_genes_3m
library(glmnet)
plot(cv_lasso_3m)
abline(v = log(cv_lasso_3m$lambda.min), col = "red", lty = 2)
abline(v = log(lambda_loose), col = "blue", lty = 2)
legend("topright",
       legend = c("lambda.min", "relaxed lambda"),
       col = c("red", "blue"),
       lty = 2)
lambda_seq <- cv_lasso_3m$glmnet.fit$lambda
lasso_list <- lapply(
  lambda_seq[lambda_seq < cv_lasso_3m$lambda.min],
  function(lam) {
    co <- coef(cv_lasso_3m$glmnet.fit, s = lam)
    setdiff(rownames(co)[co[,1] != 0], "(Intercept)")
  }
)
lasso_freq <- table(unlist(lasso_list))
lasso_freq <- sort(lasso_freq, decreasing = TRUE)
lasso_freq
lasso_df <- data.frame(
  Gene  = names(lasso_freq),
  LASSO_freq  = as.numeric(lasso_freq),
  stringsAsFactors = FALSE
)
write.csv(lasso_df, "robustness_genes_frequency.csv", row.names = FALSE)
lasso_genes_3m <- c("NDUFS1","COX5A","PF4","RTN2","PTGS1","PGRMC1","STIM1")
df_lm <- data.frame(
  y = y_3m,
  X_3m[, lasso_genes_3m, drop = FALSE]
)
fit_lm <- lm(y ~ ., data = df_lm)
summary(fit_lm)
library(broom)
library(ggplot2)
coef_df <- tidy(fit_lm, conf.int = TRUE) %>%
  filter(term != "(Intercept)")
ggplot(coef_df,
       aes(x = estimate,
           y = reorder(term, estimate))) +
  geom_point(size = 2) +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high),
    height = 0.2
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_classic(base_size = 13) +
  labs(
    x = "Regression coefficient (β)",
    y = NULL,
    title = "Multivariable linear regression of hub proteins (3-month response)"
  )
model_sum <- summary(fit_lm)
R2  <- model_sum$r.squared
adjR2 <- model_sum$adj.r.squared
p_model <- pf(
  model_sum$fstatistic[1],
  model_sum$fstatistic[2],
  model_sum$fstatistic[3],
  lower.tail = FALSE
)
label_text <- paste0(
  "Adjusted R² = ", round(adjR2, 3), "\n",
  "Model p = ", signif(p_model, 3)
)
df_lm$pred <- predict(fit_lm)
ggplot(df_lm, aes(x = pred, y = y)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE, color = "steelblue") +
  annotate(
    "text",
    x = Inf, y = -Inf,
    label = label_text,
    hjust = 1.1, vjust = -0.5,
    size = 4
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = "Predicted SALT reduction",
    y = "Observed SALT reduction",
    title = "Model performance for 3-month SALT reduction"
  )
library(dplyr)
lasso_df_plot <- lasso_df %>%
  arrange(desc(LASSO_freq)) %>%
  slice_head(n = 35)
ggplot(lasso_df_plot,
       aes(x = reorder(Gene, LASSO_freq),
           y = LASSO_freq)) +
  geom_col(fill = "#4E79A7", width = 0.7) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Stability of hub proteins across LASSO penalties (3-month response)",
    x = NULL,
    y = "Selection frequency across λ values"
  )
lasso_df_plot <- lasso_df_plot %>%
  left_join(
    hub_all %>% dplyr::select(Gene, Module),
    by = "Gene"
  )
module_levels <- unique(lasso_df_plot$Module)
module_colors <- setNames(module_levels, module_levels)
ggplot(lasso_df_plot,
       aes(x = reorder(Gene, LASSO_freq),
           y = LASSO_freq,
           fill = Module)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = module_colors) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Stable LASSO-selected hub proteins (3-month response)",
    x = NULL,
    y = "Selection frequency across λ values",
    fill = "WGCNA module"
  )
genes_all <- unique(unlist(lasso_list))
select_mat <- sapply(
  lasso_list,
  function(glist) genes_all %in% glist
)
rownames(select_mat) <- genes_all
library(reshape2)
select_df <- melt(select_mat)
colnames(select_df) <- c("Gene", "Lambda_idx", "Selected")
top_genes <- lasso_df_plot$Gene
select_df <- select_df %>% filter(Gene %in% top_genes)
ggplot(select_df,
       aes(x = Lambda_idx, y = Gene, fill = Selected)) +
  geom_tile() +
  scale_fill_manual(values = c("white", "#E15759")) +
  theme_minimal(base_size = 11) +
  labs(
    title = "LASSO selection path across λ values (3-month response)",
    x = "λ index (from strong → weak penalty)",
    y = NULL,
    fill = "Selected"
  )
library(randomForest)
set.seed(123)
rf_3m <- randomForest(
  x = X_3m,
  y = y_3m,
  importance = TRUE,
  ntree = 1000
)
rf_imp_3m <- importance(rf_3m) %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  arrange(desc(`%IncMSE`))
write.csv(rf_imp_3m, "3m_random_forest_importance.csv", row.names = FALSE)
varImpPlot(rf_3m)
library(dplyr)
library(tibble)
imp_mat <- as.matrix(importance(rf_3m, type = 1))
rf_imp_3m <- imp_mat %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  arrange(desc(`%IncMSE`))
rf_imp_top <- rf_imp_3m %>%
  dplyr::slice(1:35)
library(ggplot2)
ggplot(rf_imp_top,
       aes(x = reorder(Gene, `%IncMSE`),
           y = `%IncMSE`)) +
  geom_col(fill = "#2C7FB8", width = 0.7) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Random Forest Feature Importance (3-month response)",
    x = NULL,
    y = "% Increase in MSE"
  )
library(dplyr)
library(tibble)
rf_imp_raw <- importance(rf_3m, type = 1)
rf_imp_3m <- data.frame(
  Gene = rownames(rf_imp_raw),
  IncMSE = as.numeric(rf_imp_raw[, 1]),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(IncMSE))
rf_imp_top <- rf_imp_3m %>% slice_head(n = 35)
rf_imp_top <- rf_imp_top %>%
  left_join(
    hub_all %>% dplyr::select(Gene, Module),
    by = "Gene"
  )
module_levels <- unique(rf_imp_top$Module)
module_colors <- setNames(module_levels, module_levels)
ggplot(rf_imp_top,
       aes(x = reorder(Gene, IncMSE),
           y = IncMSE,
           fill = Module)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = module_colors) +
  theme_classic(base_size = 13) +
  labs(
    title = "Random Forest importance of hub proteins (3m)",
    x = NULL,
    y = "% Increase in MSE",
    fill = "WGCNA module"
  )
lambda_seq <- cv_lasso_3m$glmnet.fit$lambda
lasso_list <- lapply(
  lambda_seq[lambda_seq < cv_lasso_3m$lambda.min],
  function(lam) {
    co <- coef(cv_lasso_3m$glmnet.fit, s = lam)
    setdiff(rownames(co)[co[,1] != 0], "(Intercept)")
  }
)
lasso_freq <- table(unlist(lasso_list))
lasso_freq <- sort(lasso_freq, decreasing = TRUE)
lasso_freq
lasso_df <- data.frame(
  Gene = names(lasso_freq),
  LASSO_freq = as.numeric(lasso_freq),
  stringsAsFactors = FALSE
)
rf_imp_df <- data.frame(
  Gene = rownames(rf_imp_raw),
  IncMSE = rf_imp_raw[,1],
  stringsAsFactors = FALSE
) %>% arrange(desc(IncMSE))
top_n <- 35
lasso_top <- lasso_df %>% slice_head(n = top_n)
rf_top    <- rf_imp_df %>% slice_head(n = top_n)
consensus_genes <- intersect(lasso_top$Gene, rf_top$Gene)
consensus_genes
consensus_df <- lasso_top %>%
  inner_join(rf_top, by = "Gene") %>%
  arrange(desc(LASSO_freq))
write.csv(consensus_df,
          "Consensus_hub_genes_3m_LASSO_RF.csv",
          row.names = FALSE)
consensus_df %>%
  mutate(Gene = reorder(Gene, LASSO_freq)) %>%
  ggplot(aes(x = Gene)) +
  geom_col(aes(y = LASSO_freq, fill = "LASSO"), width = 0.6) +
  geom_point(aes(y = IncMSE * max(LASSO_freq) / max(IncMSE), colour = "RF"), size = 3) +
  coord_flip() +
  scale_fill_manual(values = c("LASSO" = "steelblue")) +
  scale_color_manual(values = c("RF" = "firebrick")) +
  guides(fill  = guide_legend(title = NULL),
         color = guide_legend(title = NULL)) +
  theme_classic() +
  labs(y = "LASSO frequency / RF importance (scaled)",
       title = "Consensus hub proteins (3m response)")
library(ggplot2)
library(patchwork)
genes <- consensus_genes
p_list <- lapply(genes, function(g) {
  df <- data.frame(
    Expr = datExpr[, g],
    SALT_3m = y_3m
  )
  fit <- lm(SALT_3m ~ Expr, data = df)
  s   <- summary(fit)
  r2 <- s$r.squared
  p  <- s$coefficients[2, 4]
  label_txt <- paste0(
    "R² = ", sprintf("%.2f", r2), "\n",
    "p = ", format.pval(p, digits = 2)
  )
  ggplot(df, aes(x = Expr, y = SALT_3m)) +
    geom_point(size = 2, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "steelblue") +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = label_txt,
      hjust = 1.1, vjust = 1.2,
      size = 3.5
    ) +
    theme_classic(base_size = 12) +
    labs(
      title = g,
      x = "Protein expression",
      y = "Reduction in SALT (3m)"
    )
})
wrap_plots(p_list, ncol = 3)
set.seed(123)
cv_lasso_6m <- cv.glmnet(
  x = as.matrix(X_6m),
  y = y_6m,
  alpha = 1,
  family = "gaussian",
  nfolds = 5
)
lambda_loose <- cv_lasso_6m$lambda.min * 0.5
coef_loose <- coef(cv_lasso_6m$glmnet.fit, s = lambda_loose)
lasso_genes_6m <- rownames(coef_loose)[coef_loose[,1] != 0]
lasso_genes_6m <- setdiff(lasso_genes_6m, "(Intercept)")
lasso_genes_6m
lambda_seq <- cv_lasso_6m$glmnet.fit$lambda
lasso_list <- lapply(
  lambda_seq[lambda_seq < cv_lasso_6m$lambda.min],
  function(lam) {
    co <- coef(cv_lasso_6m$glmnet.fit, s = lam)
    setdiff(rownames(co)[co[,1] != 0], "(Intercept)")
  }
)
lasso_freq <- table(unlist(lasso_list))
lasso_freq <- sort(lasso_freq, decreasing = TRUE)
lasso_freq
lasso_df <- data.frame(
  Gene  = names(lasso_freq),
  LASSO_freq  = as.numeric(lasso_freq),
  stringsAsFactors = FALSE
)
df_lm <- data.frame(
  y = y_6m,
  X_6m[, lasso_genes_6m, drop = FALSE]
)
fit_lm <- lm(y ~ ., data = df_lm)
summary(fit_lm)
library(broom)
library(ggplot2)
coef_df <- tidy(fit_lm, conf.int = TRUE) %>%
  filter(term != "(Intercept)")
ggplot(coef_df,
       aes(x = estimate,
           y = reorder(term, estimate))) +
  geom_point(size = 2) +
  geom_errorbarh(
    aes(xmin = conf.low, xmax = conf.high),
    height = 0.2
  ) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  theme_classic(base_size = 13) +
  labs(
    x = "Regression coefficient (β)",
    y = NULL,
    title = "Multivariable linear regression of hub proteins (6-month response)"
  )
model_sum <- summary(fit_lm)
R2  <- model_sum$r.squared
adjR2 <- model_sum$adj.r.squared
p_model <- pf(
  model_sum$fstatistic[1],
  model_sum$fstatistic[2],
  model_sum$fstatistic[3],
  lower.tail = FALSE
)
label_text <- paste0(
  "Adjusted R² = ", round(adjR2, 3), "\n",
  "Model p = ", signif(p_model, 3)
)
df_lm$pred <- predict(fit_lm)
ggplot(df_lm, aes(x = pred, y = y)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = FALSE, color = "steelblue") +
  annotate(
    "text",
    x = Inf, y = -Inf,
    label = label_text,
    hjust = 1.1, vjust = -0.5,
    size = 4
  ) +
  theme_classic(base_size = 13) +
  labs(
    x = "Predicted SALT reduction",
    y = "Observed SALT reduction",
    title = "Model performance for 6-month SALT reduction"
  )
library(dplyr)
lasso_df_plot <- lasso_df %>%
  arrange(desc(LASSO_freq)) %>%
  slice_head(n = 35)
ggplot(lasso_df_plot,
       aes(x = reorder(Gene, LASSO_freq),
           y = LASSO_freq)) +
  geom_col(fill = "#4E79A7", width = 0.7) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Stability of hub proteins across LASSO penalties (6-month response)",
    x = NULL,
    y = "Selection frequency across λ values"
  )
lasso_df_plot <- lasso_df_plot %>%
  left_join(
    hub_all %>% dplyr::select(Gene, Module),
    by = "Gene"
  )
module_levels <- unique(lasso_df_plot$Module)
module_colors <- setNames(module_levels, module_levels)
ggplot(lasso_df_plot,
       aes(x = reorder(Gene, LASSO_freq),
           y = LASSO_freq,
           fill = Module)) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = module_colors) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Stable LASSO-selected hub proteins (6-month response)",
    x = NULL,
    y = "Selection frequency across λ values",
    fill = "WGCNA module"
  )
genes_all <- unique(unlist(lasso_list))
select_mat <- sapply(
  lasso_list,
  function(glist) genes_all %in% glist
)
rownames(select_mat) <- genes_all
library(reshape2)
select_df <- melt(select_mat)
colnames(select_df) <- c("Gene", "Lambda_idx", "Selected")
top_genes <- lasso_df_plot$Gene
select_df <- select_df %>% filter(Gene %in% top_genes)
ggplot(select_df,
       aes(x = Lambda_idx, y = Gene, fill = Selected)) +
  geom_tile() +
  scale_fill_manual(values = c("white", "#E15759")) +
  theme_minimal(base_size = 11) +
  labs(
    title = "LASSO selection path across λ values (6-month response)",
    x = "λ index (from strong → weak penalty)",
    y = NULL,
    fill = "Selected"
  )
library(randomForest)
set.seed(123)
rf_6m <- randomForest(
  x = X_6m,
  y = y_6m,
  importance = TRUE,
  ntree = 1000
)
rf_imp_6m <- importance(rf_6m) %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  arrange(desc(`%IncMSE`))
write.csv(rf_imp_6m, "6m_random_forest_importance.csv", row.names = FALSE)
varImpPlot(rf_6m)
library(dplyr)
library(tibble)
imp_mat <- as.matrix(importance(rf_6m, type = 1))
rf_imp_6m <- imp_mat %>%
  as.data.frame() %>%
  rownames_to_column("Gene") %>%
  arrange(desc(`%IncMSE`))
rf_imp_top <- rf_imp_6m %>%
  dplyr::slice(1:35)
library(ggplot2)
ggplot(rf_imp_top,
       aes(x = reorder(Gene, `%IncMSE`),
           y = `%IncMSE`)) +
  geom_col(fill = "#2C7FB8", width = 0.7) +
  coord_flip() +
  theme_classic(base_size = 13) +
  labs(
    title = "Random Forest Feature Importance (6-month response)",
    x = NULL,
    y = "% Increase in MSE"
  )
library(dplyr)
library(tibble)
rf_imp_raw <- importance(rf_6m, type = 1)
rf_imp_6m <- data.frame(
  Gene = rownames(rf_imp_raw),
  IncMSE = as.numeric(rf_imp_raw[, 1]),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(IncMSE))
rf_imp_top <- rf_imp_6m %>% slice_head(n = 35)
rf_imp_top <- rf_imp_top %>%
  left_join(
    hub_all %>% dplyr::select(Gene, Module),
    by = "Gene"
  )
module_levels <- unique(rf_imp_top$Module)
module_colors <- setNames(module_levels, module_levels)
ggplot(rf_imp_top,
       aes(x = reorder(Gene, IncMSE),
           y = IncMSE,
           fill = Module)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = module_colors) +
  theme_classic(base_size = 13) +
  labs(
    title = "Random Forest importance of hub proteins (6m)",
    x = NULL,
    y = "% Increase in MSE",
    fill = "WGCNA module"
  )
lambda_seq <- cv_lasso_6m$glmnet.fit$lambda
lasso_list <- lapply(
  lambda_seq[lambda_seq < cv_lasso_6m$lambda.min],
  function(lam) {
    co <- coef(cv_lasso_6m$glmnet.fit, s = lam)
    setdiff(rownames(co)[co[,1] != 0], "(Intercept)")
  }
)
lasso_freq <- table(unlist(lasso_list))
lasso_freq <- sort(lasso_freq, decreasing = TRUE)
lasso_freq
lasso_df <- data.frame(
  Gene = names(lasso_freq),
  LASSO_freq = as.numeric(lasso_freq),
  stringsAsFactors = FALSE
)
rf_imp_df <- data.frame(
  Gene = rownames(rf_imp_raw),
  IncMSE = rf_imp_raw[,1],
  stringsAsFactors = FALSE
) %>% arrange(desc(IncMSE))
top_n <- 15
lasso_top <- lasso_df %>% slice_head(n = top_n)
rf_top    <- rf_imp_df %>% slice_head(n = top_n)
consensus_genes <- intersect(lasso_top$Gene, rf_top$Gene)
consensus_genes
consensus_df <- lasso_top %>%
  inner_join(rf_top, by = "Gene") %>%
  arrange(desc(LASSO_freq))
write.csv(consensus_df,
          "Consensus_hub_genes_6m_LASSO_RF.csv",
          row.names = FALSE)
consensus_df %>%
  mutate(Gene = reorder(Gene, LASSO_freq)) %>%
  ggplot(aes(x = Gene)) +
  geom_col(aes(y = LASSO_freq, fill = "LASSO"), width = 0.6) +
  geom_point(aes(y = IncMSE * max(LASSO_freq) / max(IncMSE), colour = "RF"), size = 3) +
  coord_flip() +
  scale_fill_manual(values = c("LASSO" = "steelblue")) +
  scale_color_manual(values = c("RF" = "firebrick")) +
  guides(fill  = guide_legend(title = NULL),
         color = guide_legend(title = NULL)) +
  theme_classic() +
  labs(y = "LASSO frequency / RF importance (scaled)",
       title = "Consensus hub proteins (6m response)")
library(ggplot2)
library(patchwork)
genes <- consensus_genes
p_list <- lapply(genes, function(g) {
  df <- data.frame(
    Expr = datExpr[, g],
    SALT_6m = y_6m
  )
  fit <- lm(SALT_6m ~ Expr, data = df)
  s   <- summary(fit)
  r2 <- s$r.squared
  p  <- s$coefficients[2, 4]
  label_txt <- paste0(
    "R² = ", sprintf("%.2f", r2), "\n",
    "p = ", format.pval(p, digits = 2)
  )
  ggplot(df, aes(x = Expr, y = SALT_6m)) +
    geom_point(size = 2, alpha = 0.8) +
    geom_smooth(method = "lm", se = TRUE, color = "steelblue") +
    annotate(
      "text",
      x = Inf, y = Inf,
      label = label_txt,
      hjust = 1.1, vjust = 1.2,
      size = 3.5
    ) +
    theme_classic(base_size = 12) +
    labs(
      title = g,
      x = "Protein expression",
      y = "Reduction in SALT (6m)"
    )
})
wrap_plots(p_list, ncol = 3)
library(tidyverse); library(readxl); library(GSVA); library(msigdbr)
library(ComplexHeatmap); library(limma); library(ggpubr); library(circlize)
raw <- read_excel(file.path(INPUT_DIR, "Figure4/Diff_Proteins_Fig4c.xlsx"))
sample_cols <- grep("^[AB]-[NR]+-\\d+$", names(raw), value = TRUE)
br_cols  <- sort(grep("^B-R-",  sample_cols, value = TRUE))
bnr_cols <- sort(grep("^B-NR-", sample_cols, value = TRUE))
mat <- raw %>% dplyr::select(Gene_Name, all_of(c(br_cols, bnr_cols))) %>%
  filter(!is.na(Gene_Name), Gene_Name != "") %>%
  group_by(Gene_Name) %>% summarise(across(all_of(c(br_cols, bnr_cols)),
                                           ~ mean(., na.rm = TRUE)), .groups = "drop") %>%
  column_to_rownames("Gene_Name") %>% as.matrix()
storage.mode(mat) <- "numeric"
mat <- log2(mat + 1)
na_idx <- is.na(mat)
if (any(na_idx)) mat[na_idx] <- quantile(mat[!na_idx], 0.01, na.rm = TRUE)
group_vec <- ifelse(grepl("^B-R-", colnames(mat)), "BR", "BNR")
sample_meta <- data.frame(Group = factor(group_vec, levels = c("BR","BNR")))
rownames(sample_meta) <- colnames(mat)
curated <- c("HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_INFLAMMATORY_RESPONSE",
             "HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_INTERFERON_ALPHA_RESPONSE",
             "HALLMARK_IL6_JAK_STAT3_SIGNALING","HALLMARK_IL2_STAT5_SIGNALING",
             "HALLMARK_ALLOGRAFT_REJECTION","HALLMARK_COMPLEMENT","HALLMARK_COAGULATION",
             "HALLMARK_WNT_BETA_CATENIN_SIGNALING","HALLMARK_TGF_BETA_SIGNALING",
             "HALLMARK_HYPOXIA","HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY","HALLMARK_APOPTOSIS")
hallmark_all <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::filter(gs_name %in% curated) %>% dplyr::select(gs_name, gene_symbol)
hallmark_list <- split(hallmark_all$gene_symbol, hallmark_all$gs_name)
hallmark_list <- lapply(hallmark_list, unique)
overlap <- intersect(rownames(mat), unique(unlist(hallmark_list)))
message("Proteins mapping to selected Hallmark sets: ", length(overlap))
mat_f <- mat[rownames(mat) %in% overlap, , drop = FALSE]
hallmark_list_f <- lapply(hallmark_list, function(g) intersect(g, rownames(mat_f)))
hallmark_list_f <- hallmark_list_f[lengths(hallmark_list_f) > 0]
diag_df <- data.frame(
  Pathway   = names(hallmark_list),
  Total     = lengths(hallmark_list),
  InMatrix  = lengths(lapply(hallmark_list, function(g) intersect(g, rownames(mat)))),
  stringsAsFactors = FALSE
)
diag_df$Survive_minSize5 <- diag_df$InMatrix >= 5
print(diag_df[order(diag_df$InMatrix), ], row.names = FALSE)
cat("\nPassing minSize=5 Pathway count:", sum(diag_df$Survive_minSize5), "/", nrow(diag_df), "\n")
set.seed(20251202)
gsva_param <- gsvaParam(
  exprData    = mat_f,
  geneSets    = hallmark_list_f,
  minSize     = 1,
  maxSize     = 500,
  kcdf        = "Gaussian"
)
gsva_scores <- gsva(gsva_param, verbose = TRUE)
mat_heat <- t(scale(t(gsva_scores)))
col_annot <- data.frame(Group = sample_meta$Group); rownames(col_annot) <- rownames(sample_meta)
group_col <- c("BR" = "#E64B35FF", "BNR" = "#4DBBD5FF")
ha_col <- HeatmapAnnotation(df = col_annot, col = list(Group = group_col),
                            annotation_name_side = "left")
ht <- Heatmap(mat_heat, name = "z-score", top_annotation = ha_col,
              cluster_rows = TRUE, cluster_columns = TRUE, show_row_names = TRUE,
              show_column_names = FALSE, row_names_gp = gpar(fontsize = 9),
              column_split = sample_meta$Group, width = unit(8, "cm"),
              heatmap_legend_param = list(title = "GSVA z-score"))
pdf("Figure4G_GSVA_heatmap.pdf", width = 12, height = 4); draw(ht); dev.off()
gsva_df <- as.data.frame(gsva_scores)
gsva_df$Pathway <- rownames(gsva_scores)
gsva_long <- gsva_df %>%
  pivot_longer(cols = -Pathway, names_to = "SampleID", values_to = "GSVA_score") %>%
  left_join(sample_meta %>% rownames_to_column("SampleID"), by = "SampleID")
stat_res <- gsva_long %>%
  group_by(Pathway) %>%
  summarise(
    median_BR  = median(GSVA_score[Group == "BR"]),
    median_BNR = median(GSVA_score[Group == "BNR"]),
    p_value    = wilcox.test(GSVA_score ~ Group, exact = FALSE)$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    adj_p     = p.adjust(p_value, method = "BH"),
    direction = ifelse(median_BR > median_BNR, "Higher in BR", "Higher in BNR"),
    sig       = adj_p < 0.05
  ) %>%
  arrange(desc(abs(median_BR - median_BNR)))
gsva_long_plot <- gsva_long %>%
  left_join(stat_res %>% select(Pathway, median_BR, median_BNR), by = "Pathway")
p_box <- ggplot(gsva_long_plot,
                aes(x = Group, y = GSVA_score, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.2, size = 1.2, alpha = 0.6) +
  facet_wrap(~ reorder(Pathway, -abs(median_BR - median_BNR)),
             scales = "free_y", ncol = 4) +
  scale_fill_manual(values = group_col) +
  theme_bw() +
  theme(strip.text = element_text(size = 8),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Pathway activation score (Z-score)", x = "")
ggsave("Figure4H_zscore_boxplot.pdf", p_box, width = 12, height = 8)
p_dot <- ggplot(stat_res, aes(x = reorder(Pathway, -log10(adj_p)),
                              y = -log10(adj_p), color = direction)) +
  geom_point(size = 3) +
  coord_flip() +
  theme_bw() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "", y = "-log10(BH adj p)")
ggsave("Figure4I_GSVA_dotplot.pdf", p_dot, width = 7, height = 6)
mat_z <- t(scale(t(mat_f)))
pathway_score <- sapply(hallmark_list_f, function(g) {
  colMeans(mat_z[g, , drop = FALSE], na.rm = TRUE)
})
gsva_scores <- t(pathway_score)
ssgsea_param <- ssgseaParam(
  exprData    = mat_f,
  geneSets    = hallmark_list_f,
  minSize     = 5,
  maxSize     = 500,
  alpha       = 0.25,
  normalize   = TRUE
)
ssgsea_scores <- gsva(ssgsea_param, verbose = TRUE)
gsva_scores <- ssgsea_scores
c2cp_all <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP")
c2cp_list <- split(c2cp_all$gene_symbol, c2cp_all$gs_name)
c2cp_list <- lapply(c2cp_list, unique)
overlap <- intersect(rownames(mat), unique(unlist(c2cp_list)))
message("Proteins mapping to C2.CP sets: ", length(overlap))
mat_f <- mat[rownames(mat) %in% overlap, , drop = FALSE]
c2cp_list_f <- lapply(c2cp_list, function(g) intersect(g, rownames(mat_f)))
c2cp_list_f <- c2cp_list_f[lengths(c2cp_list_f) > 0]
ssgsea_param <- ssgseaParam(
  exprData    = mat_f,
  geneSets    = c2cp_list_f,
  minSize     = 5,
  maxSize     = 500,
  alpha       = 0.25,
  normalize   = TRUE
)
ssgsea_scores <- gsva(ssgsea_param, verbose = TRUE)
gsva_scores <- ssgsea_scores
library(tidyverse)
library(progeny)
library(ComplexHeatmap)
library(circlize)
progeny_scores <- progeny(
  expr     = mat,
  scale    = TRUE,
  organism = "Human",
  top      = 100,
  perm     = 1,
  verbose  = TRUE
)
mat_heat <- t(progeny_scores)
group_vec <- ifelse(grepl("^B-R-", colnames(mat_heat)), "BR", "BNR")
col_annot <- data.frame(Group = factor(group_vec, levels = c("BR", "BNR")))
rownames(col_annot) <- colnames(mat_heat)
group_col <- c("BR" = "#E64B35FF", "BNR" = "#4DBBD5FF")
ha_col <- HeatmapAnnotation(df = col_annot, col = list(Group = group_col),
                            annotation_name_side = "left")
ht <- Heatmap(mat_heat, name = "Progeny Z-score", top_annotation = ha_col,
              cluster_rows = TRUE, cluster_columns = TRUE, show_row_names = TRUE,
              show_column_names = FALSE, row_names_gp = gpar(fontsize = 9),
              column_split = col_annot$Group,
              width = unit(8, "cm"),
              heatmap_legend_param = list(title = "Pathway Activity"))
pdf("Figure4G_Progeny_heatmap.pdf", width = 9, height = 6); draw(ht); dev.off()
progeny_df <- as.data.frame(progeny_scores) %>%
  rownames_to_column("SampleID")
progeny_long <- progeny_df %>%
  pivot_longer(cols = -SampleID, names_to = "Pathway", values_to = "Score") %>%
  mutate(Group = factor(ifelse(grepl("^B-R-", SampleID), "BR", "BNR"),
                        levels = c("BR", "BNR")))
stat_res <- progeny_long %>%
  group_by(Pathway) %>%
  summarise(
    median_BR  = median(Score[Group == "BR"], na.rm = TRUE),
    median_BNR = median(Score[Group == "BNR"], na.rm = TRUE),
    p_value    = ifelse(n_distinct(Group) == 2,
                        wilcox.test(Score ~ Group, exact = FALSE)$p.value,
                        NA),
    .groups = "drop"
  ) %>%
  mutate(
    adj_p     = p.adjust(p_value, method = "BH"),
    direction = ifelse(median_BR > median_BNR, "Higher in BR", "Higher in BNR"),
    sig_label = case_when(
      adj_p < 0.001 ~ "***",
      adj_p < 0.01  ~ "**",
      adj_p < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  arrange(desc(abs(median_BR - median_BNR)))
progeny_long_plot <- progeny_long %>%
  left_join(stat_res %>% select(Pathway, median_BR, median_BNR, sig_label), by = "Pathway")
p_box <- ggplot(progeny_long_plot, aes(x = Group, y = Score, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.6) +
  facet_wrap(~ reorder(Pathway, -abs(median_BR - median_BNR)),
             scales = "free_y", ncol = 4) +
  scale_fill_manual(values = c("BR" = "#E64B35FF", "BNR" = "#4DBBD5FF")) +
  theme_bw() +
  theme(strip.text = element_text(size = 9, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "PROGENy Activity Score", x = "")
p_box <- p_box + geom_text(
  data = stat_res,
  aes(x = 1.5, y = Inf, label = sig_label),
  inherit.aes = FALSE,
  vjust = 1.5, size = 5
)
ggsave("Figure4H_Progeny_boxplot.pdf", p_box, width = 12, height = 8)
library(tidyverse)
library(WGCNA)
library(ggplot2)
library(ggrepel)
expr_baseline <- datExpr
trait$SALT_pct <- trait$`Reduction in SALT score at 6 months post-treatment` / trait$`Baseline SALT`
trait$SALT_abs <- trait$`Reduction in SALT score at 6 months post-treatment`
hub_genes <- hub_all$Gene
expr_hub <- expr_baseline[, hub_genes]
cor_results <- apply(expr_hub, 2, function(x){
  cor.test(x, trait$SALT_pct, method = "spearman")
})
cor_results_abs <- apply(expr_hub, 2, function(x){
  cor.test(x, trait$SALT_abs, method = "spearman")
})
cor_df <- data.frame(
  Gene = names(cor_results),
  cor  = sapply(cor_results, function(x) x$estimate),
  p    = sapply(cor_results, function(x) x$p.value)
)
cor_df_abs <- data.frame(
  Gene = names(cor_results_abs),
  cor  = sapply(cor_results_abs, function(x) x$estimate),
  p    = sapply(cor_results_abs, function(x) x$p.value)
)
cor_df$FDR <- p.adjust(cor_df$p, method = "fdr")
candidate <- cor_df %>%
  filter(p < 0.05) %>%
  arrange(desc(abs(cor)))
candidate_abs <- cor_df_abs %>%
  filter(
    cor > 0,
    p < 0.05
  ) %>%
  arrange(desc(cor))
candidate_p <- cor_df %>%
  arrange(p)
head(candidate_p, 10)
cor_df <- cor_df %>%
  mutate(
    highlight = ifelse(Gene %in% c("MAVS", "APPL1"), Gene, "Other")
  )
ggplot(cor_df, aes(x = cor, y = -log10(p))) +
  geom_point(color = "grey70", alpha = 0.6, size = 2) +
  geom_point(
    data = subset(cor_df, highlight != "Other"),
    aes(color = highlight),
    size = 3
  ) +
  geom_text_repel(
    data = subset(cor_df, highlight != "Other"),
    aes(label = Gene),
    size = 4,
    box.padding = 0.3,
    point.padding = 0.3,
    segment.color = "black"
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  scale_color_manual(values = c("MAVS" = "red", "APPL1" = "blue")) +
  labs(
    x = "correlation coefficient",
    y = "-log10(p-value)",
    color = "Highlighted proteins",
    title = "Identification of candidate biomarkers associated with treatment response"
  ) +
  theme_bw() +
  theme(
    legend.position = "none"
  )
library(ggplot2)
library(ggrepel)
cor_df_abs <- cor_df_abs %>%
  mutate(
    highlight = ifelse(Gene == "APPL1", "APPL1", "Other")
  )
ggplot(cor_df_abs, aes(x = cor, y = -log10(p))) +
  geom_point(
    color = "grey70",
    alpha = 0.6,
    size = 2
  ) +
  geom_point(
    data = subset(cor_df_abs, Gene == "MAVS"),
    color = "grey50",
    alpha = 0,
    size = 0
  ) +
  geom_point(
    data = subset(cor_df_abs, Gene == "APPL1"),
    color = "red",
    size = 3
  ) +
  geom_text_repel(
    data = subset(cor_df_abs, Gene == "APPL1"),
    aes(label = Gene),
    size = 4,
    box.padding = 0.3,
    point.padding = 0.3,
    segment.color = "black"
  ) +
  geom_hline(
    yintercept = -log10(0.05),
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed"
  ) +
  labs(
    x = "Correlation coefficient",
    y = "-log10(p-value)",
    title = "Correlation of hub proteins with SALT reduction"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5)
  )
library(ggpubr)
plot_data <- datExpr[, c("APPL1","SLC9A9")] %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  pivot_longer(-Sample, names_to = "Gene", values_to = "Expression") %>%
  left_join(trait %>% rownames_to_column("Sample"), by = "Sample")
plot_data$Group <- ifelse(plot_data$SALT_pct > 0.5, "Responder", "Non-responder")
library(ggplot2)
library(ggpubr)
ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.4, width = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 1.8) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  facet_wrap(~Gene, scales = "free") +
  labs(
    x = NULL,
    y = "Standardized Expression"
  ) +
  scale_fill_manual(values = c("#E64B35", "#4DBBD5")) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank()
  )
library(ggpubr)
plot_data2 <- datExpr[, c("APPL1","SLC9A9")] %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  left_join(trait %>% rownames_to_column("Sample"), by = "Sample")
plot_long <- plot_data2 %>%
  pivot_longer(cols = c(APPL1,SLC9A9), names_to = "Gene", values_to = "Expression")
ggplot(plot_long, aes(x = Expression, y = SALT_pct)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  stat_cor(
    aes(label = paste0("correlation coefficient = ", ..r.., ", p = ", ..p..)),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    output.type = "text",
    digits = 2,
    size = 2.5
  ) +
  facet_wrap(~Gene, scales = "free") +
  labs(y = "SALT Reduction%", x = "Standarized Expression") +
  theme_bw()
plot_appl1_group <- data.frame(
  Sample = rownames(datExpr),
  APPL1 = datExpr[, "APPL1"],
  Group = trait$Group
)
ggplot(plot_appl1_group, aes(x = Group, y = APPL1, fill = Group)) +
  geom_violin(
    trim = FALSE,
    alpha = 0.4,
    width = 0.8
  ) +
  geom_boxplot(
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.1,
    size = 2
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  scale_fill_manual(
    values = c("#E64B35", "#4DBBD5")
  ) +
  labs(
    x = NULL,
    y = "Baseline APPL1 expression (standarized)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )
library(ggplot2)
library(ggpubr)
library(tibble)
plot_appl1 <- data.frame(
  Sample = rownames(datExpr),
  APPL1 = datExpr[, "APPL1"],
  SALT_abs = trait$`Reduction in SALT score at 6 months post-treatment`
)
ggplot(plot_appl1, aes(x = APPL1, y = SALT_abs)) +
  geom_point(size = 2.5) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +
  stat_cor(
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    digits = 2,
    size = 4
  ) +
  labs(
    x = "Baseline APPL1 expression (Standarized)",
    y = "SALT reduction"
  ) +
  theme_classic()
Validation <- Validation %>%
  mutate(
    Group = ifelse(grepl("^R", Number), "Responder", "Non-responder")
  )
validation_long <- Validation %>%
  pivot_longer(
    cols = where(is.numeric),
    names_to = "Protein",
    values_to = "Concentration"
  )
plot_elisa <- validation_long %>%
  filter(Protein %in% c("APPL1", "SLC9A9"))
ggplot(plot_elisa, aes(x = Group, y = Concentration, fill = Group)) +
  geom_violin(trim = FALSE, alpha = 0.4, width = 0.8) +
  geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.1, size = 2) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  facet_wrap(~Protein, scales = "free") +
  scale_fill_manual(values = c("#E64B35", "#4DBBD5")) +
  labs(
    y = "Protein concentration (ng/L)",
    x = NULL
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank()
  )
Validation <- Validation %>%
  mutate(
    Group = ifelse(grepl("^R", Number), "Responder", "Non-responder")
  )
plot_appl1_elisa <- Validation %>%
  dplyr::select(Number, APPL1, Group)
ggplot(plot_appl1_elisa, aes(x = Group, y = APPL1, fill = Group)) +
  geom_violin(
    trim = FALSE,
    alpha = 0.4,
    width = 0.8
  ) +
  geom_boxplot(
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.1,
    size = 2
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  scale_fill_manual(
    values = c("#E64B35", "#4DBBD5")
  ) +
  labs(
    x = NULL,
    y = "Baseline APPL1 concentration (ng/L)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none"
  )
salt_df <- tibble(
  Number = Validation$Number,
  SALT_reduction = c(
    4, -1, 16.5, 0, 0, -30, 0, 0, -1,
    45, 42, 49, 31, 15, 100, 59, 92, 15, 100, 65
  )
)
Validation <- Validation %>%
  left_join(salt_df, by = "Number")
ggplot(Validation, aes(x = APPL1, y = SALT_reduction)) +
  geom_point(size = 2.5) +
  geom_smooth(method = "lm", se = FALSE) +
  ggpubr::stat_cor(
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    digits = 2
  ) +
  labs(
    x = "Baseline APPL1 concentration (ng/L)",
    y = "SALT reduction"
  ) +
  theme_classic()
elisa_proteins <- Validation %>%
  select(-Number, -y_real, -Group, -SALT_reduction) %>%
  colnames()
elisa_proteins
elisa_hub <- WGCNA_hub_proteins_kME0_8 %>%
  filter(Gene %in% elisa_proteins)
elisa_hub
library(ggplot2)
library(ggpubr)
library(tidyverse)
validation_long <- Validation %>%
  pivot_longer(
    cols = all_of(elisa_proteins),
    names_to = "Protein",
    values_to = "Concentration"
  )
ggplot(validation_long,
       aes(x = Group, y = Concentration, fill = Group)) +
  geom_violin(
    trim = FALSE,
    alpha = 0.4,
    width = 0.8
  ) +
  geom_boxplot(
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.1,
    size = 2
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  facet_wrap(
    ~Protein,
    scales = "free"
  ) +
  scale_fill_manual(
    values = c("#E64B35", "#4DBBD5")
  ) +
  labs(
    x = NULL,
    y = "Protein concentration (ng/L)"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank()
  )
common_proteins <- intersect(
  elisa_proteins,
  colnames(datExpr)
)
common_proteins
baseline_long <- datExpr[, common_proteins] %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  pivot_longer(
    -Sample,
    names_to = "Protein",
    values_to = "Expression"
  ) %>%
  left_join(
    trait %>%
      rownames_to_column("Sample") %>%
      select(Sample, Group),
    by = "Sample"
  )
ggplot(baseline_long,
       aes(x = Group, y = Expression, fill = Group)) +
  geom_violin(
    trim = FALSE,
    alpha = 0.4,
    width = 0.8
  ) +
  geom_boxplot(
    width = 0.2,
    outlier.shape = NA,
    alpha = 0.7
  ) +
  geom_jitter(
    width = 0.1,
    size = 2
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    size = 4
  ) +
  facet_wrap(
    ~Protein,
    scales = "free"
  ) +
  scale_fill_manual(
    values = c("#E64B35", "#4DBBD5")
  ) +
  labs(
    x = NULL,
    y = "Standardized expression"
  ) +
  theme_classic() +
  theme(
    legend.position = "none",
    strip.background = element_blank()
  )
training_p <- baseline_long %>%
  group_by(Protein) %>%
  summarise(
    p_train = wilcox.test(Expression ~ Group)$p.value
  )
validation_p <- validation_long %>%
  group_by(Protein) %>%
  summarise(
    p_validation = wilcox.test(Concentration ~ Group)$p.value
  )
summary_table <- training_p %>%
  left_join(validation_p, by = "Protein")
summary_table
baseline_corr <- datExpr[, common_proteins] %>%
  as.data.frame() %>%
  rownames_to_column("Sample") %>%
  pivot_longer(
    -Sample,
    names_to = "Protein",
    values_to = "Expression"
  ) %>%
  left_join(
    trait %>%
      rownames_to_column("Sample") %>%
      select(
        Sample,
        `Reduction in SALT score at 6 months post-treatment`
      ),
    by = "Sample"
  ) %>%
  rename(
    SALT_abs = `Reduction in SALT score at 6 months post-treatment`
  )
ggplot(
  baseline_corr,
  aes(x = Expression, y = SALT_abs)
) +
  geom_point(
    size = 2.5
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +
  stat_cor(
    aes(
      label = paste0(
        "correlation coefficient = ",
        ..r..,
        ", p = ",
        ..p..
      )
    ),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    output.type = "text",
    digits = 2,
    size = 2.8
  ) +
  facet_wrap(
    ~Protein,
    scales = "free"
  ) +
  labs(
    x = "Baseline standardized expression",
    y = "SALT reduction"
  ) +
  theme_classic()
validation_corr <- Validation %>%
  pivot_longer(
    cols = all_of(elisa_proteins),
    names_to = "Protein",
    values_to = "Concentration"
  )
ggplot(
  validation_corr,
  aes(x = Concentration, y = SALT_reduction)
) +
  geom_point(
    size = 2.5
  ) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.8
  ) +
  stat_cor(
    aes(
      label = paste0(
        "correlation coefficient = ",
        ..r..,
        ", p = ",
        ..p..
      )
    ),
    method = "spearman",
    label.x.npc = "left",
    label.y.npc = "top",
    output.type = "text",
    digits = 2,
    size = 2.8
  ) +
  facet_wrap(
    ~Protein,
    scales = "free"
  ) +
  labs(
    x = "Protein concentration (ng/L)",
    y = "SALT reduction"
  ) +
  theme_classic()
library(tidyr)
library(dplyr)
green_df <- hub_all %>%
  filter(Module == "green") %>%
  left_join(
    cor_df_abs %>%
      dplyr::select(Gene, cor),
    by = "Gene"
  ) %>%
  dplyr::rename(
    MM = kME,
    GS = cor
  )
suppressMessages({library(WGCNA); library(tidyverse)})
options(stringsAsFactors = FALSE)
datStd  <- as.data.frame(scale(datExpr))
flipped <- c()
for (m in colnames(MEs)) {
  lab      <- as.numeric(sub("ME", "", m))
  genes_in <- colnames(datExpr)[moduleLabels == lab]
  if (!length(genes_in)) next
  meanExpr <- rowMeans(datStd[, genes_in, drop = FALSE])
  if (cor(MEs[, m], meanExpr) < 0) {
    MEs[, m] <- -MEs[, m]
    flipped  <- c(flipped, m)
  }
}
cat("Eigengenes flipped:", if (length(flipped)) paste(flipped, collapse = ", ") else "none (direction already consistent with protein expression; no flip needed)", "\n")
moduleTraitCor    <- cor(MEs, trait, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))
q_mat  <- matrix(p.adjust(as.vector(moduleTraitPvalue), method = "BH"),
                 nrow = nrow(moduleTraitPvalue), ncol = ncol(moduleTraitPvalue),
                 dimnames = dimnames(moduleTraitPvalue))
n_tests <- prod(dim(moduleTraitCor))
cat("Total module-trait tests :", n_tests, "\n")
cat("Raw significant (P<0.05) :", sum(moduleTraitPvalue < 0.05), "\n")
cat("FDR significant (q<0.05) :", sum(q_mat < 0.05), "\n")
mt <- left_join(
  as.data.frame(moduleTraitCor) %>% rownames_to_column("Module") %>%
    pivot_longer(-Module, names_to = "Trait", values_to = "rho"),
  as.data.frame(moduleTraitPvalue) %>% rownames_to_column("Module") %>%
    pivot_longer(-Module, names_to = "Trait", values_to = "p.value"),
  by = c("Module", "Trait")) %>%
  left_join(as.data.frame(q_mat) %>% rownames_to_column("Module") %>%
              pivot_longer(-Module, names_to = "Trait", values_to = "q.value"),
            by = c("Module", "Trait")) %>%
  mutate(ModuleColor = labels2colors(as.numeric(sub("ME", "", Module))))
write.csv(mt, "module_trait_full_FDR.csv", row.names = FALSE)
mod_order <- c("turquoise","blue","brown","yellow","green","red","black","pink","grey")
mod_order <- intersect(mod_order, unique(mt$ModuleColor))
mt$ModuleColor <- factor(mt$ModuleColor, levels = mod_order)
mt$Trait <- factor(mt$Trait, levels = colnames(trait))
trait_lab <- c("Disease duration"="Disease\nduration",
               "Age at first onset"="Age at\nfirst onset",
               "Baseline SALT"="Baseline\nSALT",
               "Reduction in SALT score at 3 months post-treatment"="SALT reduction\n(3 mo)",
               "Reduction in SALT score at 6 months post-treatment"="SALT reduction\n(6 mo)",
               "Nail involvement"="Nail\ninvolvement",
               "Atopic comorbidities"="Atopic\ncomorbidities",
               "Total IgE level"="Total IgE",
               "25-OH-VD level"="25-OH-VD")
mt$label <- paste0(sprintf("%.2f", mt$rho), "\nq=", sprintf("%.2f", mt$q.value))
p <- ggplot(mt, aes(x = Trait, y = ModuleColor, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = label), size = 2.7, lineheight = 0.9) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), name = "Pearson\nr") +
  scale_x_discrete(labels = trait_lab, expand = c(0, 0)) +
  scale_y_discrete(limits = rev(levels(mt$ModuleColor)), expand = c(0, 0)) +
  labs(x = NULL, y = "WGCNA module") +
  theme_minimal(base_size = 11) +
  theme(plot.background = element_rect(fill = "white", color = NA),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 9, lineheight = 0.95),
        axis.text.y = element_text(size = 10))
ggsave("Figure5A_corrected.pdf", p, width = 10, height = 4.6, bg = "white")
ggsave("Figure5A_corrected.png", p, width = 10, height = 4.6, dpi = 220, bg = "white")
bio <- do.call(rbind, lapply(sort(unique(moduleLabels[moduleLabels != 0])), function(lab){
  gi <- colnames(datExpr)[moduleLabels == lab]
  meanExpr <- rowMeans(datStd[, gi, drop = FALSE])
  r <- cor(meanExpr, trait$`Baseline SALT`, use = "p")
  data.frame(Module = labels2colors(lab), nGenes = length(gi),
             r_meanExpr_vs_BaselineSALT = round(r, 3),
             p = signif(corPvalueStudent(r, nrow(datExpr)), 3))
}))
write.csv(bio, "module_meanExpr_vs_BaselineSALT.csv", row.names = FALSE)
print(bio)
kME <- as.data.frame(signedKME(datExpr, MEs, corFnc = "bicor"))
kME$Gene <- colnames(datExpr); kME$ModuleColor <- labels2colors(moduleLabels)
hub_check <- do.call(rbind, lapply(c("blue", "green"), function(col){
  ki <- grep("^kME", colnames(kME), value = TRUE)
  d  <- kME %>% filter(ModuleColor == col) %>%
    mutate(kME_top = apply(abs(.[ki]), 1, max)) %>%
    arrange(desc(kME_top)) %>% head(15)
  do.call(rbind, lapply(d$Gene, function(g){
    r <- cor(datExpr[, g], trait$`Baseline SALT`, use = "p")
    data.frame(Module = col, Gene = g, r_vs_BaselineSALT = round(r, 2),
               p = signif(corPvalueStudent(r, nrow(datExpr)), 2))
  }))
}))
write.csv(hub_check, "hub_proteins_vs_SALT.csv", row.names = FALSE)
pkgs <- c("readxl", "limma", "dplyr", "tidyr", "ggplot2")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(readxl); library(limma); library(dplyr); library(tidyr); library(ggplot2)
BASE <- INPUT_DIR
PROTEIN_FILE  <- file.path(BASE, "List1_Proteins.xlsx")
BLOOD_FILE    <- file.path(BASE, file.path(INPUT_DIR, "blood_count_changes.xlsx"))
NR_IDS <- 14:24
R_IDS  <- 1:12
L  <- read_excel(PROTEIN_FILE)
bc <- read_excel(BLOOD_FILE, sheet = "Sheet1")
bc <- bc %>% rename(
  Number        = Number,
  WBC_base      = `WBC(×10^9/L) at baseline`,
  NEUT_base     = `NEUT(×10^9/L) at baseline`,
  LYM_base      = `LYM(×10^9/L) at baseline`,
  PLT_base      = `PLT(×10^9/L) at baseline`,
  WBC_post      = `WBC(×10^9/L) at 6 months post-treatment`,
  NEUT_post     = `NEUT(×10^9/L) at 6 months post-treatment`,
  LYM_post      = `LYM(×10^9/L) at 6 months post-treatment`,
  PLT_post      = `PLT(×10^9/L) at 6 months post-treatment`
)
bc_nr <- bc %>% filter(Number %in% NR_IDS) %>%
  arrange(match(Number, NR_IDS)) %>%
  dplyr::select(Number, ends_with("base"), ends_with("post"))
reviewer_genes <- c("ISG15", "PRF1", "ELANE")
module_genes <- c(
  "ISG15","IFITM3","MX2","BST2","IFI30",
  "PRF1","GZMM","ITGAX","LCP1","LSP1","LILRB1","LILRB2","CD14","SIGLEC5",
  "PADI4","ELANE","PRTN3","FCAR","CYBA","NCF1","RNASE2","PGLYRP1","LGALS3",
  "SF3B1","RBM39","SRSF11","NUP98",
  "RAD21","XRCC5","RAD50","PRKDC","ATM","TOP1","TOP2B"
)
genes_of_interest <- unique(c(reviewer_genes, module_genes))
source_count <- c("ISG15" = "WBC", "PRF1" = "LYM", "ELANE" = "NEUT")
get_gene_vec <- function(g, ids, prefix_pre = "B-NR-", prefix_post = "A-NR-") {
  row <- L %>% filter(Gene_Name == g)
  if (nrow(row) == 0) return(NULL)
  row <- row %>% slice(1)
  pre  <- as.numeric(row[, paste0(prefix_pre,  ids)])
  post <- as.numeric(row[, paste0(prefix_post, ids)])
  list(pre = pre, post = post)
}
long_rows <- list()
for (g in genes_of_interest) {
  v <- get_gene_vec(g, NR_IDS)
  if (is.null(v)) next
  for (k in seq_along(NR_IDS)) {
    i <- NR_IDS[k]
    long_rows[[length(long_rows) + 1]] <- data.frame(
      Gene      = g,
      Patient   = i,
      Visit     = c("Pre", "Post"),
      Protein   = c(v$pre[k],  v$post[k]),
      WBC       = c(bc_nr$WBC_base[k],  bc_nr$WBC_post[k]),
      NEUT      = c(bc_nr$NEUT_base[k], bc_nr$NEUT_post[k]),
      LYM       = c(bc_nr$LYM_base[k],  bc_nr$LYM_post[k]),
      PLT       = c(bc_nr$PLT_base[k],  bc_nr$PLT_post[k])
    )
  }
}
long <- bind_rows(long_rows) %>%
  filter(!is.na(Protein) & Protein > 0) %>%
  mutate(logProtein = log2(Protein),
         logWBC  = log2(WBC),
         logNEUT = log2(NEUT),
         logLYM  = log2(LYM)) %>%
  mutate(Visit = factor(Visit, levels = c("Pre", "Post")))
paired_stats <- function(pre, post) {
  a <- log2(pre); b <- log2(post); m <- !is.na(a) & !is.na(b)
  if (sum(m) < 3) return(list(n = sum(m), log2FC = NA_real_,
                              p_w = NA_real_, p_t = NA_real_))
  list(n = sum(m),
       log2FC = mean(a[m] - b[m], na.rm = TRUE),
       p_w = wilcox.test(a[m], b[m], paired = TRUE)$p.value,
       p_t = t.test(a[m], b[m], paired = TRUE)$p.value)
}
unadj <- data.frame(Gene = genes_of_interest)
unadj$n_pair <- NA_integer_; unadj$log2FC_unadj <- NA_real_
unadj$p_wilcox_unadj <- NA_real_; unadj$p_t_unadj <- NA_real_
for (i in seq_along(genes_of_interest)) {
  g <- genes_of_interest[i]; v <- get_gene_vec(g, NR_IDS)
  if (is.null(v)) next
  s <- paired_stats(v$pre, v$post)
  unadj$n_pair[i] <- s$n; unadj$log2FC_unadj[i] <- s$log2FC
  unadj$p_wilcox_unadj[i] <- s$p_w; unadj$p_t_unadj[i] <- s$p_t
}
make_adjusted <- function(count_cols, label) {
  long %>%
    group_by(Gene) %>%
    group_modify(function(d, g) {
      req <- c("logProtein", count_cols)
      d2 <- d %>% filter(if_all(all_of(req), ~ !is.na(.)))
      if (nrow(d2) < 6) {
        return(tibble(n_pair_adj = NA_integer_, log2FC_adj = NA_real_,
                      p_wilcox_adj = NA_real_, p_t_adj = NA_real_))
      }
      X <- cbind(1, as.matrix(d2[, count_cols]))
      y <- d2$logProtein
      beta <- solve(crossprod(X), crossprod(X, y))
      d2$resid <- y - X %*% beta
      a <- d2$resid[d2$Visit == "Post"]; b <- d2$resid[d2$Visit == "Pre"]
      m <- !is.na(a) & !is.na(b)
      tibble(
        n_pair_adj = sum(m),
        log2FC_adj = if (sum(m) >= 3) mean(a[m] - b[m], na.rm = TRUE) else NA_real_,
        p_wilcox_adj = if (sum(m) >= 3) wilcox.test(a[m], b[m], paired = TRUE)$p.value else NA_real_,
        p_t_adj      = if (sum(m) >= 3) t.test(a[m], b[m], paired = TRUE)$p.value else NA_real_
      )
    }) %>%
    mutate(adj_model = label) %>%
    relocate(adj_model, .after = Gene)
}
adj_targeted <- long %>%
  group_by(Gene) %>%
  group_modify(function(d, g) {
    cc <- if (g$Gene %in% names(source_count)) source_count[g$Gene] else "WBC"
    cc <- switch(cc, WBC = "logWBC", LYM = "logLYM", NEUT = "logNEUT")
    d2 <- d %>% filter(!is.na(logProtein) & !is.na(.data[[cc]]))
    if (nrow(d2) < 6) return(tibble(n_pair_adj=NA_integer_,log2FC_adj=NA_real_,p_wilcox_adj=NA_real_,p_t_adj=NA_real_))
    X <- cbind(1, d2[[cc]]); y <- d2$logProtein
    beta <- solve(crossprod(X), crossprod(X, y))
    d2$resid <- y - X %*% beta
    a <- d2$resid[d2$Visit=="Post"]; b <- d2$resid[d2$Visit=="Pre"]; m <- !is.na(a)&!is.na(b)
    tibble(n_pair_adj=sum(m),
           log2FC_adj = if(sum(m)>=3) mean(a[m]-b[m],na.rm=TRUE) else NA_real_,
           p_wilcox_adj = if(sum(m)>=3) wilcox.test(a[m],b[m],paired=TRUE)$p.value else NA_real_,
           p_t_adj = if(sum(m)>=3) t.test(a[m],b[m],paired=TRUE)$p.value else NA_real_)
  }) %>% mutate(adj_model = "targeted(source count)")
adj_global <- make_adjusted(c("logWBC","logNEUT","logLYM"), "global(WBC+NEUT+LYM)")
make_wide <- function(genes, ids, pre_pref = "B-NR-", post_pref = "A-NR-") {
  mat <- matrix(NA_real_, nrow = length(genes), ncol = 2*length(ids),
                dimnames = list(genes, paste0(rep(c("Pre","Post"), each=length(ids)),
                                              "_", rep(ids, 2))))
  for (r in seq_along(genes)) {
    v <- get_gene_vec(genes[r], ids, pre_pref, post_pref)
    if (is.null(v)) next
    mat[r, paste0("Pre_",  ids)]  <- v$pre
    mat[r, paste0("Post_", ids)]  <- v$post
  }
  mat
}
M <- make_wide(genes_of_interest, NR_IDS)
M <- log2(M)
targets <- data.frame(
  Patient = factor(rep(NR_IDS, 2)),
  Visit   = factor(rep(c("Pre","Post"), each = length(NR_IDS)), levels = c("Pre","Post")),
  WBC  = log2(c(bc_nr$WBC_base,  bc_nr$WBC_post)),
  NEUT = log2(c(bc_nr$NEUT_base, bc_nr$NEUT_post)),
  LYM  = log2(c(bc_nr$LYM_base,  bc_nr$LYM_post))
)
design0 <- model.matrix(~ Visit + Patient, data = targets)
design1 <- model.matrix(~ Visit + WBC + NEUT + LYM + Patient, data = targets)
fit0 <- eBayes(lmFit(M, design0))
fit1 <- eBayes(lmFit(M, design1))
cname <- colnames(design1)[grepl("VisitPost", colnames(design1))][1]
if (is.na(cname)) cname <- colnames(design1)[2]
t0 <- topTable(fit0, coef = cname, number = Inf, sort.by = "none")
t1 <- topTable(fit1, coef = cname, number = Inf, sort.by = "none")
limma_tab <- data.frame(
  Gene        = rownames(t0),
  log2FC_limma_unadj = t0$logFC,
  p_limma_unadj      = t0$P.Value,
  FDR_limma_unadj    = t0$adj.P.Val,
  log2FC_limma_adj   = t1$logFC,
  p_limma_adj        = t1$P.Value,
  FDR_limma_adj      = t1$adj.P.Val
)
results <- unadj %>%
  left_join(adj_targeted %>% select(Gene,
              n_pair_tgt = n_pair_adj, log2FC_tgt = log2FC_adj,
              p_t_tgt = p_t_adj, p_wilcox_tgt = p_wilcox_adj), by = "Gene") %>%
  left_join(adj_global %>% select(Gene,
              n_pair_glo = n_pair_adj, log2FC_glo = log2FC_adj,
              p_t_glo = p_t_adj, p_wilcox_glo = p_wilcox_adj), by = "Gene") %>%
  left_join(limma_tab, by = "Gene") %>%
  mutate(across(where(is.numeric), ~ round(., 4))) %>%
  arrange(match(Gene, genes_of_interest))
write.csv(results, "Figure2B_bloodcount_adjusted_results.csv", row.names = FALSE)
options(width = 220)
print(results)
cor_diag <- long %>%
  group_by(Gene) %>%
  summarise(
    r_WBC  = if (sum(!is.na(logProtein)&!is.na(logWBC))>=5)  cor(logProtein, logWBC,  use="pairwise")  else NA_real_,
    r_NEUT = if (sum(!is.na(logProtein)&!is.na(logNEUT))>=5) cor(logProtein, logNEUT, use="pairwise") else NA_real_,
    r_LYM  = if (sum(!is.na(logProtein)&!is.na(logLYM))>=5)  cor(logProtein, logLYM,  use="pairwise") else NA_real_,
    .groups = "drop"
  )
print(cor_diag %>% filter(Gene %in% reviewer_genes) %>% mutate(across(where(is.numeric), ~ round(.,3))), n=Inf)
pa <- results %>% filter(Gene %in% reviewer_genes) %>%
  select(Gene, log2FC_unadj, log2FC_tgt) %>% pivot_longer(-Gene, names_to="Model", values_to="log2FC")
pa$Model <- recode(pa$Model, log2FC_unadj = "Unadjusted", log2FC_tgt = "Adjusted (source count)")
ggplot(pa, aes(x = Gene, y = log2FC, fill = Model)) +
  geom_col(position = position_dodge(width=0.8), width=0.7) +
  geom_hline(yintercept = 0, linetype="dashed") +
  labs(title = "Non-responders: post vs pre log2FC (before vs after blood-count adjustment)",
       y = "log2 fold change (post - pre)", x = NULL) +
  scale_fill_manual(values = c(Unadjusted = "#E64B35", Adjusted = "#3A8FB7")) +
  theme_minimal(base_size = 12)
ggsave("Figure2B_effect_before_after.png", width = 7, height = 5, dpi = 300)
sc <- long %>% filter(Gene %in% reviewer_genes) %>%
  mutate(source = recode(Gene, ISG15="WBC", PRF1="LYM", ELANE="NEUT"),
         count_val = case_when(source=="WBC"~WBC, source=="LYM"~LYM, source=="NEUT"~NEUT))
ggplot(sc, aes(x = count_val, y = logProtein, color = Visit)) +
  geom_point(size = 2) + geom_smooth(method = "lm", se = FALSE, aes(group=Gene), color="grey40") +
  facet_wrap(~ Gene, scales = "free") +
  labs(title = "Plasma protein vs circulating blood count (non-responders)",
       x = "blood count (×10^9/L)", y = "log2 plasma protein") +
  theme_minimal(base_size = 11)
ggsave("Figure2B_protein_vs_count_scatter.png", width = 9, height = 3.2, dpi = 300)
resp <- list()
for (g in reviewer_genes) {
  v <- get_gene_vec(g, R_IDS, "B-R-", "A-R-")
  if (is.null(v)) next
  a <- log2(v$post); b <- log2(v$pre); m <- !is.na(a)&!is.na(b)
  resp[[g]] <- data.frame(
    Gene = g, n = sum(m),
    log2FC_responders = if(sum(m)>=3) mean(a[m]-b[m],na.rm=TRUE) else NA_real_,
    p_wilcox_resp = if(sum(m)>=3) wilcox.test(a[m],b[m],paired=TRUE)$p.value else NA_real_)
}
resp_tab <- bind_rows(resp) %>% mutate(across(where(is.numeric), ~ round(.,3)))
cat("\n--- Same proteins in RESPONDERS (post vs pre) ---\n")
print(as.data.frame(resp_tab))
cat("\nDONE. Results saved to Figure2B_bloodcount_adjusted_results.csv\n")
suppressMessages({
  library(openxlsx); library(ggplot2); library(ComplexHeatmap); library(circlize)
  library(RColorBrewer); library(tidyverse); library(clusterProfiler)
  library(org.Hs.eg.db); library(ggrepel); library(enrichplot)
})
ROOT <- INPUT_DIR
OUT  <- file.path(ROOT, "Reviewer9_B-NR-16_analysis")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
setwd(ROOT)
cat("=== Loading data ===\n")
list1 <- read.xlsx(file.path(INPUT_DIR, "List1_Proteins.xlsx"))
diff  <- read.xlsx(file.path(INPUT_DIR, "Diff_Proteins_R_B.vs.NR_B.xlsx"))
res_b  <- paste0("B-R-", c(1:12))
nres_b <- paste0("B-NR", 14:24)
if(!all(nres_b %in% colnames(diff))) nres_b <- paste0("B-NR-", 14:24)
baseline <- c(res_b, nres_b)
remove_samp <- "B-NR-16"
baseline_loo <- setdiff(baseline, remove_samp)
all_patient <- c(paste0("A-NR-",14:24), paste0("B-NR-",14:24),
                 paste0("A-R-",1:12),  paste0("B-R-",1:12))
qc_cols  <- paste0("QC", 1:5)
cat(sprintf("Baseline n=%d (R=%d,NR=%d); after removing %s: %d\n",
            length(baseline), length(res_b), length(nres_b), remove_samp, length(baseline_loo)))
cat("\n=== PART A: Per-sample QC ===\n")
M <- list1[, c(all_patient, qc_cols)]
Mnum <- apply(as.matrix(M), 2, function(x) suppressWarnings(as.numeric(x)))
rownames(Mnum) <- list1$Gene_Name
logM <- log2(Mnum); logM[Mnum <= 0] <- NA
qc_tbl <- data.frame(
  Sample = colnames(Mnum),
  Group = ifelse(grepl("B-R", colnames(Mnum)), "R-B",
          ifelse(grepl("B-NR", colnames(Mnum)), "NR-B",
          ifelse(grepl("A-R", colnames(Mnum)), "R-A",
          ifelse(grepl("A-NR", colnames(Mnum)), "NR-A", "QC")))),
  Quantified_Proteins = apply(Mnum, 2, function(x) sum(!is.na(x))),
  Total_Intensity = apply(Mnum, 2, function(x) sum(x, na.rm = TRUE)),
  Median_Intensity = apply(Mnum, 2, function(x) median(x, na.rm = TRUE)))
write.xlsx(qc_tbl, file.path(OUT, "A1_per_sample_QC.xlsx"))
print(qc_tbl[grepl("B-NR|B-R", qc_tbl$Sample), ])
cor_m <- cor(logM[, all_patient], use = "pairwise.complete.obs", method = "pearson")
bnr16_corr_all <- mean(cor_m[remove_samp, all_patient])
bnr16_corr_NR  <- mean(cor_m[remove_samp, nres_b])
bnr16_corr_R   <- mean(cor_m[remove_samp, res_b])
cat(sprintf("\nB-NR-16 mean Pearson r with: all=%.3f, NR-B=%.3f, R-B=%.3f\n",
            bnr16_corr_all, bnr16_corr_NR, bnr16_corr_R))
other_nr <- sapply(setdiff(nres_b, remove_samp), function(s)
  mean(cor_m[s, c(res_b, setdiff(nres_b, c(remove_samp, s)))]))
cat(sprintf("Other NR-B samples mean r (vs rest): %.3f +/- %.3f\n", mean(other_nr), sd(other_nr)))
ht_cor <- Heatmap(cor_m, name = "Pearson r",
  col = colorRamp2(c(0.5, 0.9, 1), c("white","orange","red")),
  cluster_rows = TRUE, cluster_columns = TRUE,
  show_row_names = FALSE, show_column_names = FALSE,
  heatmap_legend_param = list(title = "r"))
col_anno <- ifelse(grepl("B-R", colnames(cor_m)), "R-B",
            ifelse(grepl("B-NR", colnames(cor_m)), "NR-B",
            ifelse(grepl("A-R", colnames(cor_m)), "R-A", "NR-A")))
ht_cor <- ht_cor + Heatmap(col_anno, name = "Group", width = unit(3,"mm"),
  col = c("R-B"="#6BAED6","NR-B"="#FD8D3C","R-A"="#2171B5","NR-A"="#D94701"))
png(file.path(OUT, "A2_Pearson_correlation_46samples.png"), width=1800, height=1600, res=200)
draw(ht_cor, heatmap_legend_side="right"); dev.off()
present70 <- rowSums(!is.na(logM[, all_patient])) >= 0.7 * length(all_patient)
logM70_imp <- t(apply(logM[present70, all_patient], 1, function(r){ r[is.na(r)] <- median(r, na.rm=TRUE); r }))
pca <- prcomp(t(logM70_imp), center = TRUE, scale. = FALSE)
pcs <- as.data.frame(pca$x[, 1:3]); pcs$Sample <- rownames(pcs)
pcs$Group <- ifelse(grepl("B-R", pcs$Sample), "R-B",
            ifelse(grepl("B-NR", pcs$Sample), "NR-B",
            ifelse(grepl("A-R", pcs$Sample), "R-A", "NR-A")))
pct <- round(pca$sdev[1:3]^2 / sum(pca$sdev^2) * 100, 1)
pcs$Sample <- gsub("B-NR-16", "B-NR-16*", pcs$Sample)
p <- ggplot(pcs, aes(x=PC1, y=PC2, color=Group, label=Sample)) + geom_point(size=2.5) +
  geom_text_repel(size=2.2, max.overlaps=60) +
  labs(x=paste0("PC1 (",pct[1],"%)"), y=paste0("PC2 (",pct[2],"%)"),
       title="PCA of 46 patient plasma samples (log2 intensity)") +
  scale_color_manual(values=c("R-B"="#6BAED6","NR-B"="#FD8D3C","R-A"="#2171B5","NR-A"="#D94701")) +
  theme_minimal(base_size=11)
ggsave(file.path(OUT, "A3_PCA_46samples.png"), p, width=8, height=6, dpi=300)
cat(sprintf("PCA: B-NR-16 PC1=%.2f PC2=%.2f (PC1 range %.2f..%.2f)\n",
            pca$x["B-NR-16","PC1"], pca$x["B-NR-16","PC2"], min(pca$x[,"PC1"]), max(pca$x[,"PC1"])))
cat("\n=== PART B: Batch layout ===\n")
cat("All 51 injections (46 patient samples + 5 pooled QC) acquired in ONE DIA-MS batch;\n")
cat("paired pre/post samples shared the same batch -> no inter-batch confounding.\n")
cat("\n=== PART C: differential (Welch, full vs LOO) ===\n")
prep <- function(cols){ M <- apply(as.matrix(diff[, cols, drop=FALSE]), 2, as.numeric)
  rownames(M) <- diff$Gene_Name; M }
mat_full <- prep(baseline); mat_loo <- prep(baseline_loo)
keep_full <- rowSums(!is.na(mat_full)) >= 0.7*ncol(mat_full)
keep_loo  <- rowSums(!is.na(mat_loo))  >= 0.7*ncol(mat_loo)
mf <- mat_full[keep_full, ]; ml <- mat_loo[keep_loo, ]
grp_full <- rep(c("R","NR"), c(length(res_b), length(nres_b)))
grp_loo  <- rep(c("R","NR"), c(length(res_b), length(baseline_loo)-length(res_b)))
welch_rows <- function(M, grp){
  R <- M[, grp=="R", drop=FALSE]; N <- M[, grp=="NR", drop=FALSE]
  mR <- rowMeans(R, na.rm=TRUE); mN <- rowMeans(N, na.rm=TRUE)
  vR <- rowSums((R-mR)^2, na.rm=TRUE)/(rowSums(!is.na(R))-1)
  vN <- rowSums((N-mN)^2, na.rm=TRUE)/(rowSums(!is.na(N))-1)
  nR <- rowSums(!is.na(R)); nN <- rowSums(!is.na(N))
  se <- sqrt(vR/nR + vN/nN); tstat <- (mN-mR)/se
  df <- (vR/nR + vN/nN)^2 / ((vR/nR)^2/(nR-1) + (vN/nN)^2/(nN-1))
  data.frame(Gene=rownames(M), log2FC=mN-mR, P.Value=2*pt(-abs(tstat), df=df))
}
tt_full <- welch_rows(log2(mf), grp_full); tt_loo <- welch_rows(log2(ml), grp_loo)
tt_full$FDR <- p.adjust(tt_full$P.Value, "BH"); tt_loo$FDR <- p.adjust(tt_loo$P.Value, "BH")
thr_p <- 0.05; thr_lfc <- log2(1.5)
count_sig <- function(tt){
  up   <- sum(tt$log2FC >=  thr_lfc & tt$P.Value < thr_p, na.rm=TRUE)
  down <- sum(tt$log2FC <= -thr_lfc & tt$P.Value < thr_p, na.rm=TRUE)
  c(up=up, down=down, total=up+down)
}
c_full <- count_sig(tt_full); c_loo <- count_sig(tt_loo)
cat(sprintf("Diff proteins (raw P<0.05, |log2FC|>=%.2f): full up/down/total = %d/%d/%d; LOO = %d/%d/%d\n",
            thr_lfc, c_full[1], c_full[2], c_full[3], c_loo[1], c_loo[2], c_loo[3]))
cat(sprintf("  BH-FDR<0.05: full total = %d ; LOO total = %d\n",
            sum(tt_full$FDR<0.05,na.rm=TRUE), sum(tt_loo$FDR<0.05,na.rm=TRUE)))
core <- c("PF4","ENPP4","APOA1","VWF","F11","GAS6","TXNRD2","ALDH9A1","FRZB","SFRP2","BGN","DCN")
core_res <- data.frame(Gene=core, Full_log2FC=NA, Full_P=NA, Full_FDR=NA,
                       LOO_log2FC=NA, LOO_P=NA, LOO_FDR=NA)
for(i in seq_along(core)){
  g <- core[i]
  if(g %in% rownames(mat_full)){ r <- welch_rows(log2(mat_full[g,,drop=FALSE]), grp_full)
    core_res$Full_log2FC[i]<-r$log2FC; core_res$Full_P[i]<-r$P.Value }
  if(g %in% rownames(mat_loo)){ r <- welch_rows(log2(mat_loo[g,,drop=FALSE]), grp_loo)
    core_res$LOO_log2FC[i]<-r$log2FC; core_res$LOO_P[i]<-r$P.Value }
}
core_res$Full_FDR <- p.adjust(core_res$Full_P,"BH"); core_res$LOO_FDR <- p.adjust(core_res$LOO_P,"BH")
print(core_res)
write.xlsx(data.frame(tt_full), file.path(OUT,"C1_Welch_full.xlsx"))
write.xlsx(data.frame(tt_loo),  file.path(OUT,"C2_Welch_LOO.xlsx"))
cat("\n=== PART D: Figure 4C heatmap ===\n")
modules <- list(
  Transcription_RNA_Processing = c("BRPF1","PRPF4","RRP1B","PSIP1","THOC1","DIDO1","RPP30"),
  Proteostasis_Ubiquitin = c("FBXO7","MED30","MED12","YBX3"),
  Mitochondrial_Metabolic = c("TXNRD2","PC","NIPSNAP1","AGK","ALDH9A1"),
  ECM_Structural = c("ELN","BGN","DCN","ASPN","SPON1","NPNT","FBLN7"),
  Coagulation_Complement = c("F11","PROZ","VWF","F8","PLG","PLAT","HRG","KNG1"),
  Lipid_Apolipoprotein = c("APOA1","APOA4","APOA5","APOB","APOC2","APOM","APOF","PON1"),
  Proteases_Secreted_Enzymes = c("PLA2G2A","PLA1A","PLA2G12B","PRSS3","PRSS1","HTRA1","ADAM22"),
  Innate_Inflammation = c("CCL18","SAA4","GAS6","GPNMB","LBP","PIGR"))
row_order <- unique(unlist(modules))
present_rows <- row_order[row_order %in% diff$Gene_Name]
missing_rows <- setdiff(row_order, present_rows)
if(length(missing_rows)) cat("Proteins missing from matrix:", paste(missing_rows, collapse=", "), "\n")
draw_heatmap <- function(samp_cols, fname, title){
  em <- apply(as.matrix(diff[, samp_cols, drop=FALSE]), 2, function(x) suppressWarnings(as.numeric(x)))
  rownames(em) <- diff$Gene_Name
  em <- em[present_rows, , drop=FALSE]
  em_imp <- t(apply(em, 1, function(r){ r[is.na(r)] <- median(r, na.rm=TRUE); r }))
  expr_z <- t(scale(t(em_imp), center=TRUE, scale=TRUE))
  expr_z[is.na(expr_z)] <- 0; expr_z[is.infinite(expr_z)] <- 0
  gene2mod <- sapply(rownames(expr_z), function(g){
    m <- names(which(sapply(modules, function(v) g %in% v))); if(length(m)==0) NA else m[1] })
  gene2mod[is.na(gene2mod)] <- "Other"
  ann_row <- data.frame(Module=factor(gene2mod, levels=c(names(modules),"Other")))
  rownames(ann_row) <- rownames(expr_z)
  col_group <- ifelse(grepl("^B-R", colnames(expr_z)), "Responder","Non-responder")
  ann_col <- data.frame(Treatment=factor(col_group, levels=c("Responder","Non-responder")))
  rownames(ann_col) <- colnames(expr_z)
  col_colors <- list(Treatment=c("Responder"="#6BAED6","Non-responder"="#FD8D3C"))
  mod_levels <- levels(ann_row$Module); nmods <- length(mod_levels)
  base_pal <- RColorBrewer::brewer.pal(min(max(3,nmods),12),"Set3")
  pal <- if(length(base_pal)<nmods) colorRampPalette(base_pal)(nmods) else base_pal[1:nmods]
  module_colors <- setNames(pal, mod_levels)
  ht <- Heatmap(expr_z, name="z-score",
    col=colorRamp2(c(-2,0,2), c("navy","white","firebrick")),
    cluster_rows=FALSE, cluster_columns=FALSE, show_row_names=TRUE, show_column_names=TRUE,
    column_title=title, row_title="Proteins (by module)", row_split=ann_row$Module,
    row_gap=unit(2,"mm"),
    left_annotation=rowAnnotation(df=ann_row, col=list(Module=module_colors)),
    top_annotation=HeatmapAnnotation(df=ann_col, col=col_colors),
    heatmap_legend_param=list(title="z-score", legend_height=unit(4,"cm")))
  png(fname, width=2200, height=2000, res=200)
  draw(ht, heatmap_legend_side="right", annotation_legend_side="right"); dev.off()
}
draw_heatmap(baseline,     file.path(OUT,"D1_Figure4C_full_with_BNR16.png"), "Original (with B-NR-16)")
draw_heatmap(baseline_loo, file.path(OUT,"D2_Figure4C_no_BNR16.png"), "B-NR-16 excluded (leave-one-out)")
cat("Figure 4C heatmaps written.\n")
cat("\n=== PART E: Hallmark & KEGG ===\n")
hallmark_sets <- list(
  HALLMARK_COMPLEMENT = c("C1QA","C1QB","C1QC","C1R","C1S","C2","C3","C4A","C4B","C5","C6","C7","C8A","C8B","C8G","C9","CFB","CFD","CFH","CFI","CFP","MBL2","MASP1","MASP2","SERPING1","CD59","CR1","C3AR1","C5AR1","ITGB2"),
  HALLMARK_COAGULATION = c("F2","F3","F5","F7","F8","F9","F10","F11","F12","F13A1","F13B","VWF","PLG","PLAT","PLAU","PROC","PROS1","SERPINC1","SERPINA5","SERPINA1","SERPIND1","KLKB1","KNG1","HRG","FGA","FGB","FGG","ITGA2B","ITGB3","THBD","PROZ"),
  HALLMARK_APOPTOSIS = c("CASP3","CASP8","CASP9","BAX","BAK1","BCL2","BCL2L1","BAD","BID","BBC3","AIFM1","APAF1","CYCS","DIABLO","FAS","FADD","TNF","TNFRSF1A","TP53","CASP2","CASP6","CASP7","XIAP","BIRC2","BIRC3","MCL1","PMAIP1","HRK","BIK"),
  HALLMARK_HYPOXIA = c("HIF1A","ARNT","VEGFA","LDHA","EPO","NOS3","SLC2A1","HK1","HK2","PDK1","BNIP3","EGLN1","EGLN3","DDIT4","TSC1","TSC2","MTOR","PFKFB3","PGAM1","ALDOA","TPI1","CA9","LOX","NDRG1","SLC2A3"),
  HALLMARK_OXIDATIVE_PHOSPHORYLATION = c("MT-ND1","MT-ND2","MT-ND3","MT-ND4","MT-ND5","MT-ND6","MT-CYB","MT-CO1","MT-CO2","MT-CO3","MT-ATP6","MT-ATP8","NDUFS1","NDUFS7","NDUFV1","SDHA","SDHB","UQCRC1","UQCRC2","ATP5A1","ATP5B","COX4I1","COX5A","COX6C","COX7A2","NDUFA10","UQCRB","UQCRQ","ATP5F1A","ATP5F1B"),
  HALLMARK_TNFA_SIGNALING_VIA_NFKB = c("NFKB1","NFKB2","RELA","RELB","NFKBIA","TNF","TNFAIP3","TNIP1","IKBKB","IKBKG","TANK","TRAF2","TRAF6","RIPK1","MAP3K7","CHUK","IKBKE","TAB1","TAB2","NFKBIE","BCL3"),
  HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION = c("SNAI1","SNAI2","TWIST1","TWIST2","ZEB1","ZEB2","CDH2","VIM","FN1","MMP2","MMP9","MMP3","TGFB1","TGFB2","TGFB3","SMAD2","SMAD3","SMAD4","SERPINE1","FOXC2"),
  HALLMARK_MYC_TARGETS_V1 = c("MYC","CDK4","CCND1","CCND2","CDK2","E2F1","E2F2","E2F3","TFRC","ODC1","NCL","HMGCS1","FASN"),
  HALLMARK_G2M_CHECKPOINT = c("CCNA2","CCNB1","CCNB2","CDK1","AURKA","AURKB","PLK1","BUB1","BUB1B","MAD2L1","CDC20","CDC25A","CDC25B","CDC25C","SKP2","TFDP1","E2F1"),
  HALLMARK_INTERFERON_GAMMA_RESPONSE = c("STAT1","IRF1","IRF9","GBP1","GBP2","CXCL9","CXCL10","HLA-DRA","HLA-DRB1","IFI6","IFIT1","ISG15","MX1","OAS1","OAS2")
)
logAll_imp <- t(apply(logM[, all_patient], 1, function(r){ r[is.na(r)] <- median(r, na.rm=TRUE); r }))
zAll <- t(scale(t(logAll_imp), center=TRUE, scale=TRUE))
zAll[is.na(zAll)] <- 0; zAll[is.infinite(zAll)] <- 0
zAll <- zAll[rownames(zAll) %in% diff$Gene_Name, , drop=FALSE]
compute_hallmark_activity <- function(samp_cols){
  Z <- zAll[, samp_cols, drop=FALSE]
  act <- matrix(NA, nrow=length(hallmark_sets), ncol=ncol(Z),
               dimnames=list(names(hallmark_sets), samp_cols))
  for(gs in names(hallmark_sets)){
    mem <- intersect(hallmark_sets[[gs]], rownames(Z))
    if(length(mem)>=3) act[gs,] <- colMeans(Z[mem,,drop=FALSE], na.rm=TRUE)
  }
  act
}
act_full <- compute_hallmark_activity(baseline)
act_loo  <- compute_hallmark_activity(baseline_loo)
compare_hallmark <- function(act, nrb, rb){
  nrb <- intersect(nrb, colnames(act)); rb <- intersect(rb, colnames(act))
  p <- sapply(rownames(act), function(g){
    if(all(is.na(act[g,]))) return(NA)
    t.test(act[g,nrb], act[g,rb])$p.value })
  delta <- sapply(rownames(act), function(g){
    if(all(is.na(act[g,]))) return(NA)
    mean(act[g,nrb],na.rm=TRUE)-mean(act[g,rb],na.rm=TRUE) })
  data.frame(Pathway=rownames(act), MeanDiff_NRminusR=round(delta,3), P_value=signif(p,3))
}
hb_full <- compare_hallmark(act_full, nres_b, res_b)
hb_loo  <- compare_hallmark(act_loo, setdiff(nres_b, remove_samp), res_b)
key_path <- c("HALLMARK_COMPLEMENT","HALLMARK_COAGULATION","HALLMARK_APOPTOSIS",
              "HALLMARK_HYPOXIA","HALLMARK_OXIDATIVE_PHOSPHORYLATION",
              "HALLMARK_TNFA_SIGNALING_VIA_NFKB","HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
              "HALLMARK_MYC_TARGETS_V1","HALLMARK_G2M_CHECKPOINT","HALLMARK_INTERFERON_GAMMA_RESPONSE")
cat("Hallmark (FULL) key pathways:\n"); print(hb_full[hb_full$Pathway %in% key_path, ])
cat("Hallmark (LOO)  key pathways:\n"); print(hb_loo[hb_loo$Pathway %in% key_path, ])
write.xlsx(hb_full, file.path(OUT,"E1_Hallmark_full.xlsx"))
write.xlsx(hb_loo,  file.path(OUT,"E2_Hallmark_LOO.xlsx"))
pldat <- data.frame(
  Pathway = rep(gsub("HALLMARK_","",key_path), 2),
  Analysis = rep(c("Full (n=23)","LOO (n=22)"), each=length(key_path)),
  MeanDiff = c(hb_full$MeanDiff_NRminusR[match(key_path, hb_full$Pathway)],
               hb_loo$MeanDiff_NRminusR[match(key_path, hb_loo$Pathway)]))
pp <- ggplot(pldat, aes(x=Pathway, y=MeanDiff, fill=Analysis)) +
  geom_col(position=position_dodge(width=0.7), width=0.6, color="black") +
  geom_hline(yintercept=0, linetype="dashed") +
  labs(y="Mean activity difference (NR-B minus R-B)",
       title="Hallmark pathway activity: non-responders vs responders (baseline)") +
  scale_fill_manual(values=c("Full (n=23)"="#FD8D3C","LOO (n=22)"="#6BAED6")) +
  theme_minimal(base_size=11) + theme(axis.text.x=element_text(angle=25, hjust=1))
ggsave(file.path(OUT,"E7_Hallmark_compare.png"), pp, width=9, height=5, dpi=300)
run_kegg <- function(tt){
  up <- rownames(tt)[tt$log2FC >=  log2(1.5) & tt$P.Value < 0.05]
  dn <- rownames(tt)[tt$log2FC <= -log2(1.5) & tt$P.Value < 0.05]
  up_e <- na.omit(bitr(up, "SYMBOL","ENTREZID", org.Hs.eg.db)$ENTREZID)
  dn_e <- na.omit(bitr(dn, "SYMBOL","ENTREZID", org.Hs.eg.db)$ENTREZID)
  res <- list()
  if(length(up_e)>=3) try(res$up <- as.data.frame(enrichKEGG(up_e,"hsa",pvalueCutoff=0.5,qvalueCutoff=0.5)), silent=TRUE)
  if(length(dn_e)>=3) try(res$dn <- as.data.frame(enrichKEGG(dn_e,"hsa",pvalueCutoff=0.5,qvalueCutoff=0.5)), silent=TRUE)
  res
}
kg_full <- tryCatch(run_kegg(tt_full), error=function(e) list())
kg_loo  <- tryCatch(run_kegg(tt_loo),  error=function(e) list())
cat(sprintf("KEGG full: up=%s down=%s | LOO: up=%s down=%s\n",
    if(is.null(kg_full$up)) "n/a" else nrow(kg_full$up),
    if(is.null(kg_full$dn)) "n/a" else nrow(kg_full$dn),
    if(is.null(kg_loo$up)) "n/a" else nrow(kg_loo$up),
    if(is.null(kg_loo$dn)) "n/a" else nrow(kg_loo$dn)))
for(nm in c("up","dn")){
  if(!is.null(kg_full[[nm]])) write.xlsx(kg_full[[nm]], file.path(OUT, paste0("E3_KEGG_full_",nm,".xlsx")))
  if(!is.null(kg_loo[[nm]]))  write.xlsx(kg_loo[[nm]],  file.path(OUT, paste0("E5_KEGG_LOO_",nm,".xlsx")))
}
saveRDS(list(full=tt_full, loo=tt_loo, c_full=c_full, c_loo=c_loo, core=core_res,
             hb_full=hb_full, hb_loo=hb_loo,
             qc=list(bnr16_corr_all=bnr16_corr_all, bnr16_corr_NR=bnr16_corr_NR,
                     bnr16_corr_R=bnr16_corr_R, pca=as.numeric(pca$x["B-NR-16",1:3]))),
         file.path(OUT, "analysis_results.rds"))
cat("\n=== ALL PARTS DONE ===\n")
cat("Outputs written to:", OUT, "\n")
suppressMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
base <- INPUT_DIR
out  <- file.path(INPUT_DIR, "reviewer11_delivery")
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
files <- c(
  R_pos  = "R_B.vs.R_A.Diff_Metabolites_pos_copy.xlsx",
  R_neg  = "R_B.vs.R_A.Diff_Metabolites_neg_copy.xlsx",
  NR_pos = "NR_B.vs.NR_A.Diff_Metabolites_pos_copy.xlsx",
  NR_neg = "NR_B.vs.NR_A.Diff_Metabolites_neg_copy.xlsx",
  B_pos  = "R_B.vs.NR_B.Diff_Metabolites_pos_copy.xlsx",
  B_neg  = "R_B.vs.NR_B.Diff_Metabolites_neg_copy.xlsx"
)
msi_grade <- function(score) {
  case_when(
    score >= 0.90 ~ "L2",
    score >= 0.70 ~ "L3",
    TRUE          ~ "L4"
  )
}
annotate_df <- function(df) {
  df %>%
    mutate(
      across(c(`Fold Change`, Pvalue, FDR, Score), as.numeric),
      post_pre   = 1 / `Fold Change`,
      log2pp     = log2(post_pre),
      neglog10P  = -log10(Pvalue),
      MSI        = msi_grade(Score),
      named      = !grepl("^M\\d+$", `Metabolite Name`),
      nominal_sig = (Pvalue < 0.05) & (`Fold Change` >= 1.5 | `Fold Change` <= 0.66),
      fdr_sig     = (FDR    < 0.05) & (`Fold Change` >= 1.5 | `Fold Change` <= 0.66)
    )
}
tabs <- lapply(files, function(f) annotate_df(read_xlsx(file.path(base, f))))
count_set <- function(pos, neg, label) {
  a <- pos; b <- neg
  all_sig  <- sum(a$nominal_sig) + sum(b$nominal_sig)
  named_s  <- sum(a$nominal_sig & a$named) + sum(b$nominal_sig & b$named)
  fdr_s    <- sum(a$fdr_sig) + sum(b$fdr_sig)
  cat(sprintf("%-32s all_features_sig=%4d  named_sig=%4d  fdr_sig=%d\n",
              label, all_sig, named_s, fdr_s))
  invisible(all_sig)
}
cat("=== Feature-set counts (nominal P<0.05 & |FC|>=1.5/<=0.66) ===\n")
count_set(tabs$R_pos,  tabs$R_neg,  "Responder (post vs pre)")
count_set(tabs$NR_pos, tabs$NR_neg, "Non-responder (post vs pre)")
count_set(tabs$B_pos,  tabs$B_neg,  "Baseline R vs NR")
pull <- function(df, terms) {
  df %>% filter(grepl(paste(terms, collapse = "|"), `Metabolite Name`, ignore.case = TRUE)) %>%
    select(`Metabolite Name`, post_pre, log2pp, Pvalue, FDR, Score, MSI) %>%
    mutate(across(c(post_pre, log2pp, Pvalue, FDR, Score), round, 4))
}
verify <- bind_rows(
  pull(tabs$NR_pos, c("Uracil","Palmitoyl-L-carnitine","D-Desthiobiotin","Linoleoylcarnitine")) %>%
    mutate(Group = "NR (pos)"),
  pull(tabs$NR_neg, c("Linoleic acid","Fa 18:2","18:2")) %>% mutate(Group = "NR (neg)"),
  pull(tabs$R_pos,  c("Decanoyl","Hexanoyl","Octanoyl","Cytidine")) %>% mutate(Group = "R (pos)"),
  pull(tabs$R_neg,  c("Cytidine","Fa 18:2","Linoleic acid","Uracil")) %>% mutate(Group = "R (neg)")
)
write.csv(verify, file.path(out, "reviewer11_metabolite_verification.csv"), row.names = FALSE)
cat("\n=== Debated-metabolite verification table (post/pre = 1/FC) ===\n")
print(as.data.frame(verify), row.names = FALSE)
volcano <- function(df_pos, df_neg, title, n_sig) {
  d <- bind_rows(
    df_pos %>% mutate(mode = "pos"),
    df_neg %>% mutate(mode = "neg")
  )
  ggplot(d, aes(x = log2pp, y = neglog10P)) +
    geom_point(aes(color = named), size = 0.4, alpha = 0.5) +
    geom_vline(xintercept = c(-0.585, 0.585), linetype = 2, color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey40") +
    scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "#2166ac"),
                       labels = c("unannotated (MSI L3-4)", "annotated (MSI L2)")) +
    labs(title = title,
         subtitle = sprintf("%d significant features (nominal P<0.05 & |FC|>=1.5)", n_sig),
         x = "log2(post / pre)", y = "-log10(nominal P)",
         color = "Feature") +
    theme_bw(base_size = 10)
}
p_nr <- volcano(tabs$NR_pos, tabs$NR_neg, "Non-responder metabolome (NR-B vs NR-A)",
                sum(tabs$NR_pos$nominal_sig) + sum(tabs$NR_neg$nominal_sig))
ggsave(file.path(out, "NR_volcano_R.png"), p_nr, width = 6, height = 4.5, dpi = 200)
cat("\nDONE. Outputs in", out, "\n")
pkgs <- c("readxl", "limma", "dplyr", "tidyr", "ggplot2", "ggpubr")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p, repos = "https://cloud.r-project.org")
  }
}
library(readxl)
library(limma)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
BASE <- ""
PROTEIN_FILE <- file.path(BASE, "List1_Proteins.xlsx")
BLOOD_FILE   <- file.path(BASE, file.path(INPUT_DIR, "blood_count_changes.xlsx"))
L  <- read_excel(PROTEIN_FILE)
bc <- read_excel(BLOOD_FILE, sheet = "Sheet1")
bc <- bc %>% rename(
  Number    = Number,
  WBC_pre   = `WBC(×10^9/L) at baseline`,
  NEUT_pre  = `NEUT(×10^9/L) at baseline`,
  LYM_pre   = `LYM(×10^9/L) at baseline`,
  PLT_pre   = `PLT(×10^9/L) at baseline`,
  WBC_post  = `WBC(×10^9/L) at 6 months post-treatment`,
  NEUT_post = `NEUT(×10^9/L) at 6 months post-treatment`,
  LYM_post  = `LYM(×10^9/L) at 6 months post-treatment`,
  PLT_post  = `PLT(×10^9/L) at 6 months post-treatment`
)
NR_IDS <- 14:24
R_IDS  <- 1:12
bc_nr <- bc %>%
  filter(Number %in% NR_IDS) %>%
  arrange(match(Number, NR_IDS))
bc_r <- bc %>%
  filter(Number %in% R_IDS) %>%
  arrange(match(Number, R_IDS))
target_genes <- c("ISG15", "PRF1", "ELANE")
source_map   <- c("ISG15" = "WBC", "PRF1" = "LYM", "ELANE" = "NEUT")
get_gene_vec <- function(gene, ids, pre_prefix = "B-NR-", post_prefix = "A-NR-") {
  row <- L %>% filter(Gene_Name == gene)
  if (nrow(row) == 0) return(NULL)
  row <- row %>% slice(1)
  pre_cols  <- paste0(pre_prefix, ids)
  post_cols <- paste0(post_prefix, ids)
  pre_cols  <- intersect(pre_cols, colnames(row))
  post_cols <- intersect(post_cols, colnames(row))
  if (length(pre_cols) == 0 || length(post_cols) == 0) return(NULL)
  pre  <- as.numeric(row[, pre_cols])
  post <- as.numeric(row[, post_cols])
  list(pre = pre, post = post)
}
build_wide_matrix <- function(genes, ids, pre_prefix, post_prefix) {
  n <- length(ids)
  col_names <- c(paste0("Pre_", ids), paste0("Post_", ids))
  mat <- matrix(NA_real_, nrow = length(genes), ncol = 2 * n,
                dimnames = list(genes, col_names))
  for (i in seq_along(genes)) {
    v <- get_gene_vec(genes[i], ids, pre_prefix, post_prefix)
    if (is.null(v)) next
    mat[i, paste0("Pre_", ids)]  <- v$pre
    mat[i, paste0("Post_", ids)] <- v$post
  }
  mat
}
M_nr <- build_wide_matrix(target_genes, NR_IDS, "B-NR-", "A-NR-")
M_nr <- log2(M_nr)
targets_nr <- data.frame(
  Patient = factor(rep(NR_IDS, 2)),
  Visit   = factor(rep(c("Pre", "Post"), each = length(NR_IDS)),
                   levels = c("Pre", "Post")),
  WBC     = c(bc_nr$WBC_pre,  bc_nr$WBC_post),
  NEUT    = c(bc_nr$NEUT_pre, bc_nr$NEUT_post),
  LYM     = c(bc_nr$LYM_pre,  bc_nr$LYM_post)
)
design_unadj <- model.matrix(~ Visit + Patient, data = targets_nr)
design_adj <- model.matrix(~ Visit + WBC + Patient, data = targets_nr)
fit_unadj <- eBayes(lmFit(M_nr, design_unadj))
fit_adj   <- eBayes(lmFit(M_nr, design_adj))
coef_name <- colnames(design_adj)[grepl("VisitPost", colnames(design_adj))][1]
res_unadj <- topTable(fit_unadj, coef = coef_name, number = Inf, sort.by = "none")
res_adj   <- topTable(fit_adj,   coef = coef_name, number = Inf, sort.by = "none")
limma_summary <- data.frame(
  Gene              = rownames(res_unadj),
  log2FC_unadj      = round(res_unadj$logFC, 4),
  p_unadj           = round(res_unadj$P.Value, 4),
  FDR_unadj         = round(res_unadj$adj.P.Val, 4),
  log2FC_adj_WBC    = round(res_adj$logFC, 4),
  p_adj_WBC         = round(res_adj$P.Value, 4),
  FDR_adj_WBC       = round(res_adj$adj.P.Val, 4),
  stringsAsFactors  = FALSE
)
cat("\n===== limma primary results (Non-responder NR-A vs NR-B)=====\n")
cat("Note: ELANE 'Partial NA coefficients' warning is due to missing values + Patient fixed-effect collinearity;\n")
cat("    it does not affect the VisitPost coefficient estimate and can be safely ignored.\n\n")
print.data.frame(limma_summary, row.names = FALSE)
residual_test_results <- data.frame(
  Gene            = character(),
  n_pair          = integer(),
  log2FC_unadj    = numeric(),
  p_wilcox_unadj  = numeric(),
  log2FC_residual = numeric(),
  p_wilcox_resid  = numeric(),
  source_count    = character(),
  stringsAsFactors = FALSE
)
for (g in target_genes) {
  d <- long_nr %>% filter(Gene == g)
  src <- source_map[g]
  count_col <- switch(src,
                      WBC  = "logWBC",
                      LYM  = "logLYM",
                      NEUT = "logNEUT")
  d_complete <- d %>% filter(!is.na(logProtein) & !is.na(.data[[count_col]]))
  pts_pre  <- unique(d_complete$Patient[d_complete$Visit == "Pre"])
  pts_post <- unique(d_complete$Patient[d_complete$Visit == "Post"])
  pts_both <- intersect(pts_pre, pts_post)
  if (length(pts_both) < 6) {
    message("Gene ", g, " has fewer than 6 valid pairs; skipping residualisation")
    next
  }
  d_paired <- d_complete %>% filter(Patient %in% pts_both)
  d_pre  <- d_paired %>% filter(Visit == "Pre")  %>% arrange(Patient)
  d_post <- d_paired %>% filter(Visit == "Post") %>% arrange(Patient)
  log2fc_unadj   <- mean(d_post$logProtein - d_pre$logProtein, na.rm = TRUE)
  p_wilcox_unadj <- wilcox.test(d_post$logProtein, d_pre$logProtein,
                                paired = TRUE)$p.value
  X    <- cbind(1, d_paired[[count_col]])
  y    <- d_paired$logProtein
  beta <- solve(crossprod(X), crossprod(X, y))
  d_paired$resid <- y - X %*% beta
  res_pre  <- d_paired %>% filter(Visit == "Pre")  %>% arrange(Patient) %>% pull(resid)
  res_post <- d_paired %>% filter(Visit == "Post") %>% arrange(Patient) %>% pull(resid)
  log2fc_resid   <- mean(res_post - res_pre, na.rm = TRUE)
  p_wilcox_resid <- wilcox.test(res_post, res_pre, paired = TRUE)$p.value
  residual_test_results <- rbind(residual_test_results, data.frame(
    Gene             = g,
    n_pair           = length(pts_both),
    log2FC_unadj     = round(log2fc_unadj, 4),
    p_wilcox_unadj   = round(p_wilcox_unadj, 4),
    log2FC_residual  = round(log2fc_resid, 4),
    p_wilcox_resid   = round(p_wilcox_resid, 4),
    source_count     = src,
    stringsAsFactors = FALSE
  ))
}
cat("\n===== Residualisation auxiliary verification results =====\n")
print.data.frame(residual_test_results, row.names = FALSE)
final_table <- merge(limma_summary,
                     residual_test_results[, c("Gene", "n_pair", "log2FC_residual",
                                               "p_wilcox_resid", "source_count")],
                     by = "Gene", all.x = TRUE)
final_table <- final_table[match(target_genes, final_table$Gene), ]
write.csv(final_table, "Figure2B_bloodcount_adjusted_results.csv", row.names = FALSE)
cat("\nFinal results saved to Figure2B_bloodcount_adjusted_results.csv\n")
print.data.frame(final_table, row.names = FALSE)
scatter_data <- long_nr %>%
  mutate(source = recode(Gene, ISG15 = "WBC", PRF1 = "LYM", ELANE = "NEUT"),
         count_val = case_when(
           source == "WBC"  ~ WBC,
           source == "LYM"  ~ LYM,
           source == "NEUT" ~ NEUT
         ))
p_scatter <- ggplot(scatter_data, aes(x = count_val, y = logProtein, color = Visit)) +
  geom_point(size = 2.5, alpha = 0.8) +
  geom_smooth(method = "lm", se = FALSE, color = "grey40", linetype = "dashed") +
  facet_wrap(~ Gene + source, scales = "free") +
  labs(
    title = "Plasma protein vs time-matched blood count (Non-responders)",
    x = "Blood count (×10^9/L)",
    y = "log2 plasma protein intensity"
  ) +
  scale_color_manual(values = c("Pre" = "#6BAED6", "Post" = "#FD8D3C")) +
  theme_minimal(base_size = 12) +
  theme(plot.title = element_text(face = "bold", size = 13),
        strip.text = element_text(face = "bold"))
ggsave("Figure2B_protein_vs_count_scatter.png", p_scatter,
       width = 10, height = 3.5, dpi = 300)
cat("Scatter plot saved\n")
cutoff_val <- 0.58
plot_fc <- final_table %>%
  dplyr::select(Gene, log2FC_unadj, log2FC_adj_WBC, log2FC_residual) %>%
  tidyr::pivot_longer(-Gene, names_to = "Model", values_to = "log2FC") %>%
  dplyr::mutate(Model = dplyr::recode(Model,
                                      log2FC_unadj     = "Unadjusted",
                                      log2FC_adj_WBC   = "Adjusted (limma+WBC)",
                                      log2FC_residual  = "Adjusted (residual+source)"))
p_fc <- ggplot(plot_fc, aes(x = Gene, y = log2FC, fill = Model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40", linewidth = 0.5) +
  geom_hline(yintercept = c(cutoff_val, -cutoff_val),
             linetype = "dotted", color = "grey50", linewidth = 0.6) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "Gene", y = "log2 Fold Change", fill = "Model",
       title = "Treatment Effect: Unadjusted vs Adjusted Models",
       subtitle = paste0("Dotted lines indicate |log2FC| cutoff = ", cutoff_val)) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
print(p_fc)
ggsave("Fig2_FC_comparison_barplot.pdf", p_fc, width = 8, height = 5.5)
cat("Figure 2 (with cutoff lines) saved\n")
fig2_results <- final_table %>%
  dplyr::select(Gene, source_count, n_pair,
                log2FC_unadj, p_unadj, FDR_unadj,
                log2FC_adj_WBC, p_adj_WBC, FDR_adj_WBC,
                log2FC_residual, p_wilcox_resid) %>%
  dplyr::mutate(
    log2FC_unadj    = sprintf("%.3f", log2FC_unadj),
    p_unadj         = sprintf("%.4f", p_unadj),
    FDR_unadj       = sprintf("%.4f", FDR_unadj),
    log2FC_adj_WBC  = sprintf("%.3f", log2FC_adj_WBC),
    p_adj_WBC       = sprintf("%.4f", p_adj_WBC),
    FDR_adj_WBC     = sprintf("%.4f", FDR_adj_WBC),
    log2FC_residual = sprintf("%.3f", log2FC_residual),
    p_wilcox_resid  = sprintf("%.4f", p_wilcox_resid)
  )
cat("\n===== Figure 2 quantitative results =====\n")
print.data.frame(fig2_results, row.names = FALSE)
readr::write_csv(fig2_results, "Fig2_FC_comparison_results.csv")
readr::write_csv(final_table, "Fig2_FC_comparison_results_raw.csv")
cat("\n[OK] Saved:\n")
cat("   - Fig2_FC_comparison_results.csv (formatted version)\n")
cat("   - Fig2_FC_comparison_results_raw.csv (raw precision version)\n")
resp_results <- data.frame(
  Gene            = character(),
  n_pair          = integer(),
  log2FC_resp     = numeric(),
  p_wilcox_resp   = numeric(),
  stringsAsFactors = FALSE
)
for (g in target_genes) {
  v <- get_gene_vec(g, R_IDS, "B-R-", "A-R-")
  if (is.null(v)) next
  pre_v  <- log2(v$pre)
  post_v <- log2(v$post)
  m <- !is.na(pre_v) & !is.na(post_v)
  if (sum(m) < 3) next
  resp_results <- rbind(resp_results, data.frame(
    Gene          = g,
    n_pair        = sum(m),
    log2FC_resp   = round(mean(post_v[m] - pre_v[m], na.rm = TRUE), 4),
    p_wilcox_resp = round(wilcox.test(post_v[m], pre_v[m], paired = TRUE)$p.value, 4),
    stringsAsFactors = FALSE
  ))
}
cat("\n===== Direction of same-protein change in responders (Shared PD check) =====\n")
print.data.frame(resp_results, row.names = FALSE)
cat("\n===== Non-responder blood-count change description =====\n")
bc_nr_summary <- data.frame(
  Metric         = c("WBC", "NEUT", "LYM"),
  Pre_mean       = c(mean(bc_nr$WBC_pre, na.rm = TRUE),
                     mean(bc_nr$NEUT_pre, na.rm = TRUE),
                     mean(bc_nr$LYM_pre, na.rm = TRUE)),
  Post_mean      = c(mean(bc_nr$WBC_post, na.rm = TRUE),
                     mean(bc_nr$NEUT_post, na.rm = TRUE),
                     mean(bc_nr$LYM_post, na.rm = TRUE)),
  p_wilcox       = c(wilcox.test(bc_nr$WBC_post, bc_nr$WBC_pre, paired = TRUE)$p.value,
                     wilcox.test(bc_nr$NEUT_post, bc_nr$NEUT_pre, paired = TRUE)$p.value,
                     wilcox.test(bc_nr$LYM_post, bc_nr$LYM_pre, paired = TRUE)$p.value)
)
print.data.frame(bc_nr_summary, row.names = FALSE)
cat("\n===== All analyses complete =====\n")
PKG_ROOT <- INPUT_DIR
RAW_DIR  <- file.path(PKG_ROOT, "")
WRK_DIR  <- file.path(PKG_ROOT, "")
OUT_DIR  <- file.path(WRK_DIR, "output")
MSC_DIR  <- file.path(WRK_DIR, "msigdb")
F_DIFF   <- file.path(RAW_DIR, "Diff_Proteins_R_B.vs.NR_B.xlsx")
F_LIST1  <- file.path(RAW_DIR, "List1_Proteins.xlsx")
F_ELISA  <- file.path(RAW_DIR, "ELISA-Validation.xlsx")
F_CLIN   <- file.path(RAW_DIR, file.path(INPUT_DIR, "clinical_data.xlsx"))
F_VAL_SALT <- file.path(WRK_DIR, "data", "validation_baseline_SALT.csv")
FC_UP    <- 1.5
FC_DOWN  <- 0.66
P_CUT    <- 0.05
MIN_DET  <- 0.70
MIN_SET  <- 5
GMT_FILE <- list.files(MSC_DIR, pattern = "\\.gmt$", full.names = TRUE)[1]
USE_ALL_HALLMARK <- FALSE
CURATED_HALLMARK <- c(
  "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING", "HALLMARK_IL2_STAT5_SIGNALING",
  "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_COMPLEMENT", "HALLMARK_COAGULATION",
  "HALLMARK_WNT_BETA_CATENIN_SIGNALING", "HALLMARK_TGF_BETA_SIGNALING",
  "HALLMARK_HYPOXIA", "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
  "HALLMARK_APOPTOSIS")
SCORE_METHODS <- c("meanZ", "ssGSEA")
HEADLINE_PROTEINS <- c("TXNRD2","ALDH9A1","AGK","PRPF4","THOC1","RRP1B",
                       "FRZB","SFRP2","GAS6","APOA1","BGN","VWF",
                       "ENPP4","PF4")
ELISA_PROTEINS <- c("ENPP4","PF4")
for (d in c(OUT_DIR, dirname(F_VAL_SALT))) dir.create(d, recursive = TRUE, showWarnings = FALSE)
need <- c("tidyverse","readxl","openxlsx","limma","broom","ggrepel",
          "ComplexHeatmap","circlize","patchwork")
for (p in need) {
  if (!requireNamespace(p, quietly = TRUE)) {
    message("installing ", p)
    install.packages(p, repos = "https://cloud.r-project.org", quiet = TRUE)
  }
}
suppressMessages({
  library(tidyverse); library(readxl); library(openxlsx); library(limma)
  library(broom); library(ggrepel); library(ComplexHeatmap); library(circlize)
  library(patchwork)
})
theme_set(theme_bw(base_size = 11))
GRP_COL <- c(BR = "#E64B35", BNR = "#4DBBD5")
hr     <- function(x) message("\n", strrep("=", 72), "\n== ", x, "\n", strrep("=", 72))
logmsg <- function(...) message(sprintf(...))
hr("2. Clinical data / baseline SALT")
clin_raw <- readxl::read_excel(F_CLIN)
names(clin_raw) <- trimws(names(clin_raw))
clin <- clin_raw %>%
  dplyr::mutate(Number = trimws(as.character(.data$Number))) %>%
  dplyr::filter(!is.na(Number), Number != "") %>%
  dplyr::mutate(Time  = ifelse(grepl("^B-", Number), "B", "A"),
                PID   = sub("^[AB]-", "", Number),
                Group = ifelse(grepl("NR", PID), "BNR", "BR"))
num <- function(x) suppressWarnings(as.numeric(x))
meta_pat <- clin %>%
  dplyr::rename(Disease_duration = "Disease duration",
                Age_onset        = "Age at first onset",
                Baseline_SALT    = "Baseline SALT",
                Nail             = "Nail involvement",
                Atopy            = "Atopic comorbidities",
                Total_IgE        = "Total IgE level",
                VitD             = "25-OH-VD level") %>%
  dplyr::group_by(PID, Group) %>%
  dplyr::summarise(Baseline_SALT = stats::median(num(Baseline_SALT), na.rm = TRUE),
                   Age_onset     = stats::median(num(Age_onset),     na.rm = TRUE),
                   Disease_dur   = stats::median(num(Disease_duration), na.rm = TRUE),
                   .groups = "drop")
logmsg("Discovery patients: n = %d (BR = %d, BNR = %d)",
       nrow(meta_pat), sum(meta_pat$Group == "BR"), sum(meta_pat$Group == "BNR"))
print(meta_pat %>% dplyr::group_by(Group) %>%
        dplyr::summarise(n = n(), median = stats::median(Baseline_SALT),
                         Q1 = stats::quantile(Baseline_SALT, .25),
                         Q3 = stats::quantile(Baseline_SALT, .75),
                         min = min(Baseline_SALT), max = max(Baseline_SALT)))
salt_p <- stats::wilcox.test(meta_pat$Baseline_SALT[meta_pat$Group == "BR"],
                             meta_pat$Baseline_SALT[meta_pat$Group == "BNR"],
                             exact = FALSE)$p.value
logmsg(paste0("Baseline SALT: BR median %.1f vs BNR median %.1f; ",
              "Wilcoxon P = %.4f (reviewer quotes 0.044)"),
       stats::median(meta_pat$Baseline_SALT[meta_pat$Group == "BR"]),
       stats::median(meta_pat$Baseline_SALT[meta_pat$Group == "BNR"]), salt_p)
hr("3. Baseline proteome matrix")
diff_tab <- readxl::read_excel(F_DIFF)
br_cols  <- sort(grep("^B-R-",  names(diff_tab), value = TRUE))
bnr_cols <- sort(grep("^B-NR-", names(diff_tab), value = TRUE))
logmsg("Baseline columns: BR = %d, BNR = %d", length(br_cols), length(bnr_cols))
stopifnot(length(br_cols) == 12, length(bnr_cols) == 11)
make_rownames <- function(gn) {
  gn[is.na(gn) | gn == ""] <- "NA"
  make.unique(as.character(gn))
}
mat_raw <- as.matrix(diff_tab[, c(br_cols, bnr_cols), drop = FALSE])
storage.mode(mat_raw) <- "numeric"
rownames(mat_raw) <- make_rownames(diff_tab$Gene_Name)
miss_tab <- data.frame(SampleID = colnames(mat_raw),
                       Missing_pct = round(colMeans(is.na(mat_raw)) * 100, 1))
logmsg("Per-sample missingness in the baseline matrix:")
print(miss_tab, row.names = FALSE)
openxlsx::write.xlsx(miss_tab, file.path(OUT_DIR, "Table_S0_per_sample_missingness.xlsx"))
det_br  <- rowMeans(!is.na(mat_raw[, br_cols,  drop = FALSE]))
det_bnr <- rowMeans(!is.na(mat_raw[, bnr_cols, drop = FALSE]))
Passes_detection <- det_br >= MIN_DET & det_bnr >= MIN_DET
logmsg("Proteins passing the >=%d%% per-group detection filter: %d / %d",
       round(MIN_DET * 100), sum(Passes_detection), nrow(mat_raw))
mat <- log2(mat_raw + 1)
sample_meta <- tibble(SampleID = colnames(mat)) %>%
  dplyr::mutate(PID   = sub("^B-", "", SampleID),
                Group = ifelse(grepl("^B-R-", SampleID), "BR", "BNR")) %>%
  dplyr::left_join(meta_pat %>% dplyr::select(PID, Baseline_SALT, Age_onset,
                                                   Disease_dur), by = "PID") %>%
  dplyr::mutate(Group = factor(Group, levels = c("BNR", "BR"))) %>%
  as.data.frame()
rownames(sample_meta) <- sample_meta$SampleID
stopifnot(identical(colnames(mat), rownames(sample_meta)))
if (any(is.na(sample_meta$Baseline_SALT)))
  stop("Baseline SALT missing for: ",
       paste(sample_meta$SampleID[is.na(sample_meta$Baseline_SALT)], collapse = ", "))
logmsg("Group sizes: BR = %d, BNR = %d",
       sum(sample_meta$Group == "BR"), sum(sample_meta$Group == "BNR"))
hr("4. Sanity check - reproducing the published unadjusted p-values")
tt_raw <- function(x, g) {
  a <- x[g == "BR"]; b <- x[g == "BNR"]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  if (length(a) < 3 || length(b) < 3) return(NA_real_)
  stats::t.test(a, b, var.equal = TRUE)$p.value
}
p_recomp <- apply(mat_raw, 1, tt_raw, g = sample_meta$Group)
mx <- max(abs(diff_tab$P_value - p_recomp), na.rm = TRUE)
logmsg("max |P_supplied - P_recomputed| = %.3g   -> statistic identified", mx)
stopifnot(mx < 1e-6)
sig_orig <- diff_tab %>%
  dplyr::mutate(sig = dplyr::case_when(
    !is.na(Fold_Change) & Fold_Change >= FC_UP   & P_value < P_CUT ~ "Up_in_BR",
    !is.na(Fold_Change) & Fold_Change <= FC_DOWN & P_value < P_CUT ~ "Up_in_BNR",
    TRUE ~ "NS")) %>%
  dplyr::count(sig)
logmsg("Published baseline calls (|FC|>=1.5 and nominal P<0.05):")
print(sig_orig)
logmsg("Minimum FDR in the supplied table = %.3f.",
       min(diff_tab$FDR, na.rm = TRUE))
message("NOTE: Methods 2.6 states that FDR<0.05 was the significance cutoff, but\n",
        "      NOTHING in the baseline table reaches FDR<0.05 (min = 0.094). The published\n",
        "      baseline 'significance' rests on NOMINAL P<0.05 only. This is a separate\n",
        "      wording problem that must also be corrected.")
hr("5. Baseline proteome: unadjusted vs SALT-adjusted")
ols_contrast <- function(E, X, coef = "GroupBR") {
  p <- ncol(X); k <- which(colnames(X) == coef)
  est <- se <- tv <- pv <- rep(NA_real_, nrow(E))
  for (i in seq_len(nrow(E))) {
    y <- E[i, ]; ok <- !is.na(y)
    Xk <- X[ok, , drop = FALSE]; yk <- y[ok]
    if (length(yk) <= p + 1) next
    fit  <- stats::lm.fit(Xk, yk)
    df   <- length(yk) - p
    s2   <- sum(fit$residuals^2) / df
    xtxi <- tryCatch(chol2inv(fit$qr$qr), error = function(e) NULL)
    if (is.null(xtxi)) next
    est[i] <- fit$coefficients[k]
    se[i]  <- sqrt(s2 * xtxi[k, k])
    tv[i]  <- est[i] / se[i]
    pv[i]  <- 2 * stats::pt(-abs(tv[i]), df)
  }
  data.frame(est = est, se = se, t = tv, P = pv)
}
limma_contrast <- function(E, meta, rhs, coef = "GroupBR") {
  X <- stats::model.matrix(stats::as.formula(rhs), data = meta)
  keep <- rep(TRUE, ncol(X))
  idx  <- which(colnames(X) != "(Intercept)")
  if (length(idx)) keep[idx] <- apply(X[, idx, drop = FALSE], 2,
                                      function(z) stats::sd(z) > 0)
  if (!all(keep)) {
    message("   dropping zero-variance term(s): ",
            paste(colnames(X)[!keep], collapse = ", "))
    X <- X[, keep, drop = FALSE]
  }
  stopifnot(coef %in% colnames(X))
  fit <- limma::lmFit(E, X); fit <- limma::eBayes(fit)
  tt  <- limma::topTable(fit, coef = coef, number = Inf, sort.by = "none")
  tt  <- tt[rownames(E), ]
  out <- data.frame(log2FC = tt$logFC, t = tt$t, P = tt$P.Value, FDR = tt$adj.P.Val)
  for (e in setdiff(colnames(X), c("(Intercept)", coef))) {
    te <- limma::topTable(fit, coef = e, number = Inf, sort.by = "none")
    te <- te[rownames(E), ]
    out[[paste0("beta_", e)]] <- te$logFC
    out[[paste0("P_",    e)]] <- te$P.Value
    out[[paste0("FDR_",  e)]] <- te$adj.P.Val
  }
  out
}
XU_raw <- stats::model.matrix(~ Group, sample_meta)
XA_raw <- stats::model.matrix(~ Group + Baseline_SALT, sample_meta)
rawU <- ols_contrast(mat_raw, XU_raw); names(rawU) <- paste0("rawU_", names(rawU))
rawA <- ols_contrast(mat_raw, XA_raw); names(rawA) <- paste0("rawA_", names(rawA))
rawA_SALT <- ols_contrast(mat_raw, XA_raw, coef = "Baseline_SALT")
names(rawA_SALT) <- paste0("rawA_SALTcoef_", names(rawA_SALT))
modU <- limma_contrast(mat, sample_meta, "~ Group")
modA <- limma_contrast(mat, sample_meta, "~ Group + Baseline_SALT")
prot_res <- diff_tab %>%
  dplyr::transmute(
    Protein_ID, Gene_Name, Protein_Description,
    Mean_BR = `R-B_Mean`, Mean_BNR = `NR-B_Mean`,
    FC_published        = Fold_Change,
    P_published_unadj   = P_value,
    FDR_published       = FDR,
    Direction_published = dplyr::case_when(
      !is.na(Fold_Change) & Fold_Change >= FC_UP   & P_value < P_CUT ~ "Up_in_BR",
      !is.na(Fold_Change) & Fold_Change <= FC_DOWN & P_value < P_CUT ~ "Up_in_BNR",
      TRUE ~ "NS")) %>%
  dplyr::bind_cols(rawU, rawA, rawA_SALT) %>%
  dplyr::mutate(
    log2FC_unadj    = modU$log2FC, P_unadj    = modU$P, FDR_unadj    = modU$FDR,
    log2FC_SALTadj  = modA$log2FC, P_SALTadj  = modA$P, FDR_SALTadj  = modA$FDR,
    beta_SALT       = modA$beta_Baseline_SALT,
    P_SALT_effect   = modA$P_Baseline_SALT,
    FDR_SALT_effect = modA$FDR_Baseline_SALT,
    FC_SALTadj      = 2^log2FC_SALTadj,
    Passes_detection = Passes_detection,
    Sig_published   = Direction_published != "NS",
    Sig_unadj       = (P_unadj   < P_CUT) & (abs(log2FC_unadj)   >= log2(FC_UP)),
    Sig_SALTadj     = (P_SALTadj < P_CUT) & (abs(log2FC_SALTadj) >= log2(FC_UP)),
    pct_beta_retained = 100 * rawA_est / rawU_est) %>%
  dplyr::mutate(Status = dplyr::case_when(
    Sig_published &  Sig_SALTadj ~ "Survives adjustment",
    Sig_published & !Sig_SALTadj ~ "Attenuated by SALT",
    !Sig_published & Sig_SALTadj ~ "Unmasked by adjustment",
    TRUE ~ "NS in both"))
chk <- max(abs(prot_res$rawU_P - prot_res$P_published_unadj), na.rm = TRUE)
logmsg("Model U (raw-scale OLS) reproduces the published p-values: max|diff| = %.3g", chk)
readr::write_csv(prot_res,
                 file.path(OUT_DIR, "Table_S1_baseline_proteome_SALT_adjusted.csv"))
L2  <- log2(FC_UP)
cnt <- function(P, l2 = NULL, fc = NULL) {
  if (is.null(l2)) sum(P < P_CUT & (fc >= FC_UP | fc <= FC_DOWN), na.rm = TRUE)
  else             sum(P < P_CUT & abs(l2) >= L2, na.rm = TRUE)
}
sig_summary <- dplyr::bind_rows(
  tibble::tibble(Model = "Published (raw-scale t-test)",
                 Criterion = sprintf("P<%.2f & |FC|>=%.1f", P_CUT, FC_UP),
                 N = cnt(prot_res$P_published_unadj, fc = prot_res$FC_published)),
  tibble::tibble(Model = "A: raw-scale OLS ~Group+SALT",
                 Criterion = sprintf("P<%.2f & |FC|>=%.1f", P_CUT, FC_UP),
                 N = cnt(prot_res$rawA_P, fc = prot_res$FC_published)),
  tibble::tibble(Model = "U: limma log2 ~Group",
                 Criterion = sprintf("P<%.2f & |log2FC|>=log2 %.1f", P_CUT, FC_UP),
                 N = cnt(prot_res$P_unadj, l2 = prot_res$log2FC_unadj)),
  tibble::tibble(Model = "A: limma log2 ~Group+SALT",
                 Criterion = sprintf("P<%.2f & |log2FC|>=log2 %.1f", P_CUT, FC_UP),
                 N = cnt(prot_res$P_SALTadj, l2 = prot_res$log2FC_SALTadj)))
hr("5.3 SUMMARY - baseline proteome")
print(sig_summary)
cat("\nFDR-controlled counts (BH across 6,104 proteins):\n")
cat("  Published            FDR<0.05 :", sum(prot_res$FDR_published    < 0.05, na.rm = TRUE), "\n")
cat("  U  limma (log2)      FDR<0.05 :", sum(prot_res$FDR_unadj        < 0.05, na.rm = TRUE), "\n")
cat("  A  limma +SALT       FDR<0.05 :", sum(prot_res$FDR_SALTadj      < 0.05, na.rm = TRUE), "\n")
cat("  SALT main effect     FDR<0.05 :", sum(prot_res$FDR_SALT_effect  < 0.05, na.rm = TRUE), "\n")
cat("  SALT main effect     P<0.05   :", sum(prot_res$P_SALT_effect    < P_CUT, na.rm = TRUE),
    sprintf("(of %d proteins)\n", nrow(prot_res)))
retained <- prot_res %>% dplyr::filter(Sig_unadj) %>% dplyr::arrange(P_SALTadj)
cat("\nProteins significant UNADJUSTED (limma, P<0.05 & |log2FC|>=log2 1.5):",
    nrow(retained), "\n")
cat("  still significant after SALT adjustment:", sum(retained$Sig_SALTadj),
    sprintf("(%.1f%% retained)\n", 100 * mean(retained$Sig_SALTadj)))
cat("  lost after SALT adjustment             :", sum(!retained$Sig_SALTadj), "\n")
okc <- stats::complete.cases(prot_res$log2FC_unadj, prot_res$log2FC_SALTadj)
cat("\nPearson r(log2FC unadjusted, log2FC SALT-adjusted) =",
    round(cor(prot_res$log2FC_unadj[okc], prot_res$log2FC_SALTadj[okc]), 3), "\n")
cat("median % of the raw-scale group difference retained after adjustment =",
    round(stats::median(prot_res$pct_beta_retained, na.rm = TRUE), 1), "%\n")
head_tab <- prot_res %>%
  dplyr::filter(Gene_Name %in% HEADLINE_PROTEINS) %>%
  dplyr::select(Gene_Name, FC_published, P_published_unadj, FDR_published,
                log2FC_unadj, P_unadj, FDR_unadj,
                log2FC_SALTadj, FC_SALTadj, P_SALTadj, FDR_SALTadj,
                P_SALT_effect, pct_beta_retained, Status) %>%
  dplyr::arrange(P_SALTadj)
hr("5.4 Fate of the Figure-4A annotated proteins")
print(as.data.frame(head_tab), digits = 3, row.names = FALSE)
readr::write_csv(head_tab,
                 file.path(OUT_DIR, "Table_S2_headline_proteins_SALT_adjusted.csv"))
mk_volcano <- function(d, l2fc, p, title) {
  ggplot(d, aes(x = .data[[l2fc]], y = -log10(.data[[p]]))) +
    geom_point(aes(colour = (.data[[p]] < P_CUT & abs(.data[[l2fc]]) >= L2)),
             size = 1.3, alpha = .75) +
    scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E64B35"),
                        guide = "none") +
    geom_vline(xintercept = c(-L2, L2), linetype = "dashed", linewidth = .3) +
    geom_hline(yintercept = -log10(P_CUT), linetype = "dashed", linewidth = .3) +
    ggrepel::geom_text_repel(
      data = dplyr::filter(d, Gene_Name %in% HEADLINE_PROTEINS),
      aes(label = Gene_Name), size = 2.5, max.overlaps = 40, seed = 1) +
    labs(x = expression(log[2]~fold~change~(BR~vs~BNR)),
         y = expression(-log[10](P)), title = title) +
    theme(plot.title = element_text(size = 10, face = "bold"))
}
p_vol_U <- mk_volcano(prot_res, "log2FC_unadj",   "P_unadj",   "Unadjusted (as published)")
p_vol_A <- mk_volcano(prot_res, "log2FC_SALTadj", "P_SALTadj", "Adjusted for baseline SALT")
ggsave(file.path(OUT_DIR, "Fig_S1_volcano_unadjusted_vs_SALT_adjusted.pdf"),
       p_vol_U + p_vol_A, width = 11, height = 4.6)
p_pp <- ggplot(prot_res, aes(x = -log10(P_unadj), y = -log10(P_SALTadj))) +
  geom_point(size = 1.1, alpha = .55) +
  geom_abline(linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = -log10(P_CUT), linetype = "dotted") +
  geom_hline(yintercept = -log10(P_CUT), linetype = "dotted") +
  labs(x = expression(-log[10](P)[unadjusted]),
       y = expression(-log[10](P)[SALT - adjusted]),
       title = "Per-protein effect of adding baseline SALT")
ggsave(file.path(OUT_DIR, "Fig_S2_pvalue_scatter.pdf"), p_pp, width = 4.6, height = 4.4)
hr("6. Hallmark pathway activity")
get_hallmark <- function() {
  if (!is.na(GMT_FILE) && file.exists(GMT_FILE)) {
    message("   reading local GMT: ", basename(GMT_FILE))
    ln  <- readLines(GMT_FILE)
    tab <- purrr::map_dfr(strsplit(ln, "\t"),
                          function(p) tibble::tibble(gs_name = p[1],
                                                      gene_symbol = p[-c(1, 2)]))
  } else {
    message("   local GMT missing -> trying msigdbr (needs internet)")
    tab <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H") %>%
      dplyr::select(gs_name, gene_symbol)
  }
  tab <- dplyr::distinct(tab)
  if (!USE_ALL_HALLMARK) tab <- dplyr::filter(tab, gs_name %in% CURATED_HALLMARK)
  lapply(split(tab$gene_symbol, tab$gs_name), unique)
}
h_sets <- get_hallmark()
logmsg("Hallmark sets requested: %d", length(h_sets))
h_sets_f <- lapply(h_sets, function(g) intersect(g, rownames(mat)))
set_n <- lengths(h_sets_f)
diag_tab <- data.frame(Pathway = names(h_sets), N_total = lengths(h_sets),
                       N_in_matrix = set_n, Kept = set_n >= MIN_SET)
hr("6.1 Hallmark coverage in the baseline proteome")
print(diag_tab[order(-diag_tab$N_in_matrix), ], row.names = FALSE)
readr::write_csv(diag_tab, file.path(OUT_DIR, "Table_S3a_Hallmark_coverage.csv"))
h_sets_f <- h_sets_f[set_n >= MIN_SET]
logmsg("Usable pathways (>=%d proteins): %d", MIN_SET, length(h_sets_f))
zscore_rows <- function(m) { z <- t(scale(t(m))); z[is.na(z)] <- 0; z }
score_meanZ <- function(m, sets) {
  z <- zscore_rows(m)
  sapply(sets, function(g) colMeans(z[g, , drop = FALSE], na.rm = TRUE))
}
score_ssGSEA <- function(m, sets, alpha = 0.25) {
  N <- nrow(m)
  out <- matrix(NA_real_, ncol(m), length(sets),
                dimnames = list(colnames(m), names(sets)))
  for (s in seq_len(ncol(m))) {
    x <- m[, s]; ok <- !is.na(x)
    xv <- x[ok]; Nv <- length(xv)
    r  <- rank(xv, ties.method = "average")
    w  <- abs(r)^alpha
    o  <- order(r, decreasing = TRUE)
    for (k in seq_along(sets)) {
      inG <- rownames(m)[ok] %in% sets[[k]]
      NG  <- sum(inG)
      if (NG < 2L || NG >= Nv) next
      inGo <- inG[o]; wo <- w[o]
      sumW  <- sum(wo[inGo])
      dev   <- cumsum(ifelse(inGo, wo, 0)) / sumW -
               cumsum(ifelse(inGo, 0, 1)) / (Nv - NG)
      out[s, k] <- sum(dev) / (Nv - NG + 1)
    }
  }
  out
}
score_fun <- list(meanZ = score_meanZ, ssGSEA = score_ssGSEA)
if (requireNamespace("GSVA", quietly = TRUE)) {
  if (suppressWarnings(suppressMessages(require(GSVA, quietly = TRUE)))) {
    score_fun$gsva <- function(m, sets) {
      prm <- GSVA::gsvaParam(m, sets, minSize = MIN_SET, maxSize = 500,
                             kcdf = "Gaussian")
      as.matrix(t(GSVA::gsva(prm, verbose = FALSE)))
    }
    SCORE_METHODS <- union(SCORE_METHODS, "gsva")
  }
}
logmsg("Scoring methods run: %s", paste(SCORE_METHODS, collapse = ", "))
grp_p <- function(f, term) {
  a <- stats::anova(f)
  a[["Pr(>F)"]][match(term, rownames(a))]
}
hall_all <- purrr::map_dfr(SCORE_METHODS, function(meth) {
  S  <- score_fun[[meth]](mat, h_sets_f)
  lg <- as.data.frame(S) %>%
    tibble::rownames_to_column("SampleID") %>%
    tidyr::pivot_longer(-SampleID, names_to = "Pathway", values_to = "Score") %>%
    dplyr::left_join(sample_meta, by = "SampleID")
  lg %>%
    dplyr::group_by(Pathway) %>%
    dplyr::summarise(
      median_BR  = stats::median(Score[Group == "BR"],  na.rm = TRUE),
      median_BNR = stats::median(Score[Group == "BNR"], na.rm = TRUE),
      P_unadj_Wilcoxon = stats::wilcox.test(Score[Group == "BR"],
                                            Score[Group == "BNR"],
                                            exact = FALSE)$p.value,
      P_unadj_lm = grp_p(stats::lm(Score ~ Group), "Group"),
      P_SALTadj  = grp_p(stats::lm(Score ~ Group + Baseline_SALT), "Group"),
      beta_Group_SALTadj =
        stats::coef(stats::lm(Score ~ Group + Baseline_SALT))[["GroupBR"]],
      P_SALT_effect = grp_p(stats::lm(Score ~ Group + Baseline_SALT),
                            "Baseline_SALT"),
      beta_SALT = stats::coef(stats::lm(Score ~ Group + Baseline_SALT))[["Baseline_SALT"]],
      .groups = "drop") %>%
    dplyr::mutate(
      Method = meth,
      Direction = ifelse(median_BR > median_BNR, "Higher in BR", "Higher in BNR"),
      FDR_unadj_Wilcoxon = stats::p.adjust(P_unadj_Wilcoxon, "BH"),
      FDR_SALTadj        = stats::p.adjust(P_SALTadj, "BH"),
      FDR_SALT_effect    = stats::p.adjust(P_SALT_effect, "BH"),
      Status = dplyr::case_when(
        P_unadj_Wilcoxon < P_CUT &  P_SALTadj < P_CUT ~ "Survives adjustment",
        P_unadj_Wilcoxon < P_CUT & !P_SALTadj < P_CUT ~ "Attenuated by SALT",
        P_unadj_Wilcoxon >= P_CUT & P_SALTadj < P_CUT ~ "Unmasked by adjustment",
        TRUE ~ "NS in both")) %>%
    dplyr::arrange(P_SALTadj)
})
readr::write_csv(hall_all, file.path(OUT_DIR, "Table_S3_Hallmark_SALT_adjusted.csv"))
hr("6.3 Hallmark: unadjusted vs SALT-adjusted (per scoring method)")
for (meth in SCORE_METHODS) {
  cat("\n--- method:", meth, "---\n")
  print(as.data.frame(dplyr::filter(hall_all, Method == meth))[
    , c("Pathway","Direction","P_unadj_Wilcoxon","FDR_unadj_Wilcoxon",
        "P_SALTadj","FDR_SALTadj","P_SALT_effect","FDR_SALT_effect","Status")],
    digits = 3, row.names = FALSE)
}
S_primary <- score_fun[["meanZ"]](mat, h_sets_f)
score_long <- as.data.frame(S_primary) %>%
  tibble::rownames_to_column("SampleID") %>%
  tidyr::pivot_longer(-SampleID, names_to = "Pathway", values_to = "Score") %>%
  dplyr::left_join(sample_meta, by = "SampleID")
p_box <- ggplot(score_long, aes(Group, Score, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = .7, width = .6) +
  geom_jitter(width = .15, size = 1.1, alpha = .6) +
  facet_wrap(~ Pathway, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = GRP_COL) +
  labs(y = "Pathway activity (mean Z-score)", x = "") +
  theme(legend.position = "none", strip.text = element_text(size = 7, face = "bold"))
ggsave(file.path(OUT_DIR, "Fig_S3_Hallmark_boxplots.pdf"), p_box, width = 11, height = 7)
p_hall <- dplyr::filter(hall_all, Method == "meanZ") %>%
  dplyr::select(Pathway, P_unadj_Wilcoxon, P_SALTadj) %>%
  tidyr::pivot_longer(-Pathway, names_to = "Model", values_to = "P") %>%
  dplyr::mutate(Model = factor(Model,
                               levels = c("P_unadj_Wilcoxon","P_SALTadj"),
                               labels = c("Unadjusted","SALT-adjusted"))) %>%
  ggplot(aes(stats::reorder(Pathway, -P), -log10(P), fill = Model)) +
  geom_col(position = position_dodge(.8), width = .7) +
  coord_flip() + geom_hline(yintercept = -log10(P_CUT), linetype = "dashed") +
  scale_fill_manual(values = c("Unadjusted" = "grey60",
                               "SALT-adjusted" = "#E64B35")) +
  labs(x = "", y = expression(-log[10](P)), fill = "") +
  theme(legend.position = "bottom")
ggsave(file.path(OUT_DIR, "Fig_S4_Hallmark_before_after.pdf"), p_hall,
       width = 7.5, height = 6)
resid_mat <- limma::removeBatchEffect(
  mat, covariates = as.matrix(sample_meta$Baseline_SALT),
  design = stats::model.matrix(~ Group, sample_meta))
resid_z <- zscore_rows(resid_mat)
resid_score <- sapply(h_sets_f, function(g)
  colMeans(resid_z[g, , drop = FALSE], na.rm = TRUE))
resid_long <- as.data.frame(resid_score) %>%
  tibble::rownames_to_column("SampleID") %>%
  tidyr::pivot_longer(-SampleID, names_to = "Pathway", values_to = "Score") %>%
  dplyr::left_join(sample_meta, by = "SampleID")
resid_res <- resid_long %>%
  dplyr::group_by(Pathway) %>%
  dplyr::summarise(P_SALTresid = stats::wilcox.test(Score[Group == "BR"],
                                                    Score[Group == "BNR"],
                                                    exact = FALSE)$p.value,
                   .groups = "drop") %>%
  dplyr::mutate(FDR_SALTresid = stats::p.adjust(P_SALTresid, "BH"))
readr::write_csv(resid_res, file.path(OUT_DIR, "Table_S3b_Hallmark_SALT_residualised.csv"))
hr("6.5 Sensitivity - scores rebuilt from the SALT-residualised proteome")
print(as.data.frame(resid_res), digits = 3, row.names = FALSE)
hr("7. ELISA validation cohort")
elisa_raw <- readxl::read_excel(F_ELISA, sheet = 1)
names(elisa_raw) <- trimws(names(elisa_raw))
elisa <- elisa_raw %>%
  dplyr::transmute(Number = trimws(as.character(Number)),
                   Group  = factor(ifelse(grepl("^NR", Number), "BNR", "BR"),
                                   levels = c("BNR", "BR"))) %>%
  dplyr::bind_cols(elisa_raw %>%
                     dplyr::select(dplyr::all_of(ELISA_PROTEINS)) %>%
                     dplyr::mutate(dplyr::across(dplyr::everything(), as.numeric)))
logmsg("Validation cohort: n = %d (BNR = %d, BR = %d)",
       nrow(elisa), sum(elisa$Group == "BNR"), sum(elisa$Group == "BR"))
salt_col <- intersect(c("Baseline SALT", "Baseline_SALT", "SALT"), names(elisa_raw))
val_salt <- NULL
if (length(salt_col)) {
  val_salt <- elisa_raw %>% dplyr::transmute(
    Number = trimws(as.character(Number)),
    Baseline_SALT = suppressWarnings(as.numeric(.data[[salt_col[1]]])))
  logmsg("Baseline SALT read from column '%s' of ELISA Sheet1 (AUTHORITATIVE source)", salt_col[1])
} else if (file.exists(F_VAL_SALT)) {
  tmp <- readr::read_csv(F_VAL_SALT, show_col_types = FALSE)
  if (sum(!is.na(suppressWarnings(as.numeric(tmp$Baseline_SALT)))) > 0)
    val_salt <- tmp %>% dplyr::transmute(Number = trimws(as.character(Number)),
                                         Baseline_SALT = as.numeric(Baseline_SALT))
}
val_salt_alt <- NULL
sh <- readxl::excel_sheets(F_ELISA)
if (length(sh) > 1) {
  for (s in sh[-1]) {
    a <- suppressMessages(readxl::read_excel(F_ELISA, sheet = s, col_names = FALSE))
    v <- suppressWarnings(as.numeric(unlist(as.list(a[1, ]))))
    v <- v[!is.na(v)]
    if (length(v) == nrow(elisa)) { val_salt_alt <- v; break }
  }
}
if (!is.null(val_salt_alt)) {
  d <- which(val_salt_alt != val_salt$Baseline_SALT)
  logmsg(paste0("A secondary SALT vector found on sheet '%s'; it differs from ",
                "Sheet1 at %d position(s): %s. Sheet1 is the AUTHORITATIVE source; ",
                "the secondary vector is reported only as a robustness check."),
         sh[-1][1], length(d),
         paste(val_salt$Number[d], collapse = ", "))
}
salt_balance <- function(v) {
  tibble::tibble(
    median_BNR = stats::median(v[elisa$Group == "BNR"], na.rm = TRUE),
    median_BR  = stats::median(v[elisa$Group == "BR"],  na.rm = TRUE),
    Q1_BNR = stats::quantile(v[elisa$Group == "BNR"], .25, na.rm = TRUE),
    Q3_BNR = stats::quantile(v[elisa$Group == "BNR"], .75, na.rm = TRUE),
    Q1_BR  = stats::quantile(v[elisa$Group == "BR"],  .25, na.rm = TRUE),
    Q3_BR  = stats::quantile(v[elisa$Group == "BR"],  .75, na.rm = TRUE),
    P_Wilcoxon = stats::wilcox.test(v[elisa$Group == "BNR"],
                                    v[elisa$Group == "BR"], exact = FALSE)$p.value)
}
bal <- salt_balance(val_salt$Baseline_SALT)
hr("7.0b Baseline SALT balance in the VALIDATION cohort")
print(as.data.frame(bal), digits = 3, row.names = FALSE)
logmsg(paste0("Validation cohort baseline SALT: BNR median %.1f (IQR %.1f-%.1f) vs ",
              "BR median %.1f (IQR %.1f-%.1f); Wilcoxon P = %.3f"),
       bal$median_BNR, bal$Q1_BNR, bal$Q3_BNR, bal$median_BR, bal$Q1_BR, bal$Q3_BR,
       bal$P_Wilcoxon)
if (bal$P_Wilcoxon > 0.05)
  message("=> the validation cohort is BALANCED on baseline SALT: adjustment can\n",
          "   only refine, not explain away, the ELISA group difference.")
if (!is.null(val_salt_alt))
  print(as.data.frame(salt_balance(val_salt_alt)), digits = 3, row.names = FALSE)
cliffs <- function(x, y) {
  auc <- mean(outer(x, y, function(a, b) (a > b) + .5 * (a == b)))
  c(AUC = auc, Cliff_delta = 2 * auc - 1)
}
elisa_unadj <- purrr::map_dfr(ELISA_PROTEINS, function(p) {
  x <- elisa[[p]][elisa$Group == "BR"]; y <- elisa[[p]][elisa$Group == "BNR"]
  cd <- cliffs(x, y)
  tibble::tibble(
    Protein = p, n_BR = length(x), n_BNR = length(y),
    median_BR = stats::median(x), median_BNR = stats::median(y),
    mean_BR = mean(x), mean_BNR = mean(y),
    Direction = ifelse(stats::median(x) > stats::median(y),
                       "Higher in BR", "Higher in BNR"),
    Diff_of_medians   = stats::median(x) - stats::median(y),
    P_unadj_Wilcoxon  = stats::wilcox.test(x, y, exact = FALSE)$p.value,
    P_unadj_t         = stats::t.test(x, y)$p.value,
    AUC = cd[["AUC"]], Cliff_delta = cd[["Cliff_delta"]])
})
hr("7.1 ELISA - unadjusted (as published)")
print(as.data.frame(elisa_unadj), digits = 4, row.names = FALSE)
if (is.null(val_salt) || all(is.na(val_salt$Baseline_SALT))) {
  tibble::tibble(Number = elisa$Number,
                 Group  = as.character(elisa$Group),
                 Baseline_SALT = NA_real_) %>%
    readr::write_csv(F_VAL_SALT)
  message("\n*** TEMPLATE WRITTEN: ", F_VAL_SALT, "\n",
          "    No baseline SALT found in the ELISA workbook. Fill in\n",
          "    Baseline_SALT (one row per validation patient) and re-run.\n")
}
if (!is.null(val_salt) && !all(is.na(val_salt$Baseline_SALT))) {
  elisa2 <- dplyr::left_join(elisa, val_salt, by = "Number") %>%
    dplyr::filter(!is.na(Baseline_SALT))
  if (!is.null(val_salt_alt)) elisa2$SALT_alt <- val_salt_alt[!is.na(val_salt$Baseline_SALT)]
  ancova_one <- function(d, p, rhs = "~ Group + Baseline_SALT") {
    dd <- dplyr::mutate(d, y = .data[[p]])
    m  <- stats::lm(stats::as.formula(paste("y", rhs)), data = dd)
    mr <- stats::lm(stats::as.formula(paste("rank(y)", rhs)), data = dd)
    ml <- stats::lm(stats::as.formula(paste("log(y)", rhs)), data = dd)
    s  <- broom::tidy(m); sr <- broom::tidy(mr); sl <- broom::tidy(ml)
    tibble::tibble(
      mean_diff_BR_minus_BNR_adj = s$estimate[s$term == "GroupBR"],
      SE   = s$std.error[s$term == "GroupBR"],
      CI_lo = suppressWarnings(stats::confint(m))["GroupBR", 1],
      CI_hi = suppressWarnings(stats::confint(m))["GroupBR", 2],
      P_SALTadj      = s$p.value[s$term == "GroupBR"],
      P_SALTadj_rank = sr$p.value[sr$term == "GroupBR"],
      P_SALTadj_log  = sl$p.value[sl$term == "GroupBR"],
      beta_SALT      = s$estimate[s$term == "Baseline_SALT"],
      P_SALT_effect  = s$p.value[s$term == "Baseline_SALT"])
  }
  elisa_adj <- purrr::map_dfr(ELISA_PROTEINS, function(p) {
    tibble::tibble(Protein = p, n = nrow(elisa2)) %>%
      dplyr::bind_cols(ancova_one(elisa2, p))
  })
  hr("7.2 ELISA - SALT-adjusted ANCOVA (primary SALT vector)")
  print(as.data.frame(elisa_adj), digits = 4, row.names = FALSE)
  if (!is.null(val_salt_alt)) {
    alt <- purrr::map_dfr(ELISA_PROTEINS, function(p) {
      d2 <- elisa2 %>% dplyr::select(-Baseline_SALT) %>%
        dplyr::mutate(Baseline_SALT = .data$SALT_alt)
      tibble::tibble(Protein = p, n = nrow(d2)) %>%
        dplyr::bind_cols(ancova_one(d2, p)) %>%
        dplyr::select(Protein, P_SALTadj_alt = P_SALTadj,
                      P_SALTadj_rank_alt = P_SALTadj_rank)
    })
    hr("7.2c ELISA - sensitivity: alternative SALT vector")
    print(as.data.frame(alt), digits = 4, row.names = FALSE)
    elisa_adj <- dplyr::left_join(elisa_adj, alt, by = "Protein")
  }
  elisa_tab <- dplyr::left_join(elisa_unadj, elisa_adj, by = "Protein")
  readr::write_csv(elisa_tab, file.path(OUT_DIR, "Table_S4_ELISA_SALT_adjusted.csv"))
  readr::write_csv(elisa2, file.path(OUT_DIR, "Table_S4b_ELISA_patient_level.csv"))
} else {
  message("\n### Validation-cohort baseline SALT NOT available ------------------\n",
          "Running the pre-specified INDIRECT adjustment: the SALT slope estimated\n",
          "in the discovery proteome (Model A, per protein) quantifies how much of\n",
          "the ELISA group difference could in principle be severity-driven.\n")
  disc <- prot_res %>%
    dplyr::filter(Gene_Name %in% ELISA_PROTEINS) %>%
    dplyr::transmute(Protein = Gene_Name,
                     log2FC_unadj_disc    = log2FC_unadj,
                     log2FC_SALTadj_disc  = log2FC_SALTadj,
                     P_unadj_disc         = P_unadj,
                     P_SALTadj_disc       = P_SALTadj,
                     beta_SALT_per10_disc = beta_SALT * 10,
                     P_SALT_effect_disc   = P_SALT_effect)
  d_salt <- stats::median(meta_pat$Baseline_SALT[meta_pat$Group == "BNR"]) -
            stats::median(meta_pat$Baseline_SALT[meta_pat$Group == "BR"])
  indirect <- dplyr::left_join(elisa_unadj, disc, by = "Protein") %>%
    dplyr::mutate(
      Delta_SALT_BNR_minus_BR = d_salt,
      expected_log2FC_shift_from_SALT = beta_SALT_per10_disc * (d_salt / 10),
      pct_of_unadj_effect_explained =
        100 * abs(expected_log2FC_shift_from_SALT) / abs(log2FC_unadj_disc))
  hr("7.2b ELISA - indirect (bias) adjustment, EXPLORATORY")
  print(as.data.frame(indirect)[, c("Protein","Direction","P_unadj_Wilcoxon",
                                    "log2FC_unadj_disc","log2FC_SALTadj_disc",
                                    "P_SALTadj_disc","beta_SALT_per10_disc",
                                    "expected_log2FC_shift_from_SALT",
                                    "pct_of_unadj_effect_explained")],
        digits = 4, row.names = FALSE)
  readr::write_csv(indirect, file.path(OUT_DIR, "Table_S4_ELISA_SALT_adjusted.csv"))
}
hr("8. SALT-matched sensitivity analysis")
match_on_salt <- function(meta, caliper = 15) {
  br <- meta[meta$Group == "BR", ]
  nr <- meta[meta$Group == "BNR", ]
  nr <- nr[order(nr$Baseline_SALT), ]
  used <- rep(FALSE, nrow(br)); out <- character()
  for (i in seq_len(nrow(nr))) {
    d <- abs(br$Baseline_SALT - nr$Baseline_SALT[i]); d[used] <- Inf
    j <- which.min(d)
    if (!length(j) || !is.finite(d[j]) || d[j] > caliper) next
    used[j] <- TRUE
    out <- c(out, nr$PID[i], br$PID[j])
  }
  out
}
m_pids <- match_on_salt(meta_pat, caliper = 15)
logmsg("Matched pairs within a 15-point SALT caliper: %d", length(m_pids) / 2)
if (length(m_pids) >= 6) {
  m_meta <- sample_meta[paste0("B-", m_pids), , drop = FALSE]
  print(m_meta %>% dplyr::select(SampleID, Group, Baseline_SALT), row.names = FALSE)
  cat("SALT after matching: BR median =",
      stats::median(m_meta$Baseline_SALT[m_meta$Group == "BR"]),
      "| BNR median =",
      stats::median(m_meta$Baseline_SALT[m_meta$Group == "BNR"]), "\n")
  mU <- limma_contrast(mat[, rownames(m_meta), drop = FALSE], m_meta, "~ Group")
  mA <- limma_contrast(mat[, rownames(m_meta), drop = FALSE], m_meta,
                       "~ Group + Baseline_SALT")
  cat("\nBaseline proteome INSIDE the SALT-matched subset (n =",
      nrow(m_meta), "):\n")
  cat("   unadjusted    :", cnt(mU$P, mU$log2FC), "\n")
  cat("   SALT-adjusted :", cnt(mA$P, mA$log2FC), "\n")
  cat("   FDR<0.05 (adj):", sum(mA$FDR < 0.05, na.rm = TRUE), "\n")
  rz <- zscore_rows(mat[, rownames(m_meta), drop = FALSE])
  hs_m <- lapply(h_sets_f, function(g) intersect(g, rownames(rz)))
  hs_m <- hs_m[lengths(hs_m) >= MIN_SET]
  sm  <- sapply(hs_m, function(g) colMeans(rz[g, , drop = FALSE], na.rm = TRUE))
  sml <- as.data.frame(sm) %>% tibble::rownames_to_column("SampleID") %>%
    tidyr::pivot_longer(-SampleID, names_to = "Pathway", values_to = "Score") %>%
    dplyr::left_join(m_meta, by = "SampleID")
  hs_res <- sml %>% dplyr::group_by(Pathway) %>%
    dplyr::summarise(
      P_unadj   = stats::wilcox.test(Score[Group == "BR"], Score[Group == "BNR"],
                                     exact = FALSE)$p.value,
      P_SALTadj = grp_p(stats::lm(Score ~ Group + Baseline_SALT), "Group"),
      .groups = "drop")
  cat("\nHallmark INSIDE the SALT-matched subset:\n")
  print(as.data.frame(hs_res), digits = 3, row.names = FALSE)
} else {
  message("Too few overlapping patients to build a matched subset.")
}
lo <- max(min(meta_pat$Baseline_SALT[meta_pat$Group == "BR"]),
          min(meta_pat$Baseline_SALT[meta_pat$Group == "BNR"]))
hi <- min(max(meta_pat$Baseline_SALT[meta_pat$Group == "BR"]),
          max(meta_pat$Baseline_SALT[meta_pat$Group == "BNR"]))
logmsg("Common support of baseline SALT: [%.1f, %.1f]", lo, hi)
cs_meta <- sample_meta[sample_meta$Baseline_SALT >= lo &
                         sample_meta$Baseline_SALT <= hi, , drop = FALSE]
logmsg("Samples in the common-support region: n = %d (BR = %d, BNR = %d)",
       nrow(cs_meta), sum(cs_meta$Group == "BR"), sum(cs_meta$Group == "BNR"))
if (nrow(cs_meta) >= 8 && min(table(cs_meta$Group)) >= 3) {
  csU <- limma_contrast(mat[, rownames(cs_meta), drop = FALSE], cs_meta, "~ Group")
  csA <- limma_contrast(mat[, rownames(cs_meta), drop = FALSE], cs_meta,
                        "~ Group + Baseline_SALT")
  cat("\nBaseline proteome restricted to the common-support SALT region:\n")
  cat("   unadjusted    :", cnt(csU$P, csU$log2FC), "\n")
  cat("   SALT-adjusted :", cnt(csA$P, csA$log2FC), "\n")
}
hr("9. WHAT REMAINS AFTER ADJUSTING FOR BASELINE SALT")
cat("\n[A] BASELINE PROTEOME\n")
cat("   (i) published framework - raw-scale two-sample t-test:\n")
cat("       significant before :", cnt(prot_res$P_published_unadj, NULL,
                                       prot_res$FC_published), "\n")
cat("       significant after  :", cnt(prot_res$rawA_P, NULL,
                                       prot_res$FC_published), "\n")
cat("   (ii) limma on log2 intensities (preferred):\n")
cat("       significant before :", cnt(prot_res$P_unadj, prot_res$log2FC_unadj), "\n")
cat("       significant after  :", cnt(prot_res$P_SALTadj, prot_res$log2FC_SALTadj), "\n")
cat("       retained in both   :", sum(prot_res$Sig_unadj & prot_res$Sig_SALTadj), "\n")
cat("       lost               :", sum(prot_res$Sig_unadj & !prot_res$Sig_SALTadj), "\n")
cat("   FDR<0.05 after adjustment        :",
    sum(prot_res$FDR_SALTadj < 0.05, na.rm = TRUE), "\n")
cat("   proteins tracking baseline SALT  :",
    sum(prot_res$P_SALT_effect < P_CUT, na.rm = TRUE),
    sprintf("/%d (nominal P<0.05)\n", nrow(prot_res)))
kept <- retained %>% dplyr::filter(Sig_SALTadj)
cat("\n   Top 30 proteins that REMAIN significant after SALT adjustment:\n")
print(as.data.frame(kept[1:min(30, nrow(kept)),
                    c("Gene_Name","log2FC_unadj","P_unadj","FDR_unadj",
                      "log2FC_SALTadj","FC_SALTadj","P_SALTadj","FDR_SALTadj",
                      "pct_beta_retained")]),
      digits = 3, row.names = FALSE)
readr::write_csv(retained,
                 file.path(OUT_DIR, "Table_S5_proteins_unadjusted_significant.csv"))
cat("\n[B] HALLMARK PATHWAY ACTIVITY\n")
for (meth in SCORE_METHODS) {
  h <- dplyr::filter(hall_all, Method == meth)
  cat(sprintf(paste0("   method = %-7s | unadj P<0.05: %d/%d | ",
                     "SALT-adj P<0.05: %d/%d | SALT-adj FDR<0.05: %d\n"),
              meth, sum(h$P_unadj_Wilcoxon < P_CUT), nrow(h),
              sum(h$P_SALTadj < P_CUT), nrow(h),
              sum(h$FDR_SALTadj < 0.05)))
  s <- h %>% dplyr::arrange(P_SALTadj) %>% dplyr::slice_head(n = 5)
  for (i in seq_len(nrow(s)))
    cat(sprintf("        %-42s unadj P=%.4f -> SALT-adj P=%.4f (FDR=%.3f)\n",
                s$Pathway[i], s$P_unadj_Wilcoxon[i], s$P_SALTadj[i],
                s$FDR_SALTadj[i]))
}
cat("\n[C] ELISA (ENPP4, PF4; validation cohort n=20)\n")
print(as.data.frame(elisa_unadj)[, c("Protein","median_BR","median_BNR",
                                     "Direction","P_unadj_Wilcoxon","AUC")],
      digits = 4, row.names = FALSE)
if (exists("elisa_adj")) print(as.data.frame(elisa_adj), digits = 4, row.names = FALSE)
cat("\nAll tables/figures written to: ", OUT_DIR, "\n", sep = "")
message("\nDONE.")
PKG  <- INPUT_DIR
WRK  <- file.path(PKG, "")
OUT  <- file.path(WRK, "output_focused")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
library(ggplot2); library(dplyr); library(readr); library(tidyr)
tp <- read_csv(file.path(OUT, "Table_proteome_SALT_adjusted.csv"))
tp <- tp %>% mutate(Status = factor(Status,
  levels = c("Survives adjustment","Attenuated by SALT","Unmasked by adjustment","NS in both")))
tp$lab <- ifelse(tp$Gene_Name %in% c("GAS6","PF4","SFRP2","PRPF4","TXNRD2","ALDH9A9","AGK","THOC1","FRZB","VWF","APOA1","BGN"),
                 tp$Gene_Name, "")
pA <- ggplot(tp, aes(x = -log10(P_unadj), y = -log10(P_SALTadj), colour = Status)) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, colour = "grey40") +
  geom_text(aes(label = lab), size = 3, vjust = -0.8, hjust = 0.5, colour = "black") +
  scale_colour_manual(values = c("Survives adjustment"="#1b7837",
                                 "Attenuated by SALT"="#b2182b",
                                 "Unmasked by adjustment"="#2166ac",
                                 "NS in both"="#bdbdbd")) +
  labs(x = "-log10(P) unadjusted (limma, log2 scale)",
       y = "-log10(P) SALT-adjusted",
       title = "Baseline proteome: SALT covariate preserves the responder signal",
       colour = "Status") + theme_bw(base_size = 11)
ggsave(file.path(FIG, "figA_proteome_concordance.png"), pA, width = 7.5, height = 6)
te <- read_csv(file.path(OUT, "Table_ELISA_SALT_adjusted.csv")) %>%
  mutate(Probein = recode(Protein, ENPP4="ENPP4 (higher in BR)", PF4="PF4 (higher in BNR)"),
         p_lab = ifelse(P_SALTadj < 0.001, sprintf("P=%.1e", P_SALTadj),
                        sprintf("P=%.3f", P_SALTadj)))
pB <- ggplot(te, aes(x = adj_diff_BR_minus_BNR, y = Probein)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey40") +
  geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.2, colour = "#2166ac") +
  geom_point(size = 3, colour = "#2166ac") +
  geom_text(aes(label = p_lab), nudge_y = 0.25, size = 3.2, colour = "black") +
  labs(x = "Adjusted mean difference (Responder − Non-responder), ELISA (AU)",
       y = "", title = "ELISA validation cohort: SALT-adjusted group difference") +
  theme_bw(base_size = 11)
ggsave(file.path(FIG, "figB_elisa_forest.png"), pB, width = 7.5, height = 4)
th <- read_csv(file.path(OUT, "Table_Hallmark_SALT_adjusted.csv")) %>%
  mutate(Pathway = gsub("HALLMARK_", "", Pathway),
         Pathway = gsub("_", " ", Pathway)) %>%
  arrange(P_SALTadj) %>% slice(1:8) %>%
  pivot_longer(c(P_unadj_Wilcoxon, P_SALTadj), names_to = "Model", values_to = "P") %>%
  mutate(Model = recode(Model, P_unadj_Wilcoxon="Unadjusted", P_SALTadj="SALT-adjusted"),
         yval = -log10(P))
pC <- ggplot(th, aes(x = yval, y = reorder(Pathway, yval), fill = Model)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6) +
  scale_fill_manual(values = c("Unadjusted"="#bdbdbd","SALT-adjusted"="#2166ac")) +
  labs(x = "-log10(P)", y = "", fill = "Model",
       title = "Hallmark pathways: SALT adjustment does not alter the (non-significant) pattern") +
  theme_bw(base_size = 11)
ggsave(file.path(FIG, "figC_hallmark.png"), pC, width = 7.5, height = 5)
cat("Figures written to:", FIG, "\n")
cat("Files:\n"); print(list.files(FIG))
suppressMessages({
  library(tidyverse); library(readxl); library(ggplot2); library(ggpubr)
})
plt_markers <- c("PPBP","PF4","GP1BA","GP1BB","GP9","CD9","TUBB1","ITGA2B","ITGB3")
green_hubs  <- c("GP1BA","GP1BB","GP9","CD9")
diff <- read_excel("Diff_Proteins_R_B.vs.NR_B.xlsx", sheet = "Sheet 1")
samp_cols <- colnames(diff)[grepl("^B-(R|NR)-", colnames(diff))]
group_vec <- ifelse(grepl("^B-R-", samp_cols), "R", "NR")
sub <- diff %>% filter(Gene_Name %in% plt_markers) %>%
  column_to_rownames("Gene_Name") %>%
  dplyr::select(all_of(samp_cols)) %>% as.matrix()
Z <- t(scale(t(sub)))
platelet_score <- colMeans(Z[plt_markers, ])
green_score    <- colMeans(Z[green_hubs, ])
pf4_z          <- Z["PF4", ]
df <- data.frame(Sample = samp_cols, Group = group_vec,
                PlateletScore = platelet_score,
                GreenHubScore = green_score,
                PF4_z = pf4_z, stringsAsFactors = FALSE)
compare <- function(x, g, label){
  a <- x[g=="R"]; b <- x[g=="NR"]
  t <- t.test(a,b)$p.value; w <- wilcox.test(a,b)$p.value
  cat(sprintf("%-14s R=%.3f\u00b1%.3f  NR=%.3f\u00b1%.3f  t-p=%.3f  MW-p=%.3f\n",
              label, mean(a), sd(a), mean(b), sd(b), t, w))
  data.frame(Metric=label, Mean_R=mean(a), SD_R=sd(a), Mean_NR=mean(b), SD_NR=sd(b),
             p_ttest=t, p_wilcox=w, stringsAsFactors=FALSE)
}
res_tab <- bind_rows(
  compare(df$PlateletScore, df$Group, "PlateletScore"),
  compare(df$PF4_z,        df$Group, "PF4_z")
)
bc <- read_excel(file.path(INPUT_DIR, "blood_count_changes.xlsx"), sheet="Sheet1") %>%
  mutate(Number = as.numeric(Number)) %>% filter(!is.na(Number)) %>%
  mutate(Group = ifelse(Number <= 12, "R", "NR"))
plR <- bc$`PLT(×10^9/L) at baseline`[bc$Group=="R"]
plNR<- bc$`PLT(×10^9/L) at baseline`[bc$Group=="NR"]
cat(sprintf("\nPLT count      R=%.1f\u00b1%.1f  NR=%.1f\u00b1%.1f  t-p=%.3f  MW-p=%.3f\n",
            mean(plR), sd(plR), mean(plNR), sd(plNR),
            t.test(plR,plNR)$p.value, wilcox.test(plR,plNR)$p.value))
r1 <- cor.test(df$PlateletScore, df$PF4_z,        method="pearson")
r2 <- cor.test(df$PlateletScore, df$GreenHubScore, method="pearson")
cat(sprintf("\nPlateletScore vs PF4_z:        r=%.3f, p=%.2e\n", r1$estimate, r1$p.value))
cat(sprintf("PlateletScore vs GreenHubScore: r=%.3f, p=%.2e\n", r2$estimate, r2$p.value))
df$GroupR <- (df$Group=="R")*1
m_pf4  <- lm(PF4_z ~ GroupR + PlateletScore, data=df)
m_green<- lm(GreenHubScore ~ GroupR + PlateletScore, data=df)
cat("\nAdjusted model  PF4_z ~ Group + PlateletScore :  GroupR beta =",
    round(coef(m_pf4)["GroupR"],3), " p =", round(summary(m_pf4)$coef["GroupR","Pr(>|t|)"],3))
cat("\nAdjusted model  GreenHub ~ Group + PlateletScore: GroupR beta =",
    round(coef(m_green)["GroupR"],3), " p =", round(summary(m_green)$coef["GroupR","Pr(>|t|)"],3))
cR <- "#E64B35"; cNR <- "#4DBBD5"; set.seed(1)
pdf("Fig_platelet_PLT.pdf", w=4, h=4)
ggboxplot(bc, x="Group", y="PLT(×10^9/L) at baseline", fill="Group",
          palette=c(cR,cNR), add="jitter", legend="none") +
  stat_compare_means(method="wilcox.test", label="p.format") +
  labs(x=NULL, y="Platelet count (×10\u00b9\u00b9/L)", title="Baseline platelet count") +
  theme_classic()
dev.off()
pdf("Fig_platelet_score.pdf", w=4, h=4)
ggboxplot(df, x="Group", y="PlateletScore", fill="Group",
          palette=c(cR,cNR), add="jitter", legend="none") +
  stat_compare_means(method="wilcox.test", label="p.format") +
  geom_hline(yintercept=0, linetype="dashed", color="grey") +
  labs(x=NULL, y="Platelet quality score\n(mean z of 9 markers)", title="Platelet contamination score") +
  theme_classic()
dev.off()
ord <- df %>% arrange(Group, Sample) %>% pull(Sample)
Zo  <- Z[plt_markers, ord]
pdf("Fig_platelet_heatmap.pdf", w=7, h=5)
heatmap(Zo, Rowv=NA, Colv=NA, scale="none", col=colorRampPalette(c("blue","white","red"))(50),
        main="Platelet-marker z-scores (baseline, 23 samples)",
        xlab="Sample (NR left, R right)", ylab="Platelet quality marker",
        cexCol=0.7, cexRow=0.9)
abline(v=11.5, lwd=1.5, col="black")
dev.off()
pdf("Fig_platelet_corr.pdf", w=9, h=4)
p1 <- ggscatter(df, x="PlateletScore", y="PF4_z", color="Group",
                palette=c(cR,cNR), add="reg.line", conf.int=TRUE) +
  stat_cor(method="pearson") + labs(title="PF4 (z)") + theme_classic()
p2 <- ggscatter(df, x="PlateletScore", y="GreenHubScore", color="Group",
                palette=c(cR,cNR), add="reg.line", conf.int=TRUE) +
  stat_cor(method="pearson") + labs(title="Green-hub score (z)") + theme_classic()
print(p1 + p2)
dev.off()
cat("\nDone. Figures: Fig_platelet_PLT.pdf, Fig_platelet_score.pdf,",
    "Fig_platelet_heatmap.pdf, Fig_platelet_corr.pdf\n")