# EMT_hallmark_fig5AB.R: Fig. 5A and 5B of the revised manuscript (HALLMARK EMT score).
# Revision (2026): the EMT score is PC1 of the MSigDB HALLMARK EMT genes measured on the panel (M5930, 200 symbols,
# list in hallmark_emt_msigdb.txt; 75 are on the 979-plex panel), oriented so that higher = more mesenchymal
# (positive Spearman correlation with mean VIM, FN1, COL1A1, COL3A1, ACTA2, TAGLN). It replaces the 76-gene score
# of EMT_related.Rmd, whose plotting style is kept here.
#   5A: EMT score in tumour single cells by compartment (Carcinoma includes undifferentiated carcinoma).
#   5B: EMT score vs mean distance (k = 3) to the nearest SPP1+/IGF- or IGF+/SPP1- macrophages in the same FOV,
#       faceted by compartment and patient p53 group; Spearman rho per facet.
# Run from code_organize/fig5/ (relative paths, as in the other scripts). Outputs go to FIG5_OUT
# (default ../../../fig5_related/analy/plots): Fig5A_hallmark.png, Fig5B_hallmark.png, Fig5B_hallmark_rho.csv.
suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(FNN); library(patchwork)
})
OUT <- Sys.getenv("FIG5_OUT", "../../../fig5_related/analy/plots"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
k <- 3; macro_label <- "Macrophage/DC"
tumor_keep <- c("Ambiguous", "Sarcoma", "Carcinoma", "Undif Carci")

# ---- HALLMARK EMT score per cell ----
H <- readLines("hallmark_emt_msigdb.txt"); H <- H[nzchar(H)]
obj <- readRDS("../../../fig2_related/analy/data/uter_seurat_simp_2025.rds"); genes <- rownames(obj)
X <- GetAssayData(obj, assay = "RNA", slot = "data")
gs <- intersect(H, genes)
score <- prcomp(t(X[gs, ]), center = TRUE, scale. = TRUE)$x[, 1]
ref <- Matrix::colMeans(X[intersect(c("VIM", "FN1", "COL1A1", "COL3A1", "ACTA2", "TAGLN"), genes), ])
if (cor(score, ref, method = "spearman") < 0) score <- -score
obj$S_HALLMARK <- score
cat(length(gs), "of", length(H), "HALLMARK EMT genes on the panel\n")

# ---- macrophage groups (SPP1+/IGF- vs IGF+/SPP1-) ----
mc  <- which(obj$annV7_noNum == macro_label)
em  <- X[c("SPP1", "IGF2", "IGFBP5"), mc]
igf <- colMeans(em[c("IGF2", "IGFBP5"), ])
gmap <- setNames(ifelse(em["SPP1", ] > 0 & igf == 0, "SPP1_only",
                 ifelse(em["SPP1", ] == 0 & igf > 0, "IGF_only", NA)), colnames(em))
base <- obj@meta.data %>% filter(!is.na(MS)) %>%
  transmute(S_HALLMARK, TMA_FOV = TMA_FOV, cell_type = annV7_noNum, x = cent_X, y = cent_Y,
            p53_grp = factor(if_else(MS == "p53", "p53 abnl", "p53 WT"), levels = c("p53 WT", "p53 abnl")),
            cell_id = rownames(.)) %>% mutate(mph_group = gmap[cell_id])

# ---- Fig 5A ----
col_ct <- c("Carcinoma" = "#000075", "Ambiguous" = "#4363d8", "Sarcoma" = "#ffd8b1")
a <- base %>% filter(cell_type %in% tumor_keep) %>%
  mutate(celltype = factor(if_else(cell_type %in% c("Carcinoma", "Undif Carci"), "Carcinoma", cell_type),
                           levels = c("Carcinoma", "Ambiguous", "Sarcoma")))
set.seed(1)
p5a <- ggplot(a, aes(x = celltype, y = S_HALLMARK)) +
  geom_point(aes(color = celltype), shape = 16, size = 0.8, alpha = 0.4, position = position_jitter(width = 0.25)) +
  geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0, color = "grey", linewidth = 0.6) +
  scale_color_manual(values = col_ct) + coord_flip() + theme_classic() +
  labs(title = "EMT scores in tumor single cells", x = NULL, y = "EMT score") +
  theme(legend.position = "none", axis.text = element_text(color = "black", size = 11),
        axis.title = element_text(size = 12), plot.title = element_text(hjust = 0.5))
ggsave(file.path(OUT, "Fig5A_hallmark.png"), p5a, width = 6.5, height = 4, dpi = 300, bg = "white")

# ---- Fig 5B: distance from each tumour cell to its k nearest macrophages of one group, per FOV ----
res_for <- function(target) {
  base %>% group_by(TMA_FOV) %>% group_modify(function(d, ...) {
    tu <- d %>% filter(cell_type %in% tumor_keep)
    ms <- d %>% filter(cell_type == macro_label, mph_group == target)
    if (nrow(tu) == 0) return(tu)
    if (nrow(ms) < k) { tu$dist <- NA_real_; return(tu) }
    tu$dist <- rowMeans(get.knnx(as.matrix(ms[, c("x", "y")]), as.matrix(tu[, c("x", "y")]), k = k)$nn.dist); tu
  }) %>% ungroup() %>%
    mutate(compartment = factor(if_else(cell_type %in% c("Carcinoma", "Undif Carci"), "Carcinoma", cell_type),
                                levels = c("Ambiguous", "Carcinoma", "Sarcoma"))) %>%
    filter(compartment %in% c("Ambiguous", "Carcinoma", "Sarcoma"), is.finite(dist))
}
rs <- list(`SPP1+ / IGF- Macrophages` = res_for("SPP1_only"), `IGF+ / SPP1- Macrophages` = res_for("IGF_only"))

col_p53 <- c("p53 WT" = "#D08C28", "p53 abnl" = "#2A8C6E")
rho_all <- list()
make_exclusive_plot <- function(df, title) {
  plot_df <- df %>% filter(is.finite(dist), is.finite(S_HALLMARK))
  lab <- plot_df %>% group_by(compartment, p53_grp) %>%
    summarise(rho = cor(dist, S_HALLMARK, method = "spearman"), n_cells = n(), .groups = "drop") %>%
    mutate(txt = sprintf("rho = %.3f", rho), block = title)
  rho_all[[title]] <<- lab
  ggplot(plot_df, aes(x = dist, y = S_HALLMARK)) +
    geom_point(aes(color = p53_grp), shape = 16, size = 0.20, alpha = 0.18) +
    geom_smooth(method = "lm", formula = y ~ x, color = "#666666", linewidth = 0.6, se = FALSE) +
    facet_grid(p53_grp ~ compartment) +
    scale_color_manual(values = col_p53, guide = "none") +
    theme_classic(base_size = 11) +
    theme(strip.background = element_rect(fill = "white", color = "grey20", linewidth = 0.6),
          strip.text = element_text(size = 10, face = "bold"), axis.title = element_text(size = 11),
          axis.text = element_text(size = 9, color = "grey20"), axis.line = element_line(color = "grey20", linewidth = 0.5),
          plot.title = element_text(size = 12, face = "bold", hjust = 0.5), panel.spacing = unit(0.7, "lines")) +
    labs(title = title, x = "Distance to nearest Macrophage cells", y = "EMT score") +
    geom_text(data = lab, aes(x = mean(range(plot_df$dist)), y = Inf, label = txt), inherit.aes = FALSE, vjust = 1.6, size = 3.9)
}
p5b <- make_exclusive_plot(rs[[1]], names(rs)[1]) | make_exclusive_plot(rs[[2]], names(rs)[2])
ggsave(file.path(OUT, "Fig5B_hallmark.png"), p5b, width = 16, height = 5, dpi = 300, bg = "white")
r <- bind_rows(rho_all)
write.csv(r %>% select(block, compartment, p53_grp, rho, n_cells), file.path(OUT, "Fig5B_hallmark_rho.csv"), row.names = FALSE)
print(as.data.frame(r[, c("block", "compartment", "p53_grp", "txt", "n_cells")]))
