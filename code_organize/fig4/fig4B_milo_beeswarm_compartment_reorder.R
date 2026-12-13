# fig4B_milo_beeswarm_compartment_reorder.R
# Purpose: Regenerate Fig4B MiloR beeswarm plot with y-axis sorted by
#          tumor / stroma / immune compartments (reviewer revision).
# Output:  fig4_related/analy/plot/fig4B_milo_beeswarm_compartment_sorted.png

library(Seurat)
library(miloR)
library(SingleCellExperiment)
library(scater)
library(dplyr)
library(patchwork)
library(ggplot2)

# ── Paths ─────────────────────────────────────────────────────────────────────
# Run from code_organize/fig4/ (relative paths, as in the other scripts)
seurat_path <- "../../../fig2_related/analy/data/uter_seurat_simp_2025.rds"
out_png     <- "../../../fig4_related/analy/plot/fig4B_milo_beeswarm_compartment_sorted.png"

# ── Rebuild MiloR (same settings as miloR_Run.Rmd) ────────────────────────────
seurat_obj <- readRDS(seurat_path)
seurat_obj@meta.data$MS2 <- seurat_obj@meta.data$MS
seurat_obj@meta.data$MS2[!is.na(seurat_obj@meta.data$MS2) & seurat_obj@meta.data$MS2 != "p53"] <- "non_p53"

# Drop cells from patients with no MS assignment (causes NA rows in design matrix)
seurat_obj <- seurat_obj[, !is.na(seurat_obj@meta.data$MS2)]

VSp53_sce      <- as.SingleCellExperiment(seurat_obj)
VSp53_sce_milo <- Milo(VSp53_sce)
VSp53_sce_milo <- buildGraph(VSp53_sce_milo,   k = 30, d = 30, reduced.dim = "HARMONY")
VSp53_sce_milo <- makeNhoods(VSp53_sce_milo,   prop = 0.1, k = 30, d = 30,
                              refined = TRUE, reduced_dims = "HARMONY")
VSp53_sce_milo <- countCells(VSp53_sce_milo,
                              meta.data = data.frame(colData(VSp53_sce_milo)),
                              sample = "acc")

design_df <- distinct(data.frame(colData(VSp53_sce_milo))[, c("acc", "MS2")])
rownames(design_df) <- design_df$acc

VSp53_sce_milo  <- calcNhoodDistance(VSp53_sce_milo, d = 30, reduced.dim = "HARMONY")
da_results      <- testNhoods(VSp53_sce_milo, design = ~ MS2,
                               design.df = design_df, reduced.dim = "HARMONY")

colData(VSp53_sce_milo)$celltype <- seurat_obj@meta.data$annV7_noNum

# ── Annotate & filter (same as original) ──────────────────────────────────────
da_results <- annotateNhoods(VSp53_sce_milo, da_results, coldata_col = "celltype")
da_results$celltype <- ifelse(da_results$celltype_fraction < 0.7,
                               "Mixed", da_results$celltype)
da_results2 <- subset(da_results, !da_results$celltype %in% c("Undif Carci", "Mixed"))

# ── Compartment order (bottom → top on y-axis) ────────────────────────────────
compartment_order <- c(
  # Stroma
  "Benign Endometrial gland", "Benign Stroma", "Myometrium", "Endothelial",
  # Tumor
  "Ambiguous", "Carcinoma", "Sarcoma",
  # Immune
  "Macrophage/DC", "Plasma/B", "T"
)
da_results2$celltype <- factor(da_results2$celltype, levels = compartment_order)

# ── Plot (same aesthetics as original) ────────────────────────────────────────
p <- plotDAbeeswarm(da_results2, group.by = "celltype", alpha = 0.1) +
  scale_color_gradient2(
    low      = "blue",
    mid      = "white",
    high     = "red",
    midpoint = 0,
    na.value = "grey85"
  )

ggsave(out_png, plot = p, height = 7, width = 9)
message("Saved: ", out_png)
