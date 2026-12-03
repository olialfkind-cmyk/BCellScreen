library(tidyverse)
library(ggprism)  
library(rstatix)   
library(gt)        
library(readxl)    
library(Seurat)    
library(PCAtools)  


# ------------------------------------------------------------------------------
# Table S7: Pairwise tests of CD55 vs GCB (Wilcoxon and t-tests)
# ------------------------------------------------------------------------------
# Input: CSV with per-patient values and celltype
# Filter out non-primary groups (consistent with manuscript focus)
test <- read.csv("Output/Blueprint/blueprint_CD55_by_patient_by_new_celltype1_cancer.csv") %>%
  filter(!(celltype %in% c("PreGC", "Bm", "AtM", "ASC")))


# Define plotting order (ensure consistent ordering and factor behavior)
my_levels <- c("Naive", "Interferon", "Stressed", "MT1X+", "ACB", "GCB")
test$celltype <- factor(test$celltype, levels = my_levels)

# Pairwise t-tests vs GCB (parametric) for reporting; consider p.adjust.method if multiple comparisons
pairwise.test <- test %>% t_test(CD55 ~ celltype, ref.group = "GCB")


# Export a clean table (drop ancillary columns) as a Word docx via gt
pairwise.test %>%
  select(-statistic, -df, -p.adj.signif) %>%
  gt() |>
  gtsave("Output/Figures/SupplFig4/suppl_table7.docx")


# ------------------------------------------------------------------------------
# UMAP by tissue
# ------------------------------------------------------------------------------
bc <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")

p_umap <- DimPlot(
  bc,
  reduction = "umap.harmony",
  group.by = "Tissue",
  label = FALSE,
  cols = c("#ED5983", "#782B9D")
) +
  xlab("UMAP1") +
  ylab("UMAP2") +
  ggprism::theme_prism()

ggsave(
  filename = "Output/Figures/SupplFig4/supp_figure_UMAP.svg",
  plot = p_umap, width = 5, height = 5, units = "in"
)


# ------------------------------------------------------------------------------
# Tissue violin plots for selected validation markers (flow vs gene symbols)
# ------------------------------------------------------------------------------
seurat <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")

# flow labels and gene symbols (paired)
hits_flow <- c("CD55", "CD279", "CD278", "CD185", "CD272", "CD275", "CD360", "CD2")
hits      <- c("CD55", "PDCD1", "ICOS", "CXCR5", "BTLA", "ICOSLG", "IL21R", "CD2")

# Loop through markers and save individual violins by Tissue
for (i in seq_along(hits)) {
  p_violin <- VlnPlot(
    seurat,
    features = hits[i],
    cols = c("#ED5983", "#782B9D"),
    group.by = "Tissue",
    pt.size = 0
  ) +
    ggtitle(paste0(hits_flow[i], " / ", hits[i])) +
    ggprism::theme_prism() +
    theme(legend.position = "none") +
    # Prefer coord_cartesian to avoid dropping outliers beyond limits
    coord_cartesian(ylim = c(0, 4))
    # Optional: add Wilcoxon p-value
    # + stat_compare_means(comparisons = my_comparisons, label = "p.format", label.y = 3.8)

  ggsave(
    file = paste0("Output/Figures/SupplFig4/", hits_flow[i], ".svg"),
    plot = p_violin, width = 5, height = 5, units = "in"
  )
}


# ------------------------------------------------------------------------------
# PROGENy pathway activities: line plot across B cell states
# ------------------------------------------------------------------------------
test_prog <- readRDS("Output/decoupleR/blueprint_bypatient_bycelltype_cancer_progeny_wider_df_joined_by_transcript_scaled.rds")

# Factor ordering for cell types (include GC subsets)
my_levels <- c("Naive", "Interferon", "Stressed", "MT1X+", "ACB", "Bm", "AtM", "PreGC",
               "DZ-GCB", "LZ-GCB", "Cycling-GCB", "ASC")
test_prog$celltype <- factor(test_prog$celltype, levels = my_levels)

# Summarize pathway activities by median across patients
test_prog_plot <- test_prog %>%
  group_by(celltype) %>%
  summarise(
    PI3K = median(Path_PI3K, na.rm = TRUE),
    p53  = median(Path_p53,  na.rm = TRUE),
    MAPK = median(Path_MAPK, na.rm = TRUE),
    .groups = "drop"
  )


  # Plot key pathways across ordered cell states; omit non-primary states for clarity
p_progeny <- ggplot(
  test_prog_plot %>% filter(!(celltype %in% c("Interferon", "Stressed", "MT1X+", "PreGC"))),
  aes(celltype, group = 1)
) +
  geom_line(aes(y = MAPK, color = "MAPK"), size = 2) +
  geom_line(aes(y = p53,  color = "p53"),  size = 2) +
  geom_line(aes(y = PI3K, color = "PI3K"), size = 2) +
  ggprism::theme_prism() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  ylab("Median pathway activity (scaled)") +
  scale_color_manual(values = c("MAPK" = "#F59E0B", "p53" = "#3B82F6", "PI3K" = "#10B981"))

ggsave(
  file = "Output/Figures/SupplFig4/progeny_supplemental.svg",
  plot = p_progeny, width = 5, height = 5, units = "in"
)

# ------------------------------------------------------------------------------
# Supplemental: PCA on validation markers (excluding PBMCs and Adjacent); biplot by Tissue
# ------------------------------------------------------------------------------

#
table_flow_validation_MFI <- readxl::read_excel("Output/validation_markers_MFI.xlsx")

# Prepare PCA inputs:
# - rowdata: features (markers) in rows; samples in columns
# - coldata: metadata for samples (Tissue, Patient)
rowdata <- table_flow_validation_MFI %>%
  filter(Tissue != "PBMCs", Tissue != "Adjacent") %>%
  column_to_rownames(var = "ID") %>%
  select(all_of(colnames(table_flow_validation_MFI)[4:26])) %>%
  t()

coldata <- table_flow_validation_MFI %>%
  column_to_rownames(var = "ID") %>%
  filter(Tissue != "PBMCs", Tissue != "Adjacent") %>%
  select(all_of(colnames(table_flow_validation_MFI)[2:3]))  # Tissue, Patient

# Run PCA
p <- PCAtools::pca(rowdata, metadata = coldata)

# Publication biplot: PC2 vs PC1, colored by Tissue, with encircling
p4b <- PCAtools::biplot(
  p,
  colby = "Tissue",
  x = "PC2", y = "PC1",
  colkey = c("Tumor" = "#782B9D", "Lung" = "#ED5983"),
  encircle = TRUE, encircleFill = FALSE,
  encircleAlpha = 1, encircleLineSize = 5,
  gridlines.major = FALSE, lab = c(), labSize = 0,
  legendPosition = "top", legendLabSize = 16, legendIconSize = 8.0
) +
  ggprism::theme_prism()

ggsave(
  filename = "Output/Figures/SupplFig4/supplemental_PCA.svg",
  plot = p4b,
  width = 5, height = 5, units = "in"
)

