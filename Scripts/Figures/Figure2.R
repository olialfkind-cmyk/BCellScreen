# Load required packages
library(cytofWorkflow)  
library(tidyverse)      
library(Seurat)         
library(viridis)        
library(scCustomize)   

# =========================
# Figure 2a: Global UMAP
# =========================

#####Figure 2a: UMAP from flow cytometry data

#Load data
sce.merged <- readRDS("Data/SCreen/sce_merged_250525.rds")

#Define colors
colors4 <- c("#46327e",  "#4ac16d", "#1fa187", "#277f8e", "#365c8d", "#fde275" , "#a0da39", "black")

  
# UMAP colored by cluster identity
p2a <- plotDR(
  sce.merged,
  method = "UMAP",
  color_by = "Cells",
  k_pal = colors4
) +
  ggprism::theme_prism() +
  annotate("text", y = -8, x = -8, label = "B cells") +
  annotate("text", y =  4, x =  6, label = "T cells") +
  annotate("text", y =  2, x = -0.5, label = "Monocytes") +
  annotate("text", y = 10, x = -5, label = "Neutrophils") +
  annotate("text", y =  3.2, x = -0.3, label = "Macrophages") +
  annotate("text", y =  6, x = -4, label = "Epcam+") +
  annotate("text", y =  5, x = -0.5, label = "Eosinophils") +
  annotate("text", y =  5, x = -9, label = "Unknown")

# Save
ggsave(
  filename = "Output/Figures/Figure2/Figure2a.svg",
  plot = p2a,
  width = 10, height = 10, units = "in"
)


# =========================
# Figure 2f: B cell UMAP
# =========================

# Seurat object 
bc <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")

# colors
cellcolors <- viridis::magma(14)[5:14]
cellcolors[3] <- "#120D32FF"  # dark purple to separate a key cluster

# UMAP
p2f <- DimPlot(
  bc,
  reduction = "umap.harmony",
  group.by = "celltype_d",
  label = FALSE,
  cols = cellcolors
) +
  xlab("UMAP1") +
  ylab("UMAP2") +
  ggprism::theme_prism()

ggsave(
  filename = "Output/Figures/Figure2/figure2f.svg",
  plot = p2e,
  width = 5, height = 5, units = "in"
)


# =========================
# Figure 2g: B cell marker dot plot
# =========================

# Markers
marker_to_plot <- c(
  "TCL1A", "IGHD", "IGHM",                   # Naive
  "IFIT3", "IFI44L", "IFIT1",                # Interferon
  "HSPA1A", "DNAJB1", "HSPA1B",              # Stressed
  "TNFSF9", "NR4A2", "CD69", "CD83",         # ACB
  "ENO1", "PSME2", "NME1",                   # PreGC
  "MEF2B", "BCL6", "RGS13",                  # GCB
  "CRIP1", "ITGB1",                          # Bm 
  "DUSP4", "FCRL5", "ITGAX",                 # AtM
  "TXNDC5", "MYDGF", "MZB1", "SDC1"          # ASC
)

# Explicit ordering of B cell states in the figure (reversed for top-to-bottom reading)
my_levels <- c("Naive", "Interferon", "Stressed", "ACB", "PreGC", "GCB", "Bm", "AtM", "ASC")
bc$celltype_d <- factor(x = bc$celltype_d, levels = rev(my_levels))

# Dot plot: expression (color) and percent expressing (dot size) per cell state
p2g <- DotPlot_scCustom(
  bc,
  features = marker_to_plot,
  group.by = "celltype_d",
  flip_axes = FALSE
) +
  ggprism::theme_prism() +
  geom_vline(xintercept = c(3.5, 6.5, 9.5, 13.5, 16.5, 19.5, 21.5, 24.5)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

ggsave(
  filename = "Output/Figures/Figure2/figure2f.svg",
  plot = p2g,
  width = 8.5, height = 4, units = "in"
)
