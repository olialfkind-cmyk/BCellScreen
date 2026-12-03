# Load packages
library(scRepertoire)         
library(tidyverse)             
library(Seurat)                
library(viridis)              
library(readxl)               
library(patchwork)   
library(ggpubr)         

# ------------------------------------------------------------------------------
# Figure 3A: UMAP with inferred transition arrows (ASC-directed)
# ------------------------------------------------------------------------------
#Get transition indices
startrac <- readRDS("Output/startrac/startrac_out_AnaB_251106.rds") 
pTrans <- startrac@pIndex.sig.tran
#Transition for ASC
ASC <- pTrans %>% filter(index == "ASC") %>% filter(aid == "AnaB")

#UMAP with cellcolors
bc <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")
cellcolors <- viridis::magma(14)[5:14]
cellcolors[3] <- "#120D32FF"

# Arrow coordinates table; expected columns: Start, x_start, y_start, xend, yend
df <- readxl::read_excel("Output/startrac/arrows_table.xlsx")


# Base plot: UMAP of B cells, colored by cell type
p3a_base <- DimPlot(
  bc,
  reduction = "umap.harmony",
  group.by = "celltype_d",
  label = FALSE,
  cols = cellcolors
) +
  xlab("UMAP1") +
  ylab("UMAP2") +
  ggpubr::theme_classic2()

# Final: data-driven arrows from selected sources (AtM, Bm, GCB) pointing toward ASC region
p3a <- p3a_base +
  geom_curve(
    data = df %>% filter(Start == "AtM"),
    aes(x = x_start, y = y_start, xend = xend, yend = yend),
    arrow = arrow(),
    curvature = 0.6,
    size = 2
  ) +
  geom_curve(
    data = df %>% filter(Start == "Bm"),
    aes(x = x_start, y = y_start, xend = xend, yend = yend),
    arrow = arrow(),
    curvature = -0.4,
    size = 1
  ) +
  geom_curve(
    data = df %>% filter(Start == "GCB"),
    aes(x = x_start, y = y_start, xend = xend, yend = yend),
    arrow = arrow(),
    curvature = -0.4,
    size = 0.5
  ) +
  geom_point(aes(x = 10, y = -4), colour = "black", size = 2.5)

ggsave(
  filename = "Output/Figures/Figure3/figure3a.svg",
  plot = p3a,
  width = 5, height = 5, units = "in"
)




# ------------------------------------------------------------------------------
# Figure 3B: Enriched transitions to ASC across B cell states (bar chart)
# ------------------------------------------------------------------------------
startrac <- readRDS("Output/startrac/startrac_out_AnaB_251106.rds")
pTrans <- startrac@pIndex.sig.tran

ASC <- pTrans %>%
  filter(index == "ASC", aid == "AnaB", majorCluster != "ASC")

cellcolors <- viridis::magma(14)[5:14]
cellcolors[2] <- "#120D32FF"

# Plot + save
p3b <- ggplot(
  data = ASC,
  mapping = aes(x = reorder(majorCluster, value), y = value)
) +
  geom_bar(aes(fill = majorCluster), stat = "identity") +
  ggprism::theme_prism() +
  coord_flip() +
  xlab("Cell types") +
  ylab("pTrans toward ASC") +
  scale_fill_manual(values = cellcolors)

ggsave(
  filename = "Output/Figures/Figure3/figure3b.svg",
  plot = p3b,
  width = 5, height = 5, units = "in"
)





# ------------------------------------------------------------------------------
# Figure 3C: T cell UMAP 
# ------------------------------------------------------------------------------
tc <- readRDS("Output/TC/tcells_clustered_projectTIL_241025.rds")

p3c <- DimPlot(
  tc,
  reduction = "umap.harmony",
  group.by = "TC2",
  label = TRUE
) +
  xlab("UMAP1") +
  ylab("UMAP2") +
  theme(legend.position = "none")

ggsave(
  filename = "Output/Figures/Figure3/figure3c.svg",
  plot = p3c,
  width = 4.7, height = 4, units = "in"
)


# ------------------------------------------------------------------------------
# Figure 3D: LIANA ligand–receptor interactions targeting AtM (top 10)
# ------------------------------------------------------------------------------
library(liana)

# get Liana results
liana_test <- readRDS("liana_test_totalcomm251023_251023.rds")

# Select T cells
tcells <- (liana_test$source %>% table() %>% names())[5:14]

# LIANA dotplot for sources targeting AtM; then extract plotted data
p <- liana_test %>%
  liana_dotplot(
    source_groups = tcells,
    target_groups = c("AtM"),
    ntop = 10
  )

df <- p@data

# Custom dotplot: filter for significant interactions (aggregate_rank < 0.05),
# color by magnitude and size by specificity.
p3d <- ggplot(
  df %>% filter(aggregate_rank < 0.05),
  aes(x = source, y = interaction, colour = magnitude, size = specificity, group = source)
) +
  geom_vline(aes(xintercept = source), alpha = 0.1, linetype = 2) +
  geom_hline(aes(yintercept = interaction), linetype = 2, alpha = 0.1) +
  geom_point() +
  ggpubr::theme_classic2() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  ggtitle("AtM") +
  theme(plot.title = element_text(hjust = 0.5)) +
  scale_color_viridis()

ggsave(
  filename = "Output/Figures/Figure3/figure3d.svg",
  plot = p3d,
  width = 5, height = 5, units = "in"
)


# ------------------------------------------------------------------------------
# Figure 3E–F: Violin plots for CCR1 and FCRL4 across B cell states
# ------------------------------------------------------------------------------
#Get data
bc <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")
#Get colors
cellcolors <- viridis::magma(14)[5:14]
cellcolors[2] <- "#120D32FF"
#Order b cells
my_levels <- c("Naive", "Interferon", "Stressed", "ACB", "PreGC", "GCB", "Bm", "AtM", "ASC")
bc$celltype_d <- factor(x = bc$celltype_d, levels = rev(my_levels))
# Violin for CCR1
p3e <- VlnPlot(
  bc,
  features = "CCR1",
  group.by = "celltype_d",
  cols = cellcolors
) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  ylim(0, 4) +
  xlab("")

# Violin for FCRL4
p3f <- VlnPlot(
  bc,
  features = "FCRL4",
  group.by = "celltype_d",
  cols = cellcolors
) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  ylim(0, 4) +
  xlab("")

# Arrange side-by-side with patchwork
p3ef <- p3e | p3f

ggsave(
  filename = "Output/Figures/Figure3/figure3ef.svg",
  plot = p3ef,
  width = 10, height = 5, units = "in"
)








