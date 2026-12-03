library(tidyverse)
library(Seurat)    
library(ggprism)    
library(viridis)   



#Load seurat object
bc <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")
#Define colors and align celltypes
cellcolors <- viridis::magma(14)[5:14]
cellcolors[2] <- "#120D32FF"
my_levels <- c("Naive", "Interferon", "Stressed", "ACB", "Bm", "AtM", "PreGC", "GCB", "ASC")
bc$celltype_d <- factor(x = bc$celltype_d, levels = (my_levels))
cellcolors2 <- c(cellcolors[7], cellcolors[6], cellcolors[9], cellcolors[1], cellcolors[4], cellcolors[2], cellcolors[8], cellcolors[5], cellcolors[3])

# ------------------------------------------------------------------------------
# Figure 5A, 5B: Tissue-level violins for CD55 and CXCR5 with p-values
# ------------------------------------------------------------------------------
# Two-group comparison: Lung vs Tumor
my_comparisons <- list(c("Lung", "Tumor"))
# CD55 by Tissue
p5a <- VlnPlot(
  bc, features = "CD55", group.by = "Tissue",
  cols = c("#D44292", "#4B2991"), pt.size = 0
) +
  # Show mean as a thick dash (shape 95); size intentionally large for visibility
  stat_summary(fun = mean, geom = "point", size = 25, colour = "black", shape = 95) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  # Avoid dropping data beyond limits; use coord_cartesian
  coord_cartesian(ylim = c(0, 3.5)) +
  stat_compare_means(comparisons = my_comparisons, label = "p.format", label.y = 3.3)

ggsave(
  filename = "Output/Figures/Figure5/Figure5a.svg",
  plot = p5a, width = 5, height = 5, units = "in"
)

# CXCR5 by Tissue
p5b <- VlnPlot(
  bc, features = "CXCR5", group.by = "Tissue",
  cols = c("#D44292", "#4B2991"), pt.size = 0
) +
  stat_summary(fun = mean, geom = "point", size = 25, colour = "black", shape = 95) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_cartesian(ylim = c(0, 3.5)) +
  stat_compare_means(comparisons = my_comparisons, label = "p.format", label.y = 3.3)

ggsave(
  filename = "Output/Figures/Figure5/Figure5b.svg",
  plot = p5b, width = 5, height = 5, units = "in"
)



# ------------------------------------------------------------------------------
# Figure 5C, 5D: Cell state–level violins for CD55 and CXCR5
# ------------------------------------------------------------------------------
# CD55 across B cell states
p5c <- VlnPlot(
  bc, features = "CD55", group.by = "celltype_d",
  cols = cellcolors2, pt.size = 0
) +
  # Thinner mean marker than tissue plots
  stat_summary(fun = mean, geom = "point", size = 15, colour = "black", shape = 95) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

ggsave(
  filename = "Output/Figures/Figure5/figure5c.svg",
  plot = p5c, width = 5, height = 5, units = "in"
) 


# CXCR5 across B cell states
p5d <- VlnPlot(
  bc, features = "CXCR5", group.by = "celltype_d",
  cols = cellcolors2, pt.size = 0
) +
  stat_summary(fun = mean, geom = "point", size = 15, colour = "black", shape = 95) +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

ggsave(
  filename = "Output/Figures/Figure5/figure5d.svg",
  plot = p5d, width = 5, height = 5, units = "in"
)


# ------------------------------------------------------------------------------
# Figure 5E, 5F: External validation by patient and cell type (CSV)
# ------------------------------------------------------------------------------
test <- read.csv("Output/Blueprint/blueprint_CD55_by_patient_by_new_celltype1_cancer.csv")

# Set order of cell types for plotting 
my_levels_ext <- c("Naive", "Interferon", "Stressed", "MT1X+", "ACB", "Bm", "AtM", "PreGC", "GCB", "ASC")
test$celltype <- factor(x = test$celltype, levels = my_levels_ext)

# CXCR5 by cell type, jittered per sample, colored by histology
p5f <- ggplot(test, aes(y = CXCR5, x = celltype)) +
  geom_jitter(aes(colour = Histo), alpha = 0.1, width = 0.2, height = 0) +
  # Overlay median per celltype as a connected path with points
  stat_summary(fun = median, geom = "path", mapping = aes(group = -1)) +
  stat_summary(fun = median, geom = "point", mapping = aes(group = -1)) +
  ggprism::theme_prism() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_cartesian(ylim = c(0, 3))

ggsave(
  filename = "Output/Figures/Figure5/figure5f.svg",
  plot = p5f, width = 5, height = 5, units = "in"
)


# CD55 by cell type, jittered per sample, colored by histology
p5e <- ggplot(test, aes(y = CD55, x = celltype)) +
  geom_jitter(aes(colour = Histo), alpha = 0.1, width = 0.2, height = 0) +
  stat_summary(fun = median, geom = "path", mapping = aes(group = -1)) +
  stat_summary(fun = median, geom = "point", mapping = aes(group = -1)) +
  ggprism::theme_prism() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  coord_cartesian(ylim = c(0, 3))

ggsave(
  filename = "Output/Figures/Figure5/figure5e.svg",
  plot = p5e, width = 5, height = 5, units = "in"
)
