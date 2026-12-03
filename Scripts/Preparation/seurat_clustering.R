library(Seurat)


#Load batch-corrected file
seurat <- readRDS(file.path(Path_to_load, "seurat_postIntegration_joined_240918.rds"))

#Check marker genes
DotPlot(seurat, features = c("CD3E", "CD3G", "CD2", "CD4", "CD8A", "MS4A1", "CD19", "CD79A", "CD27", "CD38", "MZB1", "DERL3", "XBP1", "SDC1", "BCL6"))

##Assign T cells, B cells, remove non-lymphocyte clusters
seurat_clean <- subset(x = seurat, idents = c(21, 26), invert = TRUE)


#Assign B and T cells
cluster_b_t <- readxl::read_excel("Genes/Clusters_T_B.xlsx")
new.cluster.ids <- cluster_b_t$Cell
names(new.cluster.ids) <- cluster_b_t$ClusterID
seurat_clustered <- RenameIdents(seurat_clean, new.cluster.ids)
#Save
saveRDS(pbmc_clustered, file.path(Path_to_save,"seurat_clustered.rds"))
#Save T cells
t <- subset(pbmc_clustered, idents = "T Cells")
saveRDS(t, file.path(Path_to_save,"tc.rds"))
#Save B cells
b <- subset(pbmc_clustered, idents = "B Cells")
saveRDS(b, file.path(Path_to_save,"bc.rds"))
