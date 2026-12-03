library(Seurat)
library(tidyverse)


#Get b cell seurat
b <- readRDS(file.path(Path_to_load,"bc.rds"))
#Cluster and calculate UMAP
obj <- FindNeighbors(b, dims = 1:30, reduction = "harmony")
obj <- FindClusters(obj, resolution = 2)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
saveRDS(obj, file.path(Path_to_save,"b_reclustered_240919.rds"))


###Calculate Cycling
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
obj_cellcycle <- CellCycleScoring(obj, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
saveRDS(obj_cellcycle, file.path(Path_to_save,"b_reclustered_cecllcycle_240919.rds"))


Idents(obj_cellcycle) <- "seurat_clusters"

#Assign clusters

#celltype A
new.cluster.ids <- marker_table$celltype_A
names(new.cluster.ids) <- marker_table$cluster
b_clustered <- RenameIdents(obj_cellcycle, new.cluster.ids)
b_clustered[["celltype_a"]] <- Idents(b_clustered)
DimPlot(b_clustered, reduction = "umap.harmony", label = TRUE, group.by = "celltype_a",pt.size = 0.5) + NoLegend()
Idents(b_clustered) <- "seurat_clusters"

####celltype B
new.cluster.ids <- marker_table$celltype_B
names(new.cluster.ids) <- marker_table$cluster
new.cluster.ids
b_clustered <- RenameIdents(b_clustered, new.cluster.ids)
b_clustered[["celltype_b"]] <- Idents(b_clustered)
DimPlot(b_clustered, reduction = "umap.harmony", label = TRUE, group.by = "celltype_b",pt.size = 0.5) + NoLegend()
Idents(b_clustered) <- "seurat_clusters"

####celltype C
new.cluster.ids <- marker_table$celltype_c
names(new.cluster.ids) <- marker_table$cluster
new.cluster.ids
b_clustered <- RenameIdents(b_clustered, new.cluster.ids)
b_clustered[["celltype_c"]] <- Idents(b_clustered)
DimPlot(b_clustered, reduction = "umap.harmony", label = TRUE, group.by = "celltype_c",pt.size = 0.5) + NoLegend()
Idents(b_clustered) <- "seurat_clusters"


#save
saveRDS(b_clustered, file.path(Path_to_save,"seurat_b_clustered_abc_241909.rds"))
