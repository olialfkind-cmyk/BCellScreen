library(Seurat)
library(tidyverse)


#Load object
seurat <- readRDS(file.path(Path_to_load, "seurat_wCellCycle_240918.rds"))
#Run PCA
seurat <- RunPCA(seurat, verbose = FALSE)
#Run UMAP
seurat <- RunUMAP(seurat, dims = 1:30, verbose = FALSE)
#Save
saveRDS(pbmc, file.path(Path_to_save, "seurat_wCellCycle_wUMAP_preIntegration_240918.rds"))


#Split by patient for batch correction
seurat[["RNA"]] <- split(seurat[["RNA"]], f = seurat$Patient)
#Save
saveRDS(seurat, file.path(Path_to_save, "seurat_wCellCycle_wUMAP_preIntegration_splitted_240918.rds"))

#Batch correction with harmony
obj <- seurat

options(future.globals.maxSize = 3e+09)
obj <- SCTransform(obj, vars.to.regress = "percent.mt")
obj <- RunPCA(obj, npcs = 30, verbose = F)
obj <- IntegrateLayers(
  object = obj,
  method = HarmonyIntegration,
  normalization.method = "SCT",
  verbose = T
)

obj <- FindNeighbors(obj, dims = 1:30, reduction = "harmony")
obj <- FindClusters(obj, resolution = 2)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:30, reduction.name = "umap.harmony")
#Save after batch correction
saveRDS(obj, file.path(Path_to_save, "seurat_wCellCycle_wUMAP_postIntegration_splitted_240918.rds"))

#Join dataset
obj_joined <- JoinLayers(obj,  assay = 'SCT')
#Save
saveRDS(obj_joined, file.path(Path_to_save, "seurat_wCellCycle_wUMAP_postIntegration_joined_240918.rds"))
