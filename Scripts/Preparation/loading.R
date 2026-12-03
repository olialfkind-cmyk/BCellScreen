library(tidyverse)
library(Seurat)


#Read counts
data <- Read10X(data.dir = path_to_mtx)
saveRDS(data, file.path(Path_to_save, "counts_240918.rds"))
#Create Meta
metadata <- data.frame(ID = colnames(data)) %>% mutate(
  Patient = substr(ID, start = 1, stop = 6),
  Tissue = if_else(substr(ID, start = 7, stop = 7) == "T", "Tumor", "Lung")
) %>% column_to_rownames(var = "ID")
saveRDS(metadata, file.path(Path_to_save, "meta_240918.rds"))
#Create Seuratv5
seurat <- CreateSeuratObject(counts = data, assay = "RNA", meta.data = metadata, project = "scRNAseq_Ana", min.cells = 3, min.features = 200)
saveRDS(seurat, file.path(Path_to_save, "seurat_240918.rds"))

#Calculate mitochondrial percentage
seurat[["percent.mt"]] <- PercentageFeatureSet(seurat, pattern = "^MT-")

#subset cells
seurat_sub <- subset(seurat, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & percent.mt < 5)
saveRDS(seurat_sub, file.path(Path_to_save, "seurat_afterQC_240918.rds"))

#Regress out mitochondrial content
seurat_mit <- SCTransform(seurat_sub, vars.to.regress = "percent.mt", verbose = FALSE)
saveRDS(seurat_mit, file.path(Path_to_save, "seurat_afterSCT_240918.rds"))
#Cell cycle scoring
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
seurat_cellcycle <- CellCycleScoring(seurat_mit, s.features = s.genes, g2m.features = g2m.genes, set.ident = TRUE)
saveRDS(seurat_cellcycle, file.path(Path_to_save, "seurat_wCellCycle_240918.rds"))

