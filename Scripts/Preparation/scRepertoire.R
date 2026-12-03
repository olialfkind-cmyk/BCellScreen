library(tidyverse)
library(scRepertoire)
library(SingleCellExperiment)

#Get list of files
bcr_list <- list.files("Data/Dandelion/")
#Assign labels
labels <- c("GrazP1Lung", "GrazP1Tumor", "GrazP2Lung", "GrazP2Tumor", "GrazP3Lung", "GrazP3Tumor")
#Make List
contig.list <- loadContigs(input = "Data/Dandelion/", 
                           format = "Dandelion")
#Create scRepertoire object                           
combined <- combineBCR(contig.list, samples = labels)
#Fix labels to combine later with seurat object
for(i in names(combined)){print(i)
  combined[[i]]$barcode <- sapply(combined[[i]]$barcode, function(x) {
    all <- str_split(x, "_")[[1]]
    patient <- all[1]
    bar <- all[2]
    suffix <- "-1"
    return(paste0(patient, "_", bar, suffix))})
}
saveRDS(combined, "Output/scRepertoire/combined_bcr_251106.rds")

#Load Seurat
seurat <- readRDS("Data/seurat_b_clustered_abcd_251023.rds")
#Seurat to SCE
sce <- Seurat::as.SingleCellExperiment(seurat)
#create SCE with clonal information
sce <- combineExpression(combined, 
                         sce, 
                         cloneCall="gene", 
                         group.by = "sample", 
                         proportion = TRUE)
#Add UMAP information
reducedDim(sce, "UMAP", withDimnames=TRUE) <- seurat[['umap.harmony']]@cell.embeddings
#Save
saveRDS(sce, "Output/scRepertoire/sce_w_umap_251106.rds")
