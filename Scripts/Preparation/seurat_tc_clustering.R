library(tidyverse)
library(Seurat)
library(ProjecTILs)

#Load Seurat
seurat <- readRDS("Data/t_reclustered_cecllcycle_240919.rds")
DimPlot(seurat, group.by = "seurat_clusters", reduction = "umap.harmony", label = TRUE)

###Load references
ref_CD8 <- readRDS("Data/Ref/CD8T_human_ref_v1.rds")
ref_CD4 <-  readRDS("Data/Ref/CD4T_human_ref_v1.rds")

#Query CD8
querydata_cd8 <- ProjecTILs.classifier(query = seurat, ref = ref_CD8)
saveRDS(querydata_cd8, "Output/TC/Clustering/querydata_cd8.rds")
query_cd8_meta <- querydata_cd8@meta.data %>% select(c("functional.cluster", "functional.cluster.conf")) %>% drop_na()

#Query CD4
querydata_cd4 <- ProjecTILs.classifier(query = seurat, ref = ref_CD4)
saveRDS(querydata_cd4, "Output/TC/Clustering/querydata_cd4.rds")
query_cd4_meta <- querydata_cd4@meta.data %>% select(c("functional.cluster", "functional.cluster.conf")) %>% drop_na()


query_meta <- seurat@meta.data


##Assign clusters
new_meta <- query_meta %>% mutate(functional.cluster = NA, functional.cluster.conf = NA)
new_meta[rownames(query_cd4_meta),"functional.cluster"] <- query_cd4_meta$functional.cluster
new_meta[rownames(query_cd4_meta),"functional.cluster.conf"] <- query_cd4_meta$functional.cluster.conf
new_meta[rownames(query_cd8_meta),"functional.cluster"] <- query_cd8_meta$functional.cluster
new_meta[rownames(query_cd8_meta),"functional.cluster.conf"] <- query_cd8_meta$functional.cluster.conf
writexl::write_xlsx(new_meta, "Output/TC/Clustering/projectTIL_mapping.xlsx")

seurat.mapped <- seurat
seurat.mapped@meta.data <- new_meta
i <- 18
for(i in 0:20){
  seu <- subset(seurat.mapped, subset = seurat_clusters == i)
  t <- table(seu@meta.data$functional.cluster, useNA = "ifany")
  t_sorted <- t[order(t, decreasing = TRUE)]
  df <- data.frame(name = factor(names(t_sorted), levels = unique(names(t_sorted))), value = unname(t_sorted)) %>% arrange(desc(value.Freq))
  p <- ggplot(df, aes(x = name,y = value.Freq)) + geom_bar(stat = "identity") + ggpubr::theme_classic2() + 
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +ggtitle(i)
  ggsave(paste0("Output/TC/Clustering/", i, ".tiff"))
}

#TC1
marker_table <- readxl::read_excel("Output/TC/Clustering/Clusters.xlsx")
new.cluster.ids <- marker_table$TC1
names(new.cluster.ids) <- marker_table$Seurat
seurat_wo_b <- RenameIdents(seurat_wo_b, new.cluster.ids)
seurat_wo_b[["TC1"]] <- Idents(seurat_wo_b)
DimPlot(seurat_wo_b, reduction = "umap.harmony", label = TRUE, group.by = "TC1",pt.size = 0.5) + NoLegend()
Idents(seurat_wo_b) <- "seurat_clusters"

#TC2
new.cluster.ids <- marker_table$TC2
names(new.cluster.ids) <- marker_table$Seurat
seurat_wo_b <- RenameIdents(seurat_wo_b, new.cluster.ids)
seurat_wo_b[["TC2"]] <- Idents(seurat_wo_b)
DimPlot(seurat_wo_b, reduction = "umap.harmony", label = TRUE, group.by = "TC2",pt.size = 0.5) + NoLegend()
Idents(seurat_wo_b) <- "TC2"

saveRDS(seurat_wo_b, "Output/TC/tcells_clustered_projectTIL_241025.rds")
