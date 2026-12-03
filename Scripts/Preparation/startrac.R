library(Startrac)
library(tidyverse)
library(data.table)
library(plyr)



####Get data
sce <- readRDS("Output/scRepertoire/sce_w_umap_251106.rds")
#get cluster information
celltype_d <- sce@colData@listData[["celltype_d"]]
#Create startrac input
in.dat <- data.frame(
  Cell_Name = sce@colData@rownames,
  clone.id = sce@colData@listData[["CTaa"]],
  patient = sce@colData@listData[["Patient"]],
  loc = sce@colData@listData[["Tissue"]],
  majorCluster = celltype_d
)
#Run startrac
out <- Startrac.run(in.dat, proj="AnaB", verbose=F)
#Save
saveRDS(out, "Output/startrac/startrac_out_AnaB_251106.rds")
