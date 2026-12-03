library(tidyverse)
library(liana)
library(Seurat)

##Load seurat
testdata <- readRDS("Data/seurat_total_comm_251023.rds")

##Choose cluster information
Idents(testdata) <- "celltype_comm_d_TC2"

#Run liana
liana_test <- liana_wrap(testdata)

#Create aggregate
liana_test <- liana_test %>%
  liana_aggregate()
#Save
saveRDS(liana_test, "liana_test_totalcomm251023_251023.rds")



