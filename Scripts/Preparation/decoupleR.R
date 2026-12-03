
library(tidyverse)
library(decoupleR)
library(OmnipathR)

#Get Differential expresion analysis data and calculate t-value
data <- readRDS("Data/blueprint/gcCd55hivslow.rds") %>% filter(p_val > 0) %>% mutate(t = -log10(p_val) * sign(avg_log2FC)) %>%
  column_to_rownames(var = "GENE")

#Get Collectri data
net <- readRDS("Data/deCoupleR/Collectri_25101_human.rds")
#Run decoupleR based on t-value
contrast_acts <- decoupleR::run_ulm(mat = data[, 't', drop = FALSE], 
                                    net = net, 
                                    .source = 'source', 
                                    .target = 'target',
                                    .mor='mor', 
                                    minsize = 5) 
#Save output
saveRDS(contrast_acts, "Output/decoupleR/collectri_CD55lowvshi_281025.rds")



#####Progeny
#get Progeny data
net <- readRDS("progeny_251008_human.rds")
#Run decoupleR based on t-value
contrast_acts <- decoupleR::run_mlm(mat  =data[, 't', drop = FALSE], 
                                    net = net, 
                                    .source = 'source', 
                                    .target = 'target',
                                    .mor = 'weight', 
                                    minsize = 5)
#Save output
saveRDS(contrast_acts %>% mutate(score = -score), "Output/decoupleR/progeny_CD55lowvshi_281025.rds")
