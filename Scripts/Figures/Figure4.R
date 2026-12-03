library(tidyverse)   
library(readxl)          
library(pheatmap)   
library(PCAtools)   
library(viridis)     
library(ggprism)     

# ------------------------------------------------------------------------------
# Figure 4A: Marker MFIs across PBMC, Lung, Tumor (log-transformed heatmap)
# ------------------------------------------------------------------------------

#MFIs from flow cytometry data
hits <- readxl::read_xlsx("Data/SCreen/Heatmap_Excel.xlsx")

hits_mfi <- hits %>%
  filter(Validation == "TRUE") %>%                    # keep validated markers only
  select(Marker, PBMC_MFI, Lung_MFI, Tumor_MFI) %>%
  mutate(Ratio = Tumor_MFI / Lung_MFI)               # used to rank markers (Tumor-biased)

# Order by Tumor/Lung ratio, then keep unique markers and set rownames
data <- hits_mfi %>%
  drop_na() %>%
  arrange(desc(Ratio)) %>%
  select(-Ratio) %>%
  distinct(Marker, .keep_all = TRUE) %>%
  remove_rownames() %>%
  column_to_rownames(var = "Marker")


# Log-transform MFIs; rename columns to concise labels
df_log <- as.data.frame(apply(data, 2, function(x) log(x + 1)))
colnames(df_log) <- c("PBMC", "Lung", "Tumor")

# Heatmap: samples (PBMC/Lung/Tumor) on rows, markers on columns (no clustering)
hm4a <- pheatmap(
  t(df_log),
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  border_color = "black",
  color = viridis::viridis(10)
)

ggsave(
  filename = "Output/Figures/Figure4/figure4a.svg",
  width = 5, height = 1.7, units = "in",
  plot = hm4a$gt
)



# ------------------------------------------------------------------------------
# Figure 4B: Heatmap of PBMCs vs Tissue (patient-wise medians for tissue)
# ------------------------------------------------------------------------------
# Comparison between blood and tissue (median of all tissues)
table_blood <- table_flow_validation_MFI %>% filter(Tissue == "PBMCs")

table_tissue <- table_flow_validation_MFI %>%
  filter(Tissue != "PBMCs") %>%
  group_by(Patient) %>%
  summarise(across(where(is.numeric), ~ median(.x, na.rm = TRUE))) %>%
  mutate(Tissue = "Tissue")

table_blood_tissue <- rbind(table_blood %>% select(-ID), table_tissue) %>%
  mutate(ID = paste0(Patient, "_", Tissue))

table_blood_tissue$Tissue <- factor(table_blood_tissue$Tissue, levels = c("PBMCs", "Tissue"))


# Assemble matrix for heatmap (markers in rows, samples in columns), plus annotation
rowdata <- table_blood_tissue %>%
  arrange(Tissue, Patient) %>%
  select(-Patient, -Tissue) %>%
  column_to_rownames(var = "ID") %>%
  as.matrix() %>%
  t()

coldata <- table_blood_tissue %>%
  column_to_rownames(var = "ID") %>%
  select(Tissue)

# Annotation colors: PBMCs vs Tissue
mycolors <- c("PBMCs" = "#F89078", "Tissue" = "#C0369D")
ann_colors <- list(Tissue = mycolors)

# Heatmap with row scaling (z-scored per marker), columns ordered by Tissue then Patient
hm4b <- pheatmap(
  rowdata,
  scale = "row",
  annotation_col = coldata,
  cluster_cols = FALSE,
  color = hcl.colors(10, palette = "viridis"),
  border_color = "black",
  annotation_colors = ann_colors
)

ggsave(
  filename = "Output/Figures/Figure4/figure4b.svg",
  width = 5, height = 5, units = "in",
  plot = hm4c$gt
)

# ------------------------------------------------------------------------------
# Figure 4C: Heatmap of Lung vs Tumor (per-sample; excluding PBMCs and Adjacent)
# ------------------------------------------------------------------------------
table_6 <- table_flow_validation_MFI %>%
  filter(Tissue != "PBMCs" & Tissue != "Adjacent")

# Order factor levels for consistent annotation coloring
table_6$Tissue <- factor(table_6$Tissue, levels = c("Lung", "Tumor"))

# Assemble matrix and annotation as above
rowdata <- table_6 %>%
  arrange(Tissue, Patient) %>%
  select(-Patient, -Tissue) %>%
  column_to_rownames(var = "ID") %>%
  as.matrix() %>%
  t()

coldata <- table_6 %>%
  column_to_rownames(var = "ID") %>%
  select(Tissue)

# Annotation colors: named for clarity; names must match factor levels in coldata$Tissue
mycolors <- c("Tumor" = "#782B9D", "Lung" = "#ED5983")
ann_colors <- list(Tissue = mycolors)


hm4c <- pheatmap(
  rowdata,
  scale = "row",
  annotation_col = coldata,
  cluster_cols = FALSE,
  annotation_colors = ann_colors,
  color = hcl.colors(10, palette = "viridis"),
  border_color = "black"
)

ggsave(
  filename = "Output/Figures/Figure4/figure4c.svg",
  width = 5, height = 5, units = "in",
  plot = hm4d$gt
)

