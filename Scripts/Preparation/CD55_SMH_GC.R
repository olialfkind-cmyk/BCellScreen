
# ------------------------------------------------------------------------------
# Purpose:
# - Subset B cell cancer data to GC subsets
# - Compute per-patient average CD55 expression and mutation frequency (mu_freq)
# - Join and export as an Excel table for downstream analyses/figures
# ------------------------------------------------------------------------------

library(tidyverse)
library(Seurat)
library(openxlsx)  # for Excel export

# ------------------------------------------------------------------------------
# Load data
# ------------------------------------------------------------------------------
cancer <- readRDS("~/Projects/BcellBlueprint/Data/BCR_data/blueprint_cancer.rds")

# ------------------------------------------------------------------------------
# Subset to germinal center (GC) subsets
# ------------------------------------------------------------------------------
# Set identities to cell type to enable easy subsetting by label
Idents(cancer) <- "celltype"

# Define GC subset labels (adapt names to match your object’s celltype values)
gc_labels <- c("B.11.SUGCT+DZ_GCB", "B.12.LMO2+LZ_GCB", "B.13.Cycling_GCB")

# Subset the Seurat object to GC subsets only
cancer_gc <- subset(cancer, idents = gc_labels)

# ------------------------------------------------------------------------------
# Per-patient averages for CD55 and mu_freq using Seurat::DotPlot data
# ------------------------------------------------------------------------------
#


# CD55 per patient
cd55 <- DotPlot(cancer_gc, features = c("CD55"), group.by = "patient")$data %>%
  select(id, features.plot, avg.exp) %>%
  pivot_wider(names_from = features.plot, values_from = avg.exp) %>%
  rename(patient = id)

# mu_freq per patient 
mu_freq <- DotPlot(cancer_gc, features = c("mu_freq"), group.by = "patient")$data %>%
  select(id, features.plot, avg.exp) %>%
  pivot_wider(names_from = features.plot, values_from = avg.exp) %>%
  rename(patient = id)

# ------------------------------------------------------------------------------
# Combine and export
# ------------------------------------------------------------------------------
combined <- inner_join(cd55, mu_freq, by = "patient") %>%
  relocate(patient, CD55, mu_freq)

# Write to Excel
openxlsx::write.xlsx(combined, "blueprint_cancer_CD55_mufreq_bypatient_onlyGC.xlsx")
