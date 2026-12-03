library(tidyverse)
library(ggprism)
library(rstatix)
library(ggrepel)
library(ggpubr)



# ------------------------------------------------------------------------------
# Figure 6A: Boxplots with pairwise t-tests for GC subsets vs ASC
# ------------------------------------------------------------------------------
# Input: CSV with columns CD55, celltype, etc.
test <- read.csv("Output/Blueprint/blueprint_CD55_by_patient_by_new_celltype2_cancer.csv")

#Define cell levels
my_levels <- c("Naive", "Interferon", "Stressed", "MT1X+", "ACB", "Bm", "AtM", "PreGC", "DZ-GCB", "LZ-GCB", "Cycling-GCB",  "ASC")
test$celltype <- factor(x = test$celltype, levels = (my_levels))
#Subset
gc_pc <- test %>% filter(celltype %in% c("DZ-GCB", "LZ-GCB", "Cycling-GCB", "ASC")) %>% select(CD55, celltype) %>% mutate(celltype = factor(celltype))


# Pairwise t-tests across groups; add x/y positions for annotation
pairwise.test <- gc_pc %>%
  t_test(CD55 ~ celltype, p.adjust.method = "BH") %>%
  add_xy_position(x = "celltype")
pairwise.test <- gc_pc %>% t_test(CD55~celltype) %>% add_xy_position()
# Lift the annotation lines slightly to avoid overlap (length matches number of comparisons)
pairwise.test$y.position <- pairwise.test$y.position + c(0, 0.15, 0.3, 0.50, 0.65, 0.9)

# Boxplot (filled by group, greyscale for neutral palette)
p6a <- ggplot(gc_pc, aes(x = celltype, y = CD55)) +
  geom_boxplot(aes(fill = celltype), colour = "black") +
  ggprism::theme_prism() +
  theme(legend.position = "none") +
  scale_fill_grey(start = 0.3, end = 0.8) +
  coord_cartesian(ylim = c(0, 4)) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

# Add adjusted p-values; remove brackets for clean labels
p6a <- p6a +
  add_pvalue(pairwise.test, label = "p = {p.adj}", remove.bracket = TRUE)

ggsave(
  filename = "Output/Figures/Figure6/figure6a.svg",
  plot = p6a, width = 5, height = 8, units = "in"
)



# ------------------------------------------------------------------------------
# Figure 6B: Pearson correlation between CD55 and mutation frequency (GC-only)
# ------------------------------------------------------------------------------
# Input: Excel with columns CD55, mu_freq (percent), per patient
data <- readxl::read_excel("Output/Blueprint/blueprint_cancer_CD55_mufreq_bypatient_onlyGC(1).xlsx")

# Scatter with regression line + 95% CI; Pearson correlation
p6b <- ggscatter(
  data, x = "CD55", y = "mu_freq",
  add = "reg.line",
  conf.int = TRUE,
  add.params = list(color = "black", fill = "lightgray")
) +
  stat_cor(method = "pearson") +
  ggprism::theme_prism() +
  ylab("Mutation frequency [%]") +
  xlab("CD55 expression")

ggsave(
  filename = "Output/Figures/Figure6/figure6b.svg",
  plot = p6b, width = 7, height = 5, units = "in"
)

# ------------------------------------------------------------------------------
# Figure 6C: decoupleR TF activity “volcano” with highlighted CD55 TFs
# ------------------------------------------------------------------------------
cd55_tfs <- readRDS("Output/decoupleR/cd55_tf_list.rds")

collectri <- readRDS("Output/decoupleR/collectri_CD55lowvshi_281025.rds") %>%
  mutate(CD55_TF = if_else(source %in% cd55_tfs, "Yes", "No"))

# Significance selection for labeling (custom thresholds + explicit BCL6)
sig_collectri <- collectri %>%
  filter(p_value < 0.05 | source == "BCL6") %>%
  filter(score < -7.2 | score > 6.86 | source == "BCL6")

# Plot: x = activity score, y = -log10(p)
p6c <- ggplot(collectri, aes(x = score, y = -log10(p_value))) +
  geom_point() +
  ggprism::theme_prism() +
  # Emphasize CD55 TFs
  geom_point(data = collectri %>% filter(source %in% cd55_tfs),
             shape = 21, size = 5, fill = "firebrick") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(5, -5), linetype = "dashed") +
  geom_label_repel(
    data = sig_collectri,
    aes(label = source),
    force = 2,
    nudge_y = 1
  ) +
  xlim(-12, 12) +
  annotate("text", x = 10, y = 27,
           label = "High activity \n in CD55 low", color = "firebrick", fontface = 2) +
  annotate("text", x = -10, y = 27,
           label = "Low activity \n in CD55 low", color = "skyblue", fontface = 2)

ggsave(
  filename = "Output/Figures/Figure6/figure6c.svg",
  plot = p6c, width = 5, height = 5, units = "in"
)

# ------------------------------------------------------------------------------
# Figure 6D: PROGENy pathway activity bar plot (significant pathways)
# ------------------------------------------------------------------------------
progeny_data <- readRDS("Output/decoupleR/progeny_CD55lowvshi_281025.rds")

# colors
colors <- rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")[c(2, 10)])

p6d <- ggplot(
  progeny_data %>% filter(p_value < 0.05),
  aes(x = reorder(source, score), y = score)
) +
  geom_bar(aes(fill = score), color = "black", stat = "identity") +
  scale_fill_gradient2(low = colors[1], mid = "whitesmoke", high = colors[2], midpoint = 0) +
  ggprism::theme_prism() +
  theme(
    axis.title = element_text(face = "bold", size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    axis.text.y = element_text(size = 10, face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  annotate("text", x = 7.5, y = -5,
           label = "High activity \n in CD55 low", color = "firebrick", fontface = 2) +
  annotate("text", x = 1.5, y = 5,
           label = "Low activity \n in CD55 low", color = "skyblue", fontface = 2) +
  xlab("Pathways")

ggsave(
  filename = "Output/Figures/Figure6/figure6d.svg",
  plot = p6d, width = 7, height = 5, units = "in"
)


# ------------------------------------------------------------------------------
# Figure 6E–F: Line plots across B cell states (median per celltype)
# ------------------------------------------------------------------------------
# Input: wide matrix with sample-level TF activities (collectri)
sample_acts_collectri_mat <- readRDS("Output/decoupleR/blueprint_bypatient_bycelltype_cancer_collectri_wider_df.rds")


# Join TF activities with the 'test' table and scale selected columns
# scale() returns a matrix; coerce to numeric per column to avoid list-columns
test_tf <- left_join(
  test,
  sample_acts_collectri_mat,
  by = join_by(ID == condition)
) %>%
  mutate(
    across(c("Act_FOXO3", "Act_MYC", "CD55", "BCL6", "Act_BCL6"),
           ~ as.numeric(scale(.x)))
  )

# Median per celltype (robust summary across patients)
test_collectri_plot <- test_tf %>%
  group_by(celltype) %>%
  summarise(
    CD55 = median(CD55, na.rm = TRUE),
    FOXO3 = median(Act_FOXO3, na.rm = TRUE),
    MYC = median(Act_MYC, na.rm = TRUE),
    BCL6 = median(BCL6, na.rm = TRUE),
    Act_BCL6 = median(Act_BCL6, na.rm = TRUE),
    .groups = "drop"
  )

# Filter out non-primary states for clearer trajectories
plot_states <- test_collectri_plot %>%
  filter(!(celltype %in% c("Interferon", "Stressed", "MT1X+", "PreGC")))


 # 6E: CD55 vs MYC/FOXO3 activities
p6e <- ggplot(plot_states, aes(celltype, group = 1)) +
  geom_line(aes(y = CD55, color = "CD55"), size = 2) +
  geom_line(aes(y = MYC, color = "MYC Activity"), size = 2) +
  geom_line(aes(y = FOXO3, color = "FOXO3 Activity"), size = 2) +
  ggprism::theme_prism() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  ylab("Scaled Expression/Activity") +
  geom_vline(xintercept = 1:8, linetype = "dotted", alpha = 0.3) +
  scale_color_manual(values = c(
    "CD55" = "#333333",
    "MYC Activity" = "#619cff",
    "FOXO3 Activity" = "#00BA38"
  ))

ggsave(
  filename = "Output/Figures/Figure6/figure6e.svg",
  plot = p6e, width = 7, height = 5, units = "in"
)


# 6F: CD55 vs BCL6 activity and expression
p6f <- ggplot(plot_states, aes(celltype, group = 1)) +
  geom_line(aes(y = CD55, color = "CD55"), size = 2) +
  geom_line(aes(y = Act_BCL6, color = "BCL6 Activity"), size = 2) +
  geom_line(aes(y = BCL6, color = "BCL6 Expression"), size = 2) +
  ggprism::theme_prism() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  ylab("Scaled Expression/Activity") +
  geom_vline(xintercept = 1:8, linetype = "dotted", alpha = 0.3) +
  scale_color_manual(values = c(
    "CD55" = "#333333",
    "BCL6 Activity" = "#619cff",
    "BCL6 Expression" = "#F8766d"
  ))

ggsave(
  filename = "Output/Figures/Figure6/figure6f.svg",
  plot = p6f, width = 7, height = 5, units = "in"
)

