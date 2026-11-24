library(dplyr)
library(tidyverse)
library(matrixStats)
library(ggcorrplot)
library(ggpubr)
library(tidyr)
library(rstatix)
library(readr)
library(presto)
library(svglite)

source("/mnt/nfs/home/stephanieyiu/glycoscope/src/benchmarkCV/Final_test_helper.R")


data_type <- "MESMER"

data_folder <- "/mnt/nfs/home/stephanieyiu/glycoscope/020725_benchmarkCV/dataScaleSize/T2_clean/"
out_folder <- "/mnt/nfs/home/stephanieyiu/glycoscope/020725_benchmarkCV/CV_output/T2_clean/"
input_filenames <- c("clean_T2_Ab_dataScaleSize.csv", "clean_T2_both_dataScaleSize.csv", "clean_T2_lectin_dataScaleSize.csv")
input_note <- c("Ab", "Both","Lectin")
pairs <- list(
  c("Ab", "Both"),
  c("Ab", "Lectin"),
  c("Both", "Lectin")
)
excluded_values <- list(
  'Ab' = c("HLADR","Pax5","CD11c"),  
  'Both' = c("HLADR","Pax5","CD11c"),
  'Lectin' = c("HLADR","Pax5","CD11c")
)

dir.create(out_folder, showWarnings = F)
### Use MESMER data
data <- load_mesmer_data(data_folder, input_filenames, input_note)


marker_names <- data %>%
  select(5:ncol(data)) %>%
  select(-Staining_condition) %>%
  names()

result = normalize_data(data)
df_norm <- result$data
marker_names <- result$marker_names

### Arcsinh (Inverse hyperbolic Sine) Transformation
df_arcsinh <- df_norm %>% 
  mutate(across(all_of(marker_names), ~asinh(.x/0.001)))

#Universal percentile normalization 
df_trans <- df_arcsinh

rng <- colQuantiles(as.matrix(df_arcsinh[,marker_names]), probs = c(0.001, 0.999))

expr <- t((t(as.matrix(df_arcsinh[,marker_names]))-rng[,1]) / (rng[,2]-rng[,1]))

expr[expr < 0] <- 0

expr[expr > 1] <- 1

df_trans[, marker_names] <- expr


### Plot density plots for each staining condition and marker
p <- plot_density_plots2(df_trans, marker_names)

ggsave(
  p, 
  filename = 
    paste0(out_folder, "Arcsinh transformed Hoechst normalised density plots (", data_type,").svg"), width = 8, height = 11
)

### Perform statistical and Kruskal-Wallis tests
kruskal_results <- perform_statistical_and_kruskal_wallis_tests(df_trans, marker_names)

# Save Kruskal-Wallis p-values to CSV
write_csv(kruskal_results, paste0(out_folder, "kruskal_pvals.csv"))


# plot heatmap
heatmap2 <- plot_heatmap2(data = df_trans, out_folder = out_folder, pairs = pairs, excluded_values = excluded_values)

#Save the plot as svg
ggsave(
  heatmap2, 
  filename = 
    paste0(out_folder, "Arcsinh transformed Hoechst normalised heatmap (", data_type,").svg"), width = 8, height = 11
)



