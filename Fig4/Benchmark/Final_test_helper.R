load_mesmer_data <- function(data_folder, input_filenames, input_note) {
  data_slide <- function(slide_name, staining_condition) {
    data_slide_data <- read.csv(
      paste0(data_folder, slide_name), header = TRUE
    )
    data_slide_data <- mutate(data_slide_data, Staining_condition = staining_condition)
    return(data_slide_data)
  }
  
  # Check if input_filenames and input_note have the same length
  if (length(input_filenames) != length(input_note)) {
    stop("input_filenames and input_note must have the same length")
  }
  
  # Initialize an empty list to store the data frames
  data_list <- vector("list", length(input_filenames))
  
  # Loop over the input_filenames and input_note vectors
  for (i in seq_along(input_filenames)) {
    data_list[[i]] <- data_slide(input_filenames[i], input_note[i])
  }
  
  # Bind all data frames together
  data <- bind_rows(data_list)
  
  return(data)
}


normalize_data <- function (data) {
  marker_names <- data %>%
    select(5:ncol(data)) %>%
    select(-Staining_condition) %>%
    names()
  
  # Filter out the cells have 0 nuclear marker signal
  data <- data %>%
    filter('DAPI' > 0)
  
  # Check if "DAPI" column exists in the dataset
  if ("DAPI" %in% colnames(data)) {
    print("Column 'DAPI' found, applied extra normalization")
    ### Filter out cells with nuclear signal below Q1 - 1.5IQR, where Q1 is the first quantile and IQR is the interquartile range.
    data <- data %>% 
      group_by(Staining_condition) %>% 
      mutate(min = quantile(DAPI, 0.25) - 1.5 * IQR(DAPI)) %>% 
      filter(DAPI >= min) %>% 
      ungroup()
    df_norm <- data
    for (i in 1:length(unique(data$Staining_condition))){
      row_index <- which(data$Staining_condition == unique(data$Staining_condition)[i])
      df_norm[row_index, marker_names] <- data[row_index, marker_names]/median(data$DAPI[row_index])
    }
    str(df_norm)
    
    return(list(data=df_norm, marker_names=marker_names))
  } else {
    print("Column 'DAPI' not found in the dataset.")
    return(list(data=data, marker_names=marker_names))
  } 
}

# Function to plot density plots for each staining condition and marker
plot_density_plots2 <- function(data,
                                marker_names,
                                legend.position = "bottom",
                                legend.direction = "horizontal",
                                legend.justification = "center",
                                legend.rows = 2) {
  p <- data %>%
    select(Staining_condition, all_of(marker_names)) %>%
    pivot_longer(
      cols = -c(Staining_condition), names_to = "marker", values_to = "value"
    ) %>%
    mutate(
      marker = factor(
        marker,
        levels = marker_names
      )
    ) %>%
    ggplot(aes(x = value, fill = Staining_condition)) +
    geom_density(alpha = 0.5) +
    facet_wrap(~marker, ncol = 3, scales = "free") +
    theme_classic() +
    theme(
      strip.background = element_blank(),
      legend.position = legend.position,
      legend.justification = legend.justification,
      legend.direction = legend.direction
    ) +
    labs(x = "Signal", y = "Density", fill = "Staining Condition") +
    guides(
      fill = guide_legend(
        nrow = legend.rows, byrow = TRUE, title.position = "top", title.hjust = 0.5
      )
    )
  
  return(p)
}

perform_statistical_and_kruskal_wallis_tests <- function(data, marker_names) {
  ### Perform statistical tests
  df_long <- data %>%
    select(Staining_condition, all_of(marker_names)) %>%
    pivot_longer(cols = -Staining_condition, names_to = 'marker', values_to = 'value')
  
  # Perform Kruskal-Wallis test for each marker
  kruskal_results <- df_long %>%
    group_by(marker) %>%
    kruskal_test(value ~ Staining_condition) %>%
    adjust_pvalue(method = "BH") %>%
    add_significance()
  
  return(kruskal_results)
}


plot_heatmap2 <- function(data, out_folder, pairs, excluded_values) {
  data <- data %>% mutate(id = str_c("c", 1:nrow(.)))
  counts <- data %>%
    column_to_rownames("id") %>%
    select(5:(ncol(data)-3)) %>%
    t()
  group.by <- data$Staining_condition
  comb_2 <- combn(unique(data$Staining_condition), 2)
  res <- vector("list", ncol(comb_2))
  for (i in seq_along(res)) {
    res[[i]] <- wilcoxauc(counts, group.by, comb_2[, 1]) %>%
      mutate(ident.1 = comb_2[1, i], ident.2 = comb_2[2, i], )
  }
  wilcox_results <- res %>% bind_rows()
  # Export the wilcox_results to a CSV file
  write.csv(wilcox_results, paste0(out_folder, "wilcox_results.csv"), row.names = FALSE)
  
  #Prepare data for Cohen's d effect size test
  # Calculate mean of each marker for each staining condition
  cols <- names(data)[5:(ncol(data) - 3)]
  
  mean_df <- data %>%
    group_by(Staining_condition) %>%
    summarise(across(.cols = all_of(cols), .fns = \(x) mean(x, na.rm = TRUE)))
  # Calculate sd of each marker for each staining condition
  sd_df <- data %>%
    group_by(Staining_condition) %>%
    summarise(across(.cols = all_of(cols), .fns = \(x) sd(x, na.rm = TRUE)))
  
  # Calculate the number of cells for each staining condition
  n_df <- data %>%
    group_by(Staining_condition) %>%
    summarise(n = n()) %>%
    ungroup()
  
  # Combine mean, sd, and sample size data frames
  combined_df <- mean_df %>%
    rename_with(~ paste0(., "_mean"), -Staining_condition) %>%
    left_join(sd_df %>% rename_with(~ paste0(., "_sd"), -Staining_condition), by = "Staining_condition") %>%
    left_join(n_df, by = "Staining_condition")
  
  # Define Cohen's d calculation function
  calculate_cohens_d <- function(mean1, mean2, sd1, sd2, n1, n2) {
    pooled_sd <- sqrt(((n1 - 1) * sd1^2 + (n2 - 1) * sd2^2) / (n1 + n2 - 2))
    cohens_d <- (mean1 - mean2) / pooled_sd
    return(cohens_d)
  }
  
  # Define function to categorize effect size
  categorize_effect_size <- function(d) {
    if (d < 0) {
      return("")
    } else if (d >= 0 & d <= 0.2) {
      return("small")
    } else if (d > 0.2 & d < 0.8) {
      return("medium")
    } else if (d >= 0.8) {
      return("large")
    }
  }
  
  
  # Define function to calculate the standard error of Cohen's d
  calculate_se_cohens_d <- function(d, n1, n2) {
    se_d <- sqrt(((n1 + n2) / (n1 * n2)) + (d^2 / (2 * (n1 + n2))))
    return(se_d)
  }
  
  # Calculate Cohen's d for each marker and pair of staining conditions, including 95% CI
  cohens_d_results <- data.frame()
  
  for (pair in pairs) {
    condition1 <- pair[1]
    condition2 <- pair[2]
    
    data1 <- combined_df %>% filter(Staining_condition == condition1)
    data2 <- combined_df %>% filter(Staining_condition == condition2)
    
    for (marker in colnames(mean_df)[-1]) {
      mean1 <- as.numeric(data1[[paste0(marker, "_mean")]])
      mean2 <- as.numeric(data2[[paste0(marker, "_mean")]])
      sd1 <- as.numeric(data1[[paste0(marker, "_sd")]])
      sd2 <- as.numeric(data2[[paste0(marker, "_sd")]])
      n1 <- as.numeric(data1$n)
      n2 <- as.numeric(data2$n)
      
      cohens_d <- calculate_cohens_d(mean1, mean2, sd1, sd2, n1, n2)
      
      size_of_effect <- categorize_effect_size(cohens_d)
      
      se_d <- calculate_se_cohens_d(cohens_d, n1, n2)
      lower_ci <- cohens_d - 1.96 * se_d
      upper_ci <- cohens_d + 1.96 * se_d
      
      cohens_d_results <- rbind(cohens_d_results,
                                data.frame(Marker = marker,
                                           Condition1 = condition1,
                                           Condition2 = condition2,
                                           Cohens_d = cohens_d,
                                           Size_of_effect = size_of_effect,
                                           Lower_CI = lower_ci,
                                           Upper_CI = upper_ci)) %>%
        arrange(Marker)
    }
  }
  
  # View the Cohen's d results with 95% confidence intervals
  print(cohens_d_results)
  
  # Export the results to a CSV file
  write.csv(cohens_d_results, paste0(out_folder, "cohens_d_results.csv"), row.names = FALSE)
  
  # Filter rows where the Size_of_effect is "large"
  large_effect_results <- cohens_d_results %>%
    filter(Size_of_effect == "large") %>%
    arrange(Marker)
  
  # View the filtered results
  print(large_effect_results)
  
  # Write the filtered results to a new CSV file
  write.csv(large_effect_results, paste0(out_folder, "large_effect_results.csv"), row.names = FALSE)
  
  ####Calculate Coefficient of Variation (CV) and plot heatmap
  
  # Select column names
  cols <- names(df_trans)[6:(ncol(df_trans) - 2)]
  
  # Calculate mean of each marker for each staining condition
  cv_df_1 <- df_trans %>%
    group_by(Staining_condition) %>%
    summarise(across(all_of(cols), ~(sd(., na.rm = TRUE) / mean(., na.rm = TRUE))))
  
  #Replace values to exclude with NA
  for (condition in names(excluded_values)) {
    for (marker in excluded_values[[condition]]) {
      cv_df_1[mean_df$Staining_condition == condition, marker] <- NA
    }
  }
  
  #Calculate Z-scores, excluding NA values
  means <- cv_df_1 %>%
    summarise(across(-Staining_condition, mean, na.rm = TRUE))
  
  sds <- cv_df_1 %>%
    summarise(across(-Staining_condition, sd, na.rm = TRUE))
  
  z_scores <- cv_df_1 %>%
    mutate(across(-Staining_condition, ~ (.-means[[cur_column()]]) / sds[[cur_column()]]))
  
  #Plot the heatmap
  cv_z_scores_long <- z_scores %>%
    pivot_longer(cols = -Staining_condition, names_to = "Marker", values_to = "Z_score")
  
  
  cv_long <- cv_df_1 %>%
    mutate(Staining_condition = factor(Staining_condition, levels = c("Ab", "Both", "Lectin"))) %>%
    pivot_longer(cols = -Staining_condition, names_to = "Marker", values_to = "Z_score")
  
  
  
  
  selected_markers<- c("CD21", "CD138", "CD31", "FoxP3",
                    "Tox1.2", "Podoplanin", "PD1", "TIM3", "IRF4",
                    "HLA1", "CD45RA", "CD4", "CD11b", "CD68", "CD20", 
                    "CD30","CD3", "siglec15", "siglec9", "siglec7",
                    "galectin8", "MBL", "DCSIGN")
  
  #cv_long <- cv_long %>%  
    #filter(Marker %in% selected_markers) %>%
    #mutate(Marker = factor(Marker, levels = selected_markers))
  
  #mid_value = (max(cv_long$Z_score, na.rm = TRUE) + 
                 #min(cv_long$Z_score, na.rm = TRUE)) / 2
  
  
  cv_z_scores_long <- cv_z_scores_long %>%
    mutate(Staining_condition = factor(Staining_condition, levels = c("Ab", "Both", "Lectin"))) %>%
    filter(Marker %in% selected_markers) %>%
    mutate(Marker = factor(Marker, levels = selected_markers))

  mid_value = (max(cv_z_scores_long$Z_score, na.rm = TRUE) + 
             min(cv_z_scores_long$Z_score, na.rm = TRUE)) / 2

  
  heatmap <- ggplot(cv_z_scores_long, 
                    aes(x = Staining_condition, y = Marker, fill = Z_score)) +
    geom_tile(color = "black", lwd = 0.4) +
    scale_fill_distiller(palette = "PiYG", direction = -1) +
    #scale_fill_gradient2(
      #low = "#4f58ab",    # Blue
      #mid = "white",      # White
      #high = "#D94634",   # Red
     # midpoint = 0,
      #limits = c(-1, 1),v_v_
      #oob = scales::squish) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Staining Condition", y = "Marker", fill = "Z-score")
  
  
  #heatmap <- ggplot(cv_long, aes(x = Staining_condition, y = Marker, fill = Z_score)) +
    #geom_tile(color = "black", lwd = 0.4) +
    #scale_fill_gradient2(
      #low = "#4f58ab",    # Blue
      #mid = "white",      # White
      #high = "#D94634",   # Red
      #midpoint = 0, # Midpoint set at 0.4 (middle of the range 0 to 0.8)
      #limits = c(-2,2)) +
    #theme_minimal() +
    #theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    #labs(x = "Staining Condition", y = "Marker", fill = "Score")

  
  ggsave(
    filename = paste0(out_folder, "Heatmap of arcsinh transform normalised data CV.svg"), 
    width = 10, 
    height = 8
  )
  
  cv_rank <- cv_df_1 %>%
    mutate(across(-Staining_condition, ~ rank(., ties.method = "min")))
  total_rank <- cv_rank %>%
    group_by(Staining_condition) %>%
    summarise(total_rank = sum(c_across(everything()), na.rm = TRUE))
  
  write.csv(cv_df_1, paste0(out_folder, "cv.csv"))
  write.csv(cv_rank, paste0(out_folder, "cv_rank.csv"))
  write.csv(total_rank, paste0(out_folder, "cv_total_rank.csv"))
  
  # Mean heatmap
  mean_df_1 <- df_trans %>%
    group_by(Staining_condition) %>%
    summarise(across(.cols = all_of(cols), .fns = \(x) mean(x, na.rm = TRUE)))
  
  #Replace values to exclude with NA
  for (condition in names(excluded_values)) {
    for (marker in excluded_values[[condition]]) {
      mean_df_1[mean_df$Staining_condition == condition, marker] <- NA
    }
  }
  
  #Do not need this section if only for plotting Mean expression?
  mean_means <- mean_df_1 %>%
    summarise(across(-Staining_condition, mean, na.rm = TRUE))
  
  mean_sds <- mean_df_1 %>%
    summarise(across(-Staining_condition, sd, na.rm = TRUE))
  
  mean_z_scores <- mean_df_1 %>%
    mutate(across(-Staining_condition, ~ (.-mean_means[[cur_column()]]) / mean_sds[[cur_column()]]))
  
  z_scores_long <- mean_z_scores %>%
    pivot_longer(cols = -Staining_condition, names_to = "Marker", values_to = "Z_score")
  
  #Plot the heatmap
  mean_long <- mean_df_1 %>%
    mutate(Staining_condition = factor(Staining_condition, levels = c("Ab", "Both", "Lectin"))) %>%
    pivot_longer(cols = -Staining_condition, names_to = "Marker", values_to = "Z_score")
  
  mean_long <- mean_long %>%
    filter(Marker %in% selected_markers) %>%
    mutate(Marker = factor(Marker, levels = selected_markers))
  
  #heatmap2 <- ggplot(mean_long, aes(x = Staining_condition, y = Marker, fill = Z_score)) +
  #  geom_tile(color = "black", lwd = 0.4) +
  #  scale_fill_distiller(palette = 'RdBu', direction = -1) +
  #  theme_minimal() +
  #  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  #  labs(x = "Staining Condition", y = "Marker", fill = "Score")
  #mid_value = (max(mean_long$Z_score) + min(mean_long$Z_score)) / 2
  
  ## Note: manually set color max scale to 0.5
  max_value = 0.5
  mid_value = max_value/2
  
  heatmap2 <- ggplot(mean_long, aes(x = Staining_condition, y = Marker, fill = Z_score)) +
    geom_tile(color = "black", lwd = 0.4) +
    scale_fill_distiller(palette = "RdBu", direction = -1) +
    #scale_fill_gradient2(
      #low = "lightblue",  # Blue
      #mid = "white",     # White
      #high = "red",        # Red
      #oob = scales::squish, 
      #midpoint = mid_value,
     # limits = c(0, max_value))+ # Set the scale range) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(x = "Staining Condition", y = "Marker", fill = "Expression")
  
  #heatmap2 <- ggplot(mean_long, aes(x = Staining_condition, y = Marker, fill = Z_score)) +
    #geom_tile(color = "black", lwd = 0.4) +
    #scale_fill_gradient(
      #low = "white",       # Low color (white)
      #high = "red",        # High color (red)
      #oob = scales::squish, 
      #limits = c(0, max_value) # Set the scale range
    #) +
    #theme_minimal() +
    #theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    #labs(x = "Staining Condition", y = "Marker", fill = "Expression")
  
  
  heatmap2
  #Save the plot as svg
  ggsave(filename = paste0(out_folder, "Heatmap of arcsinh transform normalised data.svg") , width = 10, height = 8)
  
  return(heatmap)
}


