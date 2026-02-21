### METABOLITE ANALYSIS ###

# load master dataframe and then create subdataframes
	# 1) entire df --> master.df
	# 2) only baseline patients --> baseline.df
	# 3) only baseline patients, but uses middle time point for longitudinal
		# studies --> altbase.df
			# will pick a complete case to include only
	# 4) only longitudinal studies --> long.df
	# 5) only complete cases, ie. patients with both at least one metabolite value and with 
		# microbiome metrics --> complete.df

# argument added exclude_author = XXX, to choose a study to exclude (ie kordy)

process_master_dataframe <- function(file_path, exclude_author = NULL) {
  # 1. Read CSV into master.df
  master.df <- read.csv(file_path, stringsAsFactors = FALSE)
  
  # Exclude the specified author (if provided)
  if (!is.null(exclude_author)) {
    master.df <- subset(master.df, author != exclude_author)
  }
  
  assign("master.df", master.df, envir = .GlobalEnv)
  
  # 2. Create baseline.df: exclude intervention == "follow-up"
  baseline.df <- subset(master.df, intervention != "follow-up")
  assign("baseline.df", baseline.df, envir = .GlobalEnv)
  
  # 3. Create altbase.df: mixed (non-longitudinal + middle sample from longitudinal with complete cases)
  altbase.list <- list()
  
  for (auth in unique(master.df$author)) {
    study.df <- subset(master.df, author == auth)
    
    # If long_subject or long_day is entirely NA, it's non-longitudinal: keep all rows
    if (all(is.na(study.df$long_subject)) || all(is.na(study.df$long_day))) {
      altbase.list[[auth]] <- study.df
    } else {
      # Process longitudinal subjects: filter for complete cases
      long.df <- subset(study.df, !is.na(long_subject) & !is.na(long_day))
      
      # Filter for complete cases (rows with at least one non-NA in metric sets)
      metric.a <- c("shannon_raw", "richness_raw", "berger_raw")
      metric.b <- c(
        "X3PPA_raw", "X5alphaandrostan3beta17alphadiol_raw", "cinnamoylglycine_raw", "deoxycholate_raw",
        "glycochenodeoxycholate_gluconoride_raw", "glycochenodeoxycholate_sulfate_raw",
        "glycochenodeoxycholate_raw", "glycolithocholate_sulfate_raw", "glycolithocholate_raw",
        "glycoursodeoxycholate_raw", "hippurate_raw", "hyodeoxycholate_raw",
        "imidazole_propionate_raw", "indolepropionate_raw", "isoursodeoxycholate_raw",
        "lithocholate_raw", "pcresol_glucuronide_raw", "pcresol_sulfate_raw", "PAG_raw",
        "phenylalanine_raw", "TMAO_raw", "ursodeoxycholate_raw"
      )
      complete.long.df <- long.df[
        rowSums(!is.na(long.df[, metric.a])) > 0 &
        rowSums(!is.na(long.df[, metric.b])) > 0,
      ]
      
      # Now select middle timepoint for each subject (if there are multiple)
      middle.samples <- do.call(rbind, lapply(split(complete.long.df, complete.long.df$long_subject), function(sub.df) {
        days <- sort(sub.df$long_day)
        if (length(days) == 1) {
          return(sub.df[sub.df$long_day == days[1], ])
        } else {
          mid.idx <- ceiling(length(days) / 2)
          mid.day <- days[mid.idx]  # Bias to later for even number of days
          return(sub.df[sub.df$long_day == mid.day, ])
        }
      }))
      
      # Also include non-longitudinal rows (e.g., rows with NA for long_subject or long_day)
      nonlong.rows <- subset(study.df, is.na(long_subject) | is.na(long_day))
      
      altbase.list[[auth]] <- rbind(nonlong.rows, middle.samples)
    }
  }
  
  altbase.df <- do.call(rbind, altbase.list)
  assign("altbase.df", altbase.df, envir = .GlobalEnv)
  
  # 4. Create long.df: all rows from longitudinal studies
  longitudinal.authors <- unique(master.df$author[!is.na(master.df$long_subject) & !is.na(master.df$long_day)])
  long.df <- subset(master.df, author %in% longitudinal.authors)
  assign("long.df", long.df, envir = .GlobalEnv)
  
  # 5. Create complete.df: must have at least one non-NA from both metric sets
  metric.a <- c("shannon_raw", "richness_raw", "berger_raw")
  metric.b <- c(
    "X3PPA_raw", "X5alphaandrostan3beta17alphadiol_raw", "cinnamoylglycine_raw", "deoxycholate_raw",
    "glycochenodeoxycholate_gluconoride_raw", "glycochenodeoxycholate_sulfate_raw",
    "glycochenodeoxycholate_raw", "glycolithocholate_sulfate_raw", "glycolithocholate_raw",
    "glycoursodeoxycholate_raw", "hippurate_raw", "hyodeoxycholate_raw",
    "imidazole_propionate_raw", "indolepropionate_raw", "isoursodeoxycholate_raw",
    "lithocholate_raw", "pcresol_glucuronide_raw", "pcresol_sulfate_raw", "PAG_raw",
    "phenylalanine_raw", "TMAO_raw", "ursodeoxycholate_raw"
  )
  
  complete.df <- master.df[
    rowSums(!is.na(master.df[, metric.a])) > 0 &
    rowSums(!is.na(master.df[, metric.b])) > 0,
  ]
  assign("complete.df", complete.df, envir = .GlobalEnv)
}


# example use (excludes kordy)
process_master_dataframe("master.file.csv", exclude_author = "Kordy")

# outputs in global environment
	# master.df
	# baseline.df
	# altbase.df
	# long.df
	# complete.df

#### write.csv(altbase.df, "master_altbase.csv", row.names = FALSE)

# takes a df and then outputs a new dataframe with metabolites normalized to the average histidine
	# level for that individual study

normalize_metabolites_by_histidine <- function(df) {
  # Define metabolite and histidine column
  metabolite.cols <- c(
    "X3PPA_raw", "X5alphaandrostan3beta17alphadiol_raw", "cinnamoylglycine_raw", "deoxycholate_raw",
    "glycochenodeoxycholate_gluconoride_raw", "glycochenodeoxycholate_sulfate_raw",
    "glycochenodeoxycholate_raw", "glycolithocholate_sulfate_raw", "glycolithocholate_raw",
    "glycoursodeoxycholate_raw", "hippurate_raw", "hyodeoxycholate_raw",
    "imidazole_propionate_raw", "indolepropionate_raw", "isoursodeoxycholate_raw",
    "lithocholate_raw", "pcresol_glucuronide_raw", "pcresol_sulfate_raw", "PAG_raw",
    "phenylalanine_raw", "TMAO_raw", "ursodeoxycholate_raw", "cholate_raw",
    "chenodeoxycholate_raw", "tryptophan_raw", "tyrosine_raw"
  )
  histidine.col <- "histidine_raw"

  # Define metric sets
  metric.a <- c("shannon_raw", "richness_raw", "berger_raw")
  metric.b <- metabolite.cols

  # Keep only rows with at least one value in both metric sets
  complete.df <- df[
  !is.na(df[[histidine.col]]) &
  rowSums(!is.na(df[, metric.b])) > 0,
]

  # Initialize
  norm.list <- list()
  included.authors <- c()
  excluded.authors <- c()

for (auth in unique(complete.df$author)) {
  study.df <- subset(complete.df, author == auth)
  
  # Convert metabolite columns to numeric (keeps NAs as NAs)
  study.df[, metabolite.cols] <- lapply(study.df[, metabolite.cols], function(x) as.numeric(as.character(x)))
  
  hist.avg <- mean(study.df[[histidine.col]], na.rm = TRUE)

  if (!is.na(hist.avg) && !is.nan(hist.avg)) {
    # Now division will work without errors
    normalized.metabs <- study.df[, metabolite.cols] / hist.avg
    colnames(normalized.metabs) <- paste0(colnames(normalized.metabs), "_norm")
    norm.list[[auth]] <- cbind(study.df[, !(colnames(study.df) %in% metabolite.cols)], normalized.metabs)
    included.authors <- c(included.authors, auth)
  } else {
    excluded.authors <- c(excluded.authors, auth)
  }
}


  final.df <- do.call(rbind, norm.list)
  message("Included authors: ", paste(included.authors, collapse = ", "))
  message("Excluded authors (no usable histidine): ", paste(excluded.authors, collapse = ", "))
  return(final.df)
}


# example use -- histidine normalized metabolites for the alternative baseline 
	# only includes complete cases
his.altbase.df <- normalize_metabolites_by_histidine(altbase.df)


###########################################################################################
###########################################################################################

# now start longitudinal analysis, using long.df

# split into subdataframes for each author
split_by_author <- function(df) {
  unique_authors <- unique(df$author)
  for (auth in unique_authors) {
    author_df <- df[df$author == auth, ]
    assign(paste0(auth, ".df"), author_df, envir = .GlobalEnv)
  }
}

split_by_author(long.df)


###########################################################################################
###########################################################################################
###########################################################################################
###########################################################################################

# END OF DATAFRAME PROCESSING -- all df should be available in global environment

###########################################################################################
###########################################################################################
###########################################################################################



###########################################################################################
###########################################################################################


# FIGURE 5B/C -- Function that creates ROC curve with 2 metabolites


###########################################################################################

library(dplyr)
library(ggplot2)
library(pROC)

predict_anaerobe_metrics <- function(df, metabolite1, metabolite2,
                                     cutoff = 0.7,
                                     transform = TRUE,
                                     n_boot = 500,
                                     seed = 123) {
  set.seed(seed)
  
  # Friendly metabolite names
  metab_map <- c(
    "deoxycholate_raw_norm" = "Deoxycholate",
    "glycolithocholate_sulfate_raw_norm" = "Glycolithocholate sulfate",
    "glycolithocholate_raw_norm" = "Glycolithocholate",
    "glycoursodeoxycholate_raw_norm" = "Glycoursodeoxycholate",
    "hyodeoxycholate_raw_norm" = "Hyodeoxycholate",
    "isoursodeoxycholate_raw_norm" = "Isoursodeoxycholate",
    "lithocholate_raw_norm" = "Lithocholate",
    "ursodeoxycholate_raw_norm" = "Ursodeoxycholate",
    "X3PPA_raw_norm" = "3-Phenylpropionate",
    "cinnamoylglycine_raw_norm" = "Cinnamoylglycine",
    "hippurate_raw_norm" = "Hippurate",
    "indolepropionate_raw_norm" = "Indole-3-propionate",
    "PAG_raw_norm" = "Phenylacetylglutamine",
    "glycochenodeoxycholate_gluconoride_raw_norm" = "Glycochenodeoxycholate glucuronide",
    "glycochenodeoxycholate_sulfate_raw_norm" = "Glycochenodeoxycholate sulfate",
    "glycochenodeoxycholate_raw_norm" = "Glycochenodeoxycholate",
    "phenylalanine_raw_norm" = "Phenylalanine",
    "X5alphaandrostan3beta17alphadiol_raw_norm" = "5-alpha-androstan-3-beta-17-alpha-diol",
    "imidazole_propionate_raw_norm" = "Imidazole-propionate",
    "pcresol_glucuronide_raw_norm" = "p-Cresol glucuronide",
    "pcresol_sulfate_raw_norm" = "p-Cresol sulfate",
    "TMAO_raw_norm" = "Trimethylamine N-oxide"
  )
  
  # -----------------------------
  # Prepare data
  # -----------------------------
  df_model <- df %>%
    filter(!is.na(anaerobe_RA),
           !is.na(.data[[metabolite1]]),
           !is.na(.data[[metabolite2]])) %>%
    mutate(anaerobe_low = ifelse(anaerobe_RA < cutoff, 1, 0))
  
  if(transform){
    df_model <- df_model %>%
      mutate(
        met1 = log1p(.data[[metabolite1]]),
        met2 = log1p(.data[[metabolite2]])
      )
  } else {
    df_model <- df_model %>%
      mutate(
        met1 = .data[[metabolite1]],
        met2 = .data[[metabolite2]]
      )
  }
  
  n <- nrow(df_model)
  
  # -----------------------------
  # Bootstrap for metrics
  # -----------------------------
  metrics_boot <- replicate(n_boot, {
    boot_idx <- sample(1:n, replace = TRUE)
    boot_data <- df_model[boot_idx, ]
    oob_idx <- setdiff(1:n, unique(boot_idx))
    if(length(oob_idx) < 2) return(rep(NA,6))
    oob_data <- df_model[oob_idx, ]
    
    class_counts <- table(boot_data$anaerobe_low)
    weights <- ifelse(boot_data$anaerobe_low == 1,
                      sum(boot_data$anaerobe_low == 0)/class_counts[2],
                      1)
    
    fit <- glm(anaerobe_low ~ met1 + met2, data = boot_data,
               family = binomial, weights = weights)
    pred <- predict(fit, newdata = oob_data, type = "response")
    
    roc_obj <- suppressMessages(suppressWarnings(
      roc(oob_data$anaerobe_low, pred)
    ))
    opt_idx <- which.max(roc_obj$sensitivities + roc_obj$specificities - 1)
    pred_class <- ifelse(pred > roc_obj$thresholds[opt_idx], 1, 0)
    
    tbl <- table(Observed = oob_data$anaerobe_low, Predicted = pred_class)
    TP <- ifelse(!is.na(tbl["1","1"]), tbl["1","1"], 0)
    TN <- ifelse(!is.na(tbl["0","0"]), tbl["0","0"], 0)
    FP <- ifelse(!is.na(tbl["0","1"]), tbl["0","1"], 0)
    FN <- ifelse(!is.na(tbl["1","0"]), tbl["1","0"], 0)
    
    c(
      AUC = auc(roc_obj),
      Sensitivity = TP/(TP+FN),
      Specificity = TN/(TN+FP),
      Accuracy = (TP+TN)/sum(tbl),
      PPV = ifelse((TP+FP)==0, NA, TP/(TP+FP)),
      NPV = ifelse((TN+FN)==0, NA, TN/(TN+FN))
    )
  }, simplify = "matrix")
  
  metrics_ci <- data.frame(
    Metric = c("AUC", "Sensitivity", "Specificity", "Accuracy", "PPV", "NPV"),
    Lower_95CI = round(apply(metrics_boot, 1, quantile, probs = 0.025, na.rm=TRUE),3),
    Upper_95CI = round(apply(metrics_boot, 1, quantile, probs = 0.975, na.rm=TRUE),3)
  )
  
  # -----------------------------
  # Final model on full dataset for point estimates
  # -----------------------------
  class_counts <- table(df_model$anaerobe_low)
  weights <- ifelse(df_model$anaerobe_low == 1,
                    sum(df_model$anaerobe_low == 0)/class_counts[2],
                    1)
  fit_final <- glm(anaerobe_low ~ met1 + met2, data = df_model,
                   family = binomial, weights = weights)
  
  pred_full <- predict(fit_final, type = "response")
  
  roc_obj_full <- roc(df_model$anaerobe_low, pred_full)
  opt_idx <- which.max(roc_obj_full$sensitivities + roc_obj_full$specificities - 1)
  pred_class_full <- ifelse(pred_full > roc_obj_full$thresholds[opt_idx], 1, 0)
  
  conf_matrix <- table(Observed = df_model$anaerobe_low, Predicted = pred_class_full)
  
  TP <- conf_matrix["1","1"]
  TN <- conf_matrix["0","0"]
  FP <- conf_matrix["0","1"]
  FN <- conf_matrix["1","0"]
  
  metrics_point <- data.frame(
    Metric = c("AUC", "Sensitivity", "Specificity", "Accuracy", "PPV", "NPV"),
    Estimate = c(
      round(auc(roc_obj_full),3),
      round(TP/(TP+FN),3),
      round(TN/(TN+FP),3),
      round((TP+TN)/sum(conf_matrix),3),
      round(TP/(TP+FP),3),
      round(TN/(TN+FN),3)
    )
  )
  
  # Combine point estimates + CI
  metrics_combined <- metrics_point %>%
    left_join(metrics_ci, by = "Metric")
  
  # -----------------------------
  # ROC plot with step curve + smooth ribbon
  # -----------------------------
  coords_df <- coords(roc_obj_full, "all", ret = c("specificity","sensitivity"))
  roc_df <- data.frame(fpr = 1 - coords_df$specificity,
                       tpr = coords_df$sensitivity)
  
  # Common FPR grid for smooth ribbon
  fpr_grid <- seq(0, 1, by = 0.01)
  
  # Bootstrap ROC curves interpolated
  boot_roc_interp <- lapply(1:n_boot, function(i){
    boot_idx <- sample(1:n, replace = TRUE)
    boot_data <- df_model[boot_idx, ]
    oob_idx <- setdiff(1:n, unique(boot_idx))
    if(length(oob_idx)<2) return(NULL)
    oob_data <- df_model[oob_idx, ]
    
    class_counts <- table(boot_data$anaerobe_low)
    weights <- ifelse(boot_data$anaerobe_low == 1,
                      sum(boot_data$anaerobe_low == 0)/class_counts[2],
                      1)
    
    fit <- glm(anaerobe_low ~ met1 + met2, data = boot_data,
               family = binomial, weights = weights)
    pred <- predict(fit, newdata = oob_data, type = "response")
    roc_obj <- suppressMessages(suppressWarnings(
      roc(oob_data$anaerobe_low, pred)
    ))
    
    data.frame(tpr = approx(x = 1 - roc_obj$specificities,
                             y = roc_obj$sensitivities,
                             xout = fpr_grid, ties = max, rule=2)$y,
               fpr = fpr_grid)
  })
  
  boot_roc_long <- do.call(rbind, lapply(seq_along(boot_roc_interp), function(i){
    if(is.null(boot_roc_interp[[i]])) return(NULL)
    data.frame(fpr = boot_roc_interp[[i]]$fpr,
               tpr = boot_roc_interp[[i]]$tpr,
               boot_id = i)
  }))
  
  roc_ci_df <- boot_roc_long %>%
    group_by(fpr) %>%
    summarise(
      tpr_lower = quantile(tpr, 0.025, na.rm = TRUE),
      tpr_upper = quantile(tpr, 0.975, na.rm = TRUE),
      tpr_mean  = mean(tpr, na.rm = TRUE),
      .groups = "drop"
    )
  
  roc_plot <- ggplot() +
    geom_ribbon(data = roc_ci_df, aes(x = fpr, ymin = tpr_lower, ymax = tpr_upper),
                fill = "#A6CEE3", alpha = 0.6) +
    geom_step(data = roc_df, aes(x = fpr, y = tpr), color = "#1F77B4", size = 1.2) +
    geom_abline(linetype = "dashed", color = "black") +
    labs(
      title = "ROC Curve to Predict Low Anaerobe Relative Abundance",
      subtitle = paste0("Metabolites: ", metab_map[metabolite1], ", ", metab_map[metabolite2]),
      x = "1 - Specificity",
      y = "Sensitivity"
    ) +
    theme_minimal()
  
  list(
    roc_plot = roc_plot,
    metrics_table = metrics_combined,
    confusion_matrix = conf_matrix,
    fit = fit_final
  )
}



IUDCA.TMAO.ROC <- predict_anaerobe_metrics(
  his.altbase.df,
  "isoursodeoxycholate_raw_norm",
  "TMAO_raw_norm",
  cutoff = 0.7,
  transform = TRUE,
  n_boot = 500
)

#IUDCA.TMAO.ROC$metrics_table       # Table of AUC, Sens, Spec, Accuracy, PPV, NPV with 95% CI
#IUDCA.TMAO.ROC$confusion_matrix   # Confusion matrix
#IUDCA.TMAO.ROC$roc_plot           # ROC curve with 95% CI ribbon



phenyl.GLCA.ROC <- predict_anaerobe_metrics(
  his.altbase.df,
  "phenylalanine_raw_norm",
  "glycolithocholate_raw_norm",
  cutoff = 0.7,
  transform = TRUE,
  n_boot = 500
)

#phenyl.GLCA.ROC$metrics_table       # Table of AUC, Sens, Spec, Accuracy, PPV, NPV with 95% CI
#phenyl.GLCA.ROC$confusion_matrix   # Confusion matrix
#phenyl.GLCA.ROC$roc_plot  


#ggsave("Fig5B.pdf", IUDCA.TMAO.ROC$roc_plot, width=6, height=6)
#ggsave("Fig5C.pdf", phenyl.GLCA.ROC$roc_plot , width=6, height=6)


###########################################################################################


library(dplyr)
library(ggplot2)
library(pROC)
library(tidyr)

# -----------------------------
# Compute AUCs function
# -----------------------------
compute_auc_combo <- function(cols){
  df_tmp <- his.altbase.df %>%
    mutate(anaerobe_low = ifelse(anaerobe_RA < 0.7, 1, 0)) %>%
    select(anaerobe_low, all_of(cols)) %>%
    drop_na()
  
  if(sum(df_tmp$anaerobe_low == 1) < 5 || nrow(df_tmp) < 5) return(NULL)
  
  predictor <- if(length(cols) == 1) df_tmp[[cols]] else rowSums(df_tmp[cols])
  
  roc_obj <- tryCatch(roc(df_tmp$anaerobe_low, predictor, quiet = TRUE), error = function(e) NULL)
  if(is.null(roc_obj)) return(NULL)
  
  data.frame(
    type = paste(length(cols), "Metabolite", if(length(cols) > 1) "Combo" else ""),
    AUC = as.numeric(auc(roc_obj)),
    metabolites = if(length(cols) == 1) metab_map_norm[cols] else paste(metab_map_norm[cols], collapse = " + "),
    n_rows = nrow(df_tmp),
    n_low = sum(df_tmp$anaerobe_low == 1)
  )
}

metab_map <- c(
  "deoxycholate_raw" = "Deoxycholate",
  "glycolithocholate_sulfate_raw" = "Glycolithocholate sulfate",
  "glycolithocholate_raw" = "Glycolithocholate",
  "glycoursodeoxycholate_raw" = "Glycoursodeoxycholate",
  "hyodeoxycholate_raw" = "Hyodeoxycholate",
  "isoursodeoxycholate_raw" = "Isoursodeoxycholate",
  "lithocholate_raw" = "Lithocholate",
  "ursodeoxycholate_raw" = "Ursodeoxycholate",
  "X3PPA_raw" = "3-Phenylpropionate",
  "cinnamoylglycine_raw" = "Cinnamoylglycine",
  "hippurate_raw" = "Hippurate",
  "indolepropionate_raw" = "Indole-3-propionate",
  "PAG_raw" = "Phenylacetylglutamate",
  "glycochenodeoxycholate_gluconoride_raw" = "Glycochenodeoxycholate glucunoride",
  "glycochenodeoxycholate_sulfate_raw" = "Glycochenodeoxycholate sulfate",
  "glycochenodeoxycholate_raw" = "Glycochenodeoxycholate",
  "phenylalanine_raw" = "Phenylalanine",
  "X5alphaandrostan3beta17alphadiol_raw" = "5-alpha-androstan-3-beta-17-alpha-diol",
  "imidazole_propionate_raw" = "Imidazole-propionate",
  "pcresol_glucuronide_raw" = "p-Cresol glucuronide",
  "pcresol_sulfate_raw" = "p-Cresol sulfate",
  "TMAO_raw" = "Trimethylamine N-oxide"
)

# Adjust keys to match _raw_norm columns
metab_map_norm <- setNames(
  metab_map,
  paste0(names(metab_map), "_norm")
)

existing_metabs <- intersect(names(metab_map_norm), colnames(his.altbase.df))
if(length(existing_metabs) == 0) stop("No metabolite columns found!")

# -----------------------------
# Compute AUCs for all combos
# -----------------------------
auc_single <- lapply(existing_metabs, compute_auc_combo) %>% bind_rows()
two_combos <- combn(existing_metabs, 2, simplify = FALSE)
auc_double <- lapply(two_combos, compute_auc_combo) %>% bind_rows()
three_combos <- combn(existing_metabs, 3, simplify = FALSE)
auc_triple <- lapply(three_combos, compute_auc_combo) %>% bind_rows()
four_combos <- combn(existing_metabs, 4, simplify = FALSE)
auc_quad <- lapply(four_combos, compute_auc_combo) %>% bind_rows()

auc_all <- bind_rows(auc_single, auc_double, auc_triple, auc_quad)

# -----------------------------
# Factor levels and X-axis labels
# -----------------------------
auc_all$type <- factor(
  auc_all$type,
  levels = c("1 Metabolite ", "2 Metabolite Combo", "3 Metabolite Combo", "4 Metabolite Combo")
)

x_labels <- c(
  "One\nMetabolite\nCombo",
  "Two\nMetabolite\nCombo",
  "Three\nMetabolite\nCombo",
  "Four\nMetabolite\nCombo"
)

# -----------------------------
# Top 2 2-metabolite combos for labeling
# -----------------------------
top2_double <- auc_double %>%
  filter(n_low >= 20, n_rows >= 1400) %>%  # filter only for annotation
  arrange(desc(AUC)) %>%
  head(2) %>%
  # Nudge them slightly to avoid overlapping
  mutate(nudge_y = c(0.015, 0.03))

# Adjust y-position to be slightly above the highest point for each combo
top2_double <- top2_double %>%
  rowwise() %>%
  mutate(
    y_label = max(auc_all$AUC[auc_all$type == "2 Metabolite Combo"]) + nudge_y
  )

# -----------------------------
# Pastel colors
# -----------------------------
fill_colors <- c("#A6CEE3", "#B2DF8A", "#FDBF6F", "#CAB2D6")  # 1→4 combos

# -----------------------------
# Boxplot with top labels nudged above highest point
# -----------------------------
p.metab.combo<-ggplot(auc_all, aes(x = type, y = AUC, fill = type)) +
  geom_boxplot(width = 0.6, outlier.shape = 16, alpha = 0.7) +
  geom_jitter(width = 0.1, alpha = 0.5, color = "black") +
  # text labels for top 2 2-metabolite combos
  geom_text(
    data = top2_double,
    aes(x = 2, y = y_label, label = metabolites),
    size = 3,
    hjust = 0.5
  ) +
  scale_x_discrete(labels = x_labels) +
  scale_fill_manual(values = fill_colors) +
  labs(
    x = NULL,
    y = "AUC",
    title = "Distribution of AUCs by Metabolite Combination"
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    legend.position = "none",
    plot.title = element_text(face = "bold", hjust = 0.5)
  )



# ggsave("fig5A.v2.pdf", p.metab.combo, width=5, height=8)


###########################################################################################
###########################################################################################

library(dplyr)
library(pROC)
library(ggplot2)
library(tidyr)

two_combos <- combn(existing_metabs, 2, simplify = FALSE)

auc_double <- lapply(two_combos, compute_auc_combo) %>%
  bind_rows()


auc_long <- auc_double %>%
  separate(metabolites, into = c("metab1", "metab2"), sep = " \\+ ") %>%
  pivot_longer(
    cols = c(metab1, metab2),
    names_to = "which",
    values_to = "metabolite"
  ) %>%
  select(metabolite, AUC)

metab_order <- auc_long %>%
  group_by(metabolite) %>%
  summarize(med_auc = median(AUC, na.rm = TRUE)) %>%
  arrange(med_auc) %>%
  pull(metabolite)

auc_long$metabolite <- factor(auc_long$metabolite, levels = metab_order)

ggplot(auc_long, aes(x = metabolite, y = AUC)) +
  geom_boxplot(outlier.shape = NA, fill = "grey90") +
  geom_jitter(width = 0.2, alpha = 0.6, size = 1.5) +
  coord_flip() +
  labs(
    x = NULL,
    y = "AUC (2-Metabolite Models)",
    title = "Pairwise AUC Distributions by Metabolite"
  ) +
  theme_classic()






library(dplyr)
library(ggplot2)

# -----------------------------
# 1) Metabolite class mapping (microbial perspective)
# -----------------------------
metab_class_map <- c(
  # Secondary bile acids (all conjugated + unconjugated)
  "Deoxycholate" = "Secondary bile acids",
  "Lithocholate" = "Secondary bile acids",
  "Ursodeoxycholate" = "Secondary bile acids",
  "Hyodeoxycholate" = "Secondary bile acids",
  "Isoursodeoxycholate" = "Secondary bile acids",
  "Glycoursodeoxycholate" = "Secondary bile acids",
  "Glycolithocholate" = "Secondary bile acids",
  "Glycolithocholate sulfate" = "Secondary bile acids",

  # Primary bile acids (host)
  "Glycochenodeoxycholate" = "Primary bile acids",
  "Glycochenodeoxycholate glucunoride" = "Primary bile acids",
  "GCDCA sulfate" = "Primary bile acids",
  "Glycochenodeoxycholate sulfate" = "Primary bile acids",

  # Aromatic AA microbial metabolites
  "3-Phenylpropionate" = "Aromatic AA microbial metabolites",
  "Phenylacetylglutamate" = "Aromatic AA microbial metabolites",
  "Hippurate" = "Aromatic AA microbial metabolites",
  "Cinnamoylglycine" = "Aromatic AA microbial metabolites",
  "Indole-3-propionate" = "Aromatic AA microbial metabolites",
  "p-Cresol glucuronide" = "Aromatic AA microbial metabolites",
  "p-Cresol sulfate" = "Aromatic AA microbial metabolites",

  # Other microbial metabolites
  "Imidazole-propionate" = "Other microbial metabolites",
  "Trimethylamine N-oxide" = "Other microbial metabolites",

  # Amino acids
  "Phenylalanine" = "Amino acids",

  # Steroids
  "5-alpha-androstan-3-beta-17-alpha-diol" = "Steroids"
)

# -----------------------------
# 2) Clean metabolite names and attach class
# -----------------------------
auc_long <- auc_long %>%
  mutate(
    metabolite_clean = gsub("_raw_norm$", "", metabolite),
    class = metab_class_map[metabolite_clean]
  )

# -----------------------------
# 3) Order metabolites by median AUC (highest AUC at top)
# -----------------------------
median_order <- auc_long %>%
  group_by(metabolite_clean) %>%
  summarize(med_AUC = median(AUC, na.rm = TRUE)) %>%
  arrange(med_AUC) %>%          # ascending order for flipped plot
  pull(metabolite_clean)

auc_long <- auc_long %>%
  mutate(metabolite_clean = factor(metabolite_clean, levels = median_order))

# -----------------------------
# 4) Custom pastel colors
# -----------------------------
class_colors <- c(
  "Secondary bile acids" = "#A6CEE3",           # soft blue
  "Primary bile acids" = "#B2DF8A",             # soft green
  "Aromatic AA microbial metabolites" = "#FDBF6F", # soft orange
  "Other microbial metabolites" = "#CAB2D6",   # soft purple
  "Amino acids" = "#FBB4B9",                    # soft pink
  "Steroids" = "#E0E0E0"                        # light grey
)

# -----------------------------
# 5) Plot
# -----------------------------
p.fig4b <- ggplot(auc_long, aes(x = metabolite_clean, y = AUC, fill = class)) +
  geom_boxplot(
    outlier.shape = NA,
    alpha = 1,
    color = "black",
    linewidth = 0.45
  ) +
  geom_jitter(
    width = 0.12,
    size = 0.8,     # smaller points
    alpha = 1,
    color = "black"
  ) +
  scale_fill_manual(values = class_colors) +
  coord_flip() +
  labs(
    x = NULL,
    y = "AUC (2-Metabolite Models)",
    fill = "Metabolite class"
  ) +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "right",
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10),
    axis.ticks.length = unit(2, "mm")
  )

#ggsave("figure4b.new.pdf", p.fig4b, width=8, height=6)


# Median and IQR per metabolite
summary_auc_per_metab <- auc_long %>%
  group_by(metabolite_clean) %>%
  summarize(
    median_AUC = median(AUC, na.rm = TRUE),
    IQR_lower = quantile(AUC, 0.25, na.rm = TRUE),
    IQR_upper = quantile(AUC, 0.75, na.rm = TRUE),
    n_combos = n()
  ) %>%
  arrange(desc(median_AUC))  # optional: highest median first

# View results
summary_auc_per_metab

# Median and IQR per metabolite class
summary_auc_per_class <- auc_long %>%
  group_by(class) %>%
  summarize(
    median_AUC = median(AUC, na.rm = TRUE),
    IQR_lower = quantile(AUC, 0.25, na.rm = TRUE),
    IQR_upper = quantile(AUC, 0.75, na.rm = TRUE),
    n_metabolites = n_distinct(metabolite_clean),
    n_combos = n()
  ) %>%
  arrange(desc(median_AUC))  # highest median first

# View results
summary_auc_per_class




















###########################################################################################
###########################################################################################




















