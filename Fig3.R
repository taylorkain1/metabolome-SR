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

## FIGURE 3A, B, and C

# creates df of each of the authors and then the associated metabolite of interest
# this gets used for the metabolites with strongest association on the far right of figure 3c


study_map_df <- tibble(
  author = c(
    "Chen","Fromentin","Fulcher","Gershuni","Kang","Levi",
    "Ma","Rashidi","Riwes","Schirmer-2016","Schirmer-2024",
    "Shoer","Tanes","Wang","Zeybel"
  ),
  max_metab = c(
    "Phenylalanine",
    "Isoursodeoxycholate",
    "Indole-3-propionate",
    "Imidazole propionate",
    "Trimethylamine N-oxide",
    "Glycolithocholate sulfate",
    "Indole-3-propionate",
    "Ursodeoxycholate",
    NA,
    "Deoxycholate",
    "Hyodeoxycholate",
    "Imidazole propionate",
    "Indole-3-propionate",
    NA,
    "Deoxycholate"
  ),
  min_metab = c(
    "Deoxycholate",
    "3-Phenylpropionate",
    "Phenylacetylglutamine",
    "Hippurate",
    "Imidazole propionate",
    "Phenylalanine",
    "Phenylacetylglutamine",
    "Phenylalanine",
    "Phenylalanine",
    "p-Cresol sulfate",
    "3-Phenylpropionate",
    "Cinnamoylglycine",
    "Phenylalanine",
    "Phenylalanine",
    "Isoursodeoxycholate"
  )
)

# study_map_df


################################################################################
## Libraries
################################################################################
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scales)
library(ggrepel)
library(grid)

# -----------------------------
# Remove Kordy from dataset
# -----------------------------
altbase.df <- altbase.df %>% filter(author != "Kordy")

# -----------------------------
# Metabolite columns and names
# -----------------------------
metab_cols <- 23:44
metab_names <- colnames(altbase.df)[metab_cols]

# -----------------------------
# Safe Spearman function
# -----------------------------
safe_spearman <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) < 2) return(NA_real_)
  suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
}

# -----------------------------
# Coerce metabolites to numeric
# -----------------------------
altbase.df[, metab_cols] <- lapply(
  altbase.df[, metab_cols],
  function(x) if(is.factor(x)) as.numeric(as.character(x)) else as.numeric(x)
)

# -----------------------------
# Filter data
# -----------------------------
df_filt <- altbase.df %>%
  filter(!is.na(anaerobe_RA)) %>%
  rowwise() %>%
  filter(!all(is.na(c_across(all_of(metab_names))))) %>%
  ungroup() %>%
  group_by(author) %>%
  filter(any(rowSums(!is.na(across(all_of(metab_names)))) > 0)) %>%
  ungroup()

# -----------------------------
# Study ordering by variance
# -----------------------------
study_order <- df_filt %>%
  group_by(author) %>%
  summarise(var_ra = var(anaerobe_RA, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(var_ra)) %>%
  pull(author)

df_filt$author <- factor(df_filt$author, levels = study_order)

# -----------------------------
# LEFT PANEL — Anaerobe RA
# -----------------------------
study_colors <- hue_pal(l = 70, c = 60)(length(study_order))
names(study_colors) <- study_order

p_left <- ggplot(df_filt, aes(x = anaerobe_RA, y = author, fill = author)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.85, color = "grey30") +
  geom_jitter(height = 0.15, size = 0.65, alpha = 0.6, color = "grey20") +
  scale_fill_manual(values = study_colors, guide = "none") +
  scale_x_continuous(labels = label_number(accuracy = 0.01), expand = expansion(mult = c(0.02,0.05))) +
  labs(x = "Anaerobe Relative Abundance", y = "Study") +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = 5)),
    plot.margin = margin(5,5,5,5)
  )

# -----------------------------
# Spearman correlations
# -----------------------------
cor_df <- df_filt %>%
  group_by(author) %>%
  summarise(
    across(all_of(metab_names), ~ safe_spearman(.x, anaerobe_RA)),
    .groups = "drop"
  )

cor_long <- cor_df %>%
  pivot_longer(
    -author,
    names_to = "metabolite",
    values_to = "rho"
  )

# -----------------------------
# Reorder and rename metabolites
# -----------------------------
metab_order <- c(
  "deoxycholate_raw","glycolithocholate_sulfate_raw","glycolithocholate_raw",
  "glycoursodeoxycholate_raw","hyodeoxycholate_raw","isoursodeoxycholate_raw",
  "lithocholate_raw","ursodeoxycholate_raw","X3PPA_raw","cinnamoylglycine_raw",
  "hippurate_raw","indolepropionate_raw","PAG_raw","glycochenodeoxycholate_gluconoride_raw",
  "glycochenodeoxycholate_sulfate_raw","glycochenodeoxycholate_raw","phenylalanine_raw",
  "X5alphaandrostan3beta17alphadiol_raw","imidazole_propionate_raw",
  "pcresol_glucuronide_raw","pcresol_sulfate_raw","TMAO_raw"
)

metab_rename <- c(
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
  "PAG_raw" = "Phenylacetylglutamine",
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

cor_long$metabolite <- metab_rename[as.character(cor_long$metabolite)]
cor_long$metabolite <- factor(cor_long$metabolite, levels = metab_rename[metab_order])

# -----------------------------
# MIDDLE PANEL — Heatmap
# -----------------------------
p_mid <- ggplot(cor_long, aes(x = metabolite, y = author, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient2(
    low = "#B2182B",
    mid = "white",
    high = "#2166AC",
    midpoint = 0,
    limits = c(-1,1),
    name = "Spearman ρ",
    breaks = seq(-1,1,0.2)
  ) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 0, size = 8),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),
    legend.key.height = unit(1.5, "cm"),
    legend.key.width  = unit(0.25, "cm"),
    legend.text  = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(5,5,5,5)
  )

# -----------------------------
# RIGHT PANEL — |rho| scatter (colored by direction)
# -----------------------------
cor_abs <- cor_long %>%
  mutate(
    abs_rho = abs(rho),
    direction = ifelse(rho >= 0, "Positive", "Negative")
  ) %>%
  filter(!is.na(abs_rho))

p_right <- ggplot(cor_abs, aes(x = abs_rho, y = author, color = direction)) +
  geom_vline(xintercept = 0.4, linetype = "dotted", color = "grey70") +
  geom_point(size = 1.8, alpha = 0.6) +
  scale_color_manual(
    values = c(
      "Positive" = "#2166AC",   # same blue as before
      "Negative" = "#E07B7B"    # pastel red
    ),
    name = "Correlation"
  ) +
  scale_x_continuous(
    limits = c(0,1.0),
    labels = label_number(accuracy = 0.01),
    expand = expansion(mult = c(0,0))
  ) +
  labs(x = "Absolute Spearman ρ", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_classic(base_size = 13) +
theme(
  axis.text.y  = element_blank(),
  axis.ticks.y = element_blank(),
  plot.margin  = margin(5,5,5,5),
  legend.position.inside = c(0.78, 0.98),
  legend.justification = c("right", "top"),
  legend.background = element_blank(),
  legend.key = element_blank()
)



# -----------------------------
# COMBINE PANELS
# -----------------------------
final_plot <- p_left + p_mid + guide_area() + p_right +
  plot_layout(
    widths = c(1.4, 2, 0.05, 1.7),
    guides = "keep"
  )


# final_plot



##### TURN ON IF WANT TO ACTUALLY SAVE THE FIGURE AGAIN

# saves the figure 
# ggsave("Fig2ABC.jpg", final_plot, width=13, height=10)



meta_median_ratio_forest_dual <- function(altbase.df,
                                          study_map_df,
                                          anaerobe_cutoff,
                                          min_low_n = 5) {

  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Install dplyr")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")

  library(dplyr)
  library(ggplot2)

  # -----------------------------
  # Metabolite name mapping
  # -----------------------------
  raw2display <- c(
    deoxycholate_raw = "Deoxycholate",
    glycolithocholate_sulfate_raw = "Glycolithocholate sulfate",
    glycolithocholate_raw = "Glycolithocholate",
    glycoursodeoxycholate_raw = "Glycoursodeoxycholate",
    hyodeoxycholate_raw = "Hyodeoxycholate",
    isoursodeoxycholate_raw = "Isoursodeoxycholate",
    lithocholate_raw = "Lithocholate",
    ursodeoxycholate_raw = "Ursodeoxycholate",
    X3PPA_raw = "3-Phenylpropionate",
    cinnamoylglycine_raw = "Cinnamoylglycine",
    hippurate_raw = "Hippurate",
    indolepropionate_raw = "Indole-3-propionate",
    PAG_raw = "Phenylacetylglutamine",
    glycochenodeoxycholate_gluconoride_raw = "Glycochenodeoxycholate glucunoride",
    glycochenodeoxycholate_sulfate_raw = "Glycochenodeoxycholate sulfate",
    glycochenodeoxycholate_raw = "Glycochenodeoxycholate",
    phenylalanine_raw = "Phenylalanine",
    X5alphaandrostan3beta17alphadiol_raw = "5-alpha-androstan-3-beta-17-alpha-diol",
    imidazole_propionate_raw = "Imidazole propionate",
    pcresol_glucuronide_raw = "p-Cresol glucuronide",
    pcresol_sulfate_raw = "p-Cresol sulfate",
    TMAO_raw = "Trimethylamine N-oxide"
  )

  display2raw <- setNames(names(raw2display), raw2display)

  resolve_raw_col <- function(m) {
    if (is.na(m)) return(NA_character_)
    if (m %in% colnames(altbase.df)) return(m)
    if (m %in% names(display2raw)) return(display2raw[[m]])
    NA_character_
  }

  results <- list()

  # -----------------------------
  # Per-study estimates
  # -----------------------------
  for (i in seq_len(nrow(study_map_df))) {

    author_i <- study_map_df$author[i]
    metab_pos <- study_map_df$max_metab[i]
    metab_neg <- study_map_df$min_metab[i]

    df_sub <- altbase.df %>% filter(author == author_i)
    if (nrow(df_sub) == 0) next

    for (metab_raw in c(metab_neg, metab_pos)) {  # negative first, positive second

      if (is.na(metab_raw)) next

      metab_resolved <- resolve_raw_col(metab_raw)
      if (is.na(metab_resolved)) next

      x <- as.numeric(as.character(df_sub[[metab_resolved]]))
      a <- as.numeric(as.character(df_sub$anaerobe_RA))

      keep <- which(!is.na(x) & !is.na(a))
      x <- x[keep]
      a <- a[keep]

      low_idx  <- which(a < anaerobe_cutoff)
      high_idx <- which(a >= anaerobe_cutoff)

      if (length(low_idx) < min_low_n) next
      if (length(high_idx) == 0) next

      med_low  <- median(x[low_idx])
      med_high <- median(x[high_idx])

      if (med_low <= 0 || med_high <= 0) next

      ratio <- med_high / med_low
      log_ratio <- log(ratio)

      direction <- ifelse(
        ratio > 1, "Higher in HIGH anaerobe_RA",
        ifelse(ratio < 1, "Lower in HIGH anaerobe_RA", "No change")
      )

      color_group <- ifelse(metab_raw == metab_neg, "Negative", "Positive")

      results[[length(results) + 1]] <- data.frame(
        author = author_i,
        metabolite = ifelse(
          metab_resolved %in% names(raw2display),
          raw2display[[metab_resolved]],
          metab_resolved
        ),
        n_low = length(low_idx),
        n_high = length(high_idx),
        ratio = ratio,
        direction = direction,
        log_ratio = log_ratio,
        var_log_ratio = (1 / length(low_idx)) + (1 / length(high_idx)),
        color_group = color_group,
        stringsAsFactors = FALSE
      )
    }
  }

  res_df <- bind_rows(results)
  if (nrow(res_df) == 0) stop("No studies met inclusion criteria")

  # -----------------------------
  # Confidence intervals
  # -----------------------------
  res_df <- res_df %>%
    mutate(
      ci_lower = exp(log_ratio - 1.96 * sqrt(var_log_ratio)),
      ci_upper = exp(log_ratio + 1.96 * sqrt(var_log_ratio))
    )

  # -----------------------------
  # Compute anaerobe variance and order studies
  # -----------------------------
  var_df <- altbase.df %>%
    filter(author %in% res_df$author) %>%
    group_by(author) %>%
    summarise(
      anaerobe_var = var(anaerobe_RA, na.rm = TRUE),
      .groups = "drop"
    )

  # Correct factor ordering: top = lowest variance, bottom = highest variance
  ordered_authors <- var_df %>%
    arrange(anaerobe_var) %>%   # lowest first
    pull(author) %>%
    rev()                       # reverse so lowest variance is at top of plot

  plot_df <- res_df %>%
    left_join(var_df, by = "author") %>%
    mutate(
      author_factor = factor(author, levels = ordered_authors),
      y_stagger = as.numeric(author_factor) + ifelse(color_group == "Positive", 0.15, -0.15)
    )

  # -----------------------------
  # Forest plot
  # -----------------------------
  p <- ggplot(plot_df, aes(x = ratio, y = y_stagger, color = color_group)) +
    geom_point(size = 2) +
    geom_errorbarh(aes(xmin = ci_lower, xmax = ci_upper), height = 0.2) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    scale_x_log10() +
    scale_color_manual(values = c("Positive" = "#6BAED6", "Negative" = "#FC9272")) +
    theme_minimal() +
    xlab("Median Ratio (High / Low Anaerobe RA)") +
    ylab("Study") +
    labs(color = "Metabolite") +
    scale_y_continuous(
      breaks = as.numeric(factor(ordered_authors, levels = ordered_authors)),
      labels = ordered_authors
    )

  out_table <- plot_df %>%
    select(author, metabolite, n_low, n_high, ratio, direction, ci_lower, ci_upper, color_group)

  return(list(plot = p, table = out_table))
}


dual.forrest<-meta_median_ratio_forest_dual(
  altbase.df = altbase.df,
  study_map_df = study_map_df,
  anaerobe_cutoff = 0.7,
  min_low_n = 5  # include only studies with ≥5 LOW cases
)

# can output the table with dual.forrest$table --> then uploaded to prism


###########################################################################################
###########################################################################################

# FIGURE 3 E -- proportion of cases

case_ratio_plot <- function(altbase.df,
                            study_map_df,
                            anaerobe_cutoff = 0.2,
                            min_low_n = 5) {

  if (!requireNamespace("dplyr", quietly = TRUE)) stop("Install dplyr")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2")

  library(dplyr)
  library(ggplot2)

  results <- list()

  for (i in seq_len(nrow(study_map_df))) {

    author_i <- study_map_df$author[i]
    df_sub <- altbase.df %>% filter(author == author_i)
    if (nrow(df_sub) == 0) next

    a <- as.numeric(as.character(df_sub$anaerobe_RA))
    a <- a[!is.na(a)]

    n_low <- sum(a < anaerobe_cutoff)
    n_total <- length(a)

    if (n_low < min_low_n) next

    prop_low <- n_low / n_total

    results[[length(results) + 1]] <- data.frame(
      author = author_i,
      prop_low = prop_low,
      n_low = n_low,
      n_total = n_total,
      stringsAsFactors = FALSE
    )
  }

  res_df <- bind_rows(results)

  # -----------------------------
  # Explicit author order (INVERTED)
  # -----------------------------
  author_order <- rev(c(
    "Fromentin",
    "Levi",
    "Schirmer-2016",
    "Shoer",
    "Chen",
    "Schirmer-2024",
    "Fulcher",
    "Rashidi",
    "Ma",
    "Tanes"
  ))

  plot_df <- res_df %>%
    filter(author %in% author_order) %>%
    mutate(author = factor(author, levels = author_order))

  # -----------------------------
  # Plot (greyscale, no Y labels)
  # -----------------------------
  ggplot(plot_df, aes(y = author, x = prop_low)) +
    geom_col(
      width = 0.6,
      fill = "grey70",
      color = "grey30"
    ) +
    geom_text(
      aes(label = paste0(n_low, "/", n_total)),
      hjust = -0.1,
      size = 5
    ) +
    scale_x_continuous(
      labels = scales::percent_format(accuracy = 1),
      expand = expansion(mult = c(0, 0.1))
    ) +
    theme_minimal(base_size = 15) +
    ylab(NULL) +
    xlab("Proportion of Low Anaerobe RA Cases") +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}


p4 <- case_ratio_plot(
  altbase.df,
  study_map_df,
  anaerobe_cutoff = 0.7
)


# TURN ON IF WANT TO RESAVE FIGURE
# ggsave("Fig3E.pdf", p4, width=6, height=8)





















