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

# FIGURE 7B - Rashidi BINS longitudinal

library(dplyr)
library(tidyr)
library(ggplot2)

# -----------------------------
# Metabolite mapping
# -----------------------------
metab_map <- c(
  deoxycholate_raw = "Deoxycholate",
  hippurate_raw = "Hippurate",
  indolepropionate_raw = "Indole-3-propionate",
  PAG_raw = "Phenylacetylglutamine",
  phenylalanine_raw = "Phenylalanine",
  pcresol_glucuronide_raw = "p-Cresol glucuronide",
  pcresol_sulfate_raw = "p-Cresol sulfate",
  ursodeoxycholate_raw = "Ursodeoxycholate"
)

# -----------------------------
# Prepare long-format data
# -----------------------------
plot_df <- Rashidi.df %>%
  select(long_subject, long_day, enterococc_dom, all_of(names(metab_map))) %>%
  mutate(across(all_of(names(metab_map)), ~ as.numeric(as.character(.)))) %>%
  pivot_longer(
    cols = names(metab_map),
    names_to = "metabolite_raw",
    values_to = "value"
  ) %>%
  mutate(
    metabolite = metab_map[metabolite_raw],
    log_value = log10(value + 1)
  ) %>%
  filter(!is.na(log_value), !is.na(long_day))

# -----------------------------
# Patient-level domination
# -----------------------------
patient_dom <- plot_df %>%
  group_by(long_subject) %>%
  summarise(ever_dom = as.integer(any(enterococc_dom == 1)), .groups = "drop")

plot_df <- plot_df %>%
  left_join(patient_dom, by = "long_subject") %>%
  mutate(col_group = ifelse(ever_dom == 1, "Dominated", "Never Dominated"))

# -----------------------------
# Define bins
# -----------------------------
first_dom <- plot_df %>%
  filter(enterococc_dom == 1) %>%
  group_by(long_subject) %>%
  summarise(dom_day = min(long_day), .groups = "drop")

plot_df <- plot_df %>%
  left_join(first_dom, by = "long_subject") %>%
  mutate(day_rel_dom = long_day - dom_day)

plot_df <- plot_df %>%
  mutate(day_bin = case_when(
    col_group == "Never Dominated" & long_day <= 7  ~ "Week 1",
    col_group == "Never Dominated" & long_day <= 14 ~ "Week 2",
    col_group == "Never Dominated" & long_day <= 21 ~ "Week 3",
    col_group == "Never Dominated" & long_day <= 28 ~ "Week 4",
    col_group == "Dominated" & day_rel_dom <= -7 ~ "2 weeks before",
    col_group == "Dominated" & day_rel_dom <= -1 ~ "1 week before",
    col_group == "Dominated" & day_rel_dom == 0  ~ "Dominated sample",
    col_group == "Dominated" & day_rel_dom > 0   ~ "1 week after"
  ))

plot_df$day_bin <- factor(
  plot_df$day_bin,
  levels = c(
    "Week 1", "Week 2", "Week 3", "Week 4",
    "2 weeks before", "1 week before",
    "Dominated sample", "1 week after"
  )
)

# -----------------------------
# Spearman trend statistics
# -----------------------------
plot_df_stats <- plot_df %>%
  mutate(
    time_num = case_when(
      day_bin == "Week 1" ~ 1,
      day_bin == "Week 2" ~ 2,
      day_bin == "Week 3" ~ 3,
      day_bin == "Week 4" ~ 4,
      day_bin == "2 weeks before" ~ -2,
      day_bin == "1 week before" ~ -1,
      day_bin == "Dominated sample" ~ 0,
      day_bin == "1 week after" ~ 1
    )
  ) %>%
  filter(!is.na(time_num))

trend_results <- plot_df_stats %>%
  group_by(metabolite, col_group) %>%
  summarise(
    rho = cor(time_num, log_value, method = "spearman"),
    p.value = cor.test(time_num, log_value, method = "spearman")$p.value,
    .groups = "drop"
  ) %>%
  mutate(
    rho_lab = sprintf("ρ = %.3f", rho),
    p_lab = ifelse(
      p.value < 0.001,
      "p < 0.001",
      sprintf("p = %.3f", p.value)
    ),
    label = paste(rho_lab, p_lab, sep = "\n")
  )

# -----------------------------
# Reorder metabolites for plotting
# -----------------------------
metabolite_levels <- c(
  "Deoxycholate", "Ursodeoxycholate",
  "Indole-3-propionate", "Hippurate",
  "Phenylalanine", "Phenylacetylglutamine",
  "p-Cresol sulfate", "p-Cresol glucuronide"
)

plot_df$metabolite <- factor(plot_df$metabolite, levels = metabolite_levels)
trend_results$metabolite <- factor(trend_results$metabolite, levels = metabolite_levels)

# -----------------------------
# Plot
# -----------------------------
# -----------------------------
# Plot
# -----------------------------
p.fig7b <- ggplot(
  plot_df,
  aes(x = day_bin, y = log_value, fill = col_group)
) +
  geom_boxplot(
    position = position_dodge2(width = 0.8, padding = 0.2),
    outlier.shape = NA,
    linewidth = 0.5
  ) +
  geom_jitter(
    aes(color = col_group),
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
    size = 1.2,
    alpha = 0.6
  ) +
  geom_vline(
    xintercept = 4.5,
    linewidth = 0.4,
    color = "grey40"
  ) +
  geom_text(
    data = trend_results %>%
      mutate(
        rho_lab = sprintf("rho = %.3f", rho),
        p_lab = ifelse(
          p.value < 0.001,
          "p < 0.001",
          sprintf("p = %.3f", p.value)
        ),
        label = paste(rho_lab, p_lab, sep = "\n")
      ),
    aes(
      x = ifelse(col_group == "Never Dominated", 4.3, 8.15),
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 1.1,
    size = 3
  ) +
  facet_wrap(~ metabolite, scales = "free_y", ncol = 2) +
  scale_fill_manual(
    values = c(
      "Never Dominated" = "#B3CDE3",
      "Dominated" = "#FBB4AE"
    ),
    labels = c(
      "Never Dominated" = "Never Dominated",
      "Dominated" = "Enterococcal Dominated"
    )
  ) +
  scale_color_manual(
    values = c(
      "Never Dominated" = "#4A6FA5",
      "Dominated" = "#C44E52"
    ),
    labels = c(
      "Never Dominated" = "Never Dominated",
      "Dominated" = "Enterococcal Dominated"
    )
  ) +
  labs(
    x = "Sample Time Point",
    y = "Log(Metabolite + 1)",
    fill = "Patient group",
    color = "Patient group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(size = 14),
    axis.title = element_text(size = 16),
    axis.text = element_text(size = 12),
    legend.position = "bottom"
  )

# -----------------------------
# Draw plot
# -----------------------------
# p.fig7b



# ggsave("Fig7B.jpg", p.fig7b, width=8, height=10)


# outputs a table doing pairwise comparison of bins for dominated samples only
# wilcoxon rank sum

library(dplyr)
library(tidyr)

# Select Dominated only and relevant bins
dom_df <- plot_df %>%
  filter(col_group == "Dominated") %>%
  mutate(day_bin = factor(day_bin, levels = c("2 weeks before", "1 week before", "Dominated sample", "1 week after")))

# Define pairwise comparisons (only first 3 bins)
pairwise_list <- list(
  c("2 weeks before", "1 week before"),
  c("2 weeks before", "Dominated sample"),
  c("1 week before", "Dominated sample")
)

# Initialize results table
pairwise_results <- data.frame()

# Loop over metabolites
for(m in unique(dom_df$metabolite)){
  df_m <- dom_df %>% filter(metabolite == m)
  
  for(p in pairwise_list){
    x <- df_m %>% filter(day_bin == p[1]) %>% pull(log_value)
    y <- df_m %>% filter(day_bin == p[2]) %>% pull(log_value)
    
    test <- wilcox.test(x, y, exact = FALSE)
    
    pairwise_results <- rbind(pairwise_results, data.frame(
      Metabolite = m,
      Comparison = paste(p[1], "vs", p[2]),
      W_stat = round(test$statistic, 2),
      p_value = ifelse(test$p.value < 0.001, "<0.001", round(test$p.value, 3))
    ))
  }
}

# Show table -- add this to results section writing
# pairwise_results



###########################################################################################
###########################################################################################

# Supplemental FIGURE (Longitudinal Rashidi spaghetti plots)

library(dplyr)
library(tidyr)
library(ggplot2)
library(nlme)

# -----------------------------
# Metabolite name mapping
# -----------------------------
metab_map <- c(
  deoxycholate_raw = "Deoxycholate",
  hippurate_raw = "Hippurate",
  indolepropionate_raw = "Indole-3-propionate",
  PAG_raw = "Phenylacetylglutamine",
  phenylalanine_raw = "Phenylalanine",
  pcresol_glucuronide_raw = "p-Cresol glucuronide",
  pcresol_sulfate_raw = "p-Cresol sulfate",
  ursodeoxycholate_raw = "Ursodeoxycholate"
)

# -----------------------------
# Prepare long-format data with log transform
# -----------------------------
plot_df <- Rashidi.df %>%
  select(long_subject, long_day, enterococc_dom, all_of(names(metab_map))) %>%
  mutate(across(all_of(names(metab_map)), ~ as.numeric(as.character(.)))) %>%
  pivot_longer(
    cols = names(metab_map),
    names_to = "metabolite_raw",
    values_to = "value"
  ) %>%
  mutate(
    metabolite = metab_map[metabolite_raw],
    log_value = log10(value + 1)
  ) %>%
  filter(!is.na(log_value), !is.na(long_day))

# -----------------------------
# Determine patient-level domination
# -----------------------------
patient_dom <- plot_df %>%
  group_by(long_subject) %>%
  summarise(ever_dom = as.integer(any(enterococc_dom == 1)), .groups = "drop")

plot_df <- plot_df %>%
  left_join(patient_dom, by = "long_subject") %>%
  mutate(col_group = ifelse(ever_dom == 1, "Dominated", "Never Dominated"))

# -----------------------------
# Statistical analysis: extract slope and p-value from nlme::lme
# -----------------------------
stat_results <- tibble(
  metabolite = character(),
  interaction_p = numeric(),
  interaction_slope = numeric()
)

for(m in unique(plot_df$metabolite)) {
  df_met <- plot_df %>% filter(metabolite == m)
  
  mod <- lme(
    log_value ~ col_group * long_day,
    random = ~1 | long_subject,
    data = df_met,
    method = "REML"
  )
  
  # Extract fixed effects table
  ttab <- summary(mod)$tTable
  
  # Find the interaction row: usually the last one with ":long_day"
  interaction_row <- grep(":long_day", rownames(ttab))
  if(length(interaction_row) != 1) {
    stop("Cannot find interaction term for metabolite: ", m)
  }
  
  coef_slope <- ttab[interaction_row, "Value"]
  p_val <- ttab[interaction_row, "p-value"]
  
  stat_results <- stat_results %>%
    add_row(
      metabolite = m,
      interaction_p = p_val,
      interaction_slope = coef_slope
    )
}

# -----------------------------
# Merge stats for annotation
# -----------------------------
plot_df <- plot_df %>%
  left_join(stat_results, by = "metabolite")

# Compute top-right y-position for annotation per facet
annot_pos <- plot_df %>%
  group_by(metabolite) %>%
  summarise(y_pos = max(log_value, na.rm = TRUE), .groups = "drop") %>%
  left_join(stat_results, by = "metabolite")

# -----------------------------
# Spaghetti plot with log transform + annotations
# -----------------------------
spaghetti_plot <- ggplot(plot_df, aes(x = long_day, y = log_value, group = long_subject)) +
  # individual patient lines (thin, faint)
  geom_line(aes(colour = col_group), alpha = 0.2, linewidth = 0.4) +
  # group-level loess lines (thick, one per group)
  geom_smooth(
    data = plot_df,
    aes(x = long_day, y = log_value, colour = col_group, group = col_group),
    method = "loess",
    se = FALSE,
    linewidth = 1.2
  ) +
  # add p-value + interaction slope annotation
  geom_text(
    data = annot_pos,
    aes(
      x = max(plot_df$long_day),
      y = y_pos,
      label = paste0("p = ", signif(interaction_p, 3), 
                     ", slope = ", signif(interaction_slope, 3))
    ),
    inherit.aes = FALSE,
    hjust = 1.1, vjust = 1.2,
    size = 3.5
  ) +
  facet_wrap(~metabolite, ncol = 2, nrow = 4, scales = "free_y") +
  scale_colour_manual(values = c("Dominated" = "red", "Never Dominated" = "black")) +
  labs(
    x = "Day",
    y = "Log10(Metabolite + 1)",
    colour = "Patient group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 10),
    legend.position = "bottom"
  )

##### TURN ON IF WANT TO ACTUALLY SAVE THE FIGURE AGAIN

# saves the figure 
# ggsave("rashidi.long.spaghetti.pdf", spaghetti_plot, width=8, height=10)

###### ALTERNATIVE THAT SHOWS ALL METABOLITES ####

library(dplyr)
library(tidyr)
library(ggplot2)
library(nlme)

# -----------------------------
# Metabolite name mapping
# -----------------------------
metab_map <- c(
  deoxycholate_raw = "DCA",
  glycolithocholate_sulfate_raw = "GLCA sulfate",
  glycoursodeoxycholate_raw = "GUDCA",
  isoursodeoxycholate_raw = "IUDCA",
  lithocholate_raw = "LCA",
  ursodeoxycholate_raw = "UDCA",
  X3PPA_raw = "3-PPA",
  cinnamoylglycine_raw = "Cinnamoylglycine",
  hippurate_raw = "Hippurate",
  indolepropionate_raw = "I3P",
  PAG_raw = "PAG",
  glycochenodeoxycholate_gluconoride_raw = "GCDCA glucuronide",
  glycochenodeoxycholate_sulfate_raw = "GCDCA sulfate",
  glycochenodeoxycholate_raw = "GCDCA",
  phenylalanine_raw = "Phenylalanine",
  X5alphaandrostan3beta17alphadiol_raw = "5a-androstan-3b-17a-diol",
  imidazole_propionate_raw = "Imidazole-propionate",
  pcresol_glucuronide_raw = "PCG",
  pcresol_sulfate_raw = "PCS",
  TMAO_raw = "TMAO"
)

# -----------------------------
# Prepare long-format data
# -----------------------------
plot_df <- Rashidi.df %>%
  select(long_subject, long_day, enterococc_dom, all_of(names(metab_map))) %>%
  mutate(across(all_of(names(metab_map)), ~ as.numeric(as.character(.)))) %>%
  pivot_longer(
    cols = all_of(names(metab_map)),
    names_to = "metabolite_raw",
    values_to = "value"
  ) %>%
  mutate(
    metabolite = metab_map[metabolite_raw],
    log_value = log10(value + 1)
  ) %>%
  filter(!is.na(long_day))

# -----------------------------
# Drop metabolites entirely NA
# -----------------------------
valid_metabs <- plot_df %>%
  group_by(metabolite) %>%
  summarise(all_na = all(is.na(log_value)), .groups = "drop") %>%
  filter(!all_na) %>%
  pull(metabolite)

plot_df <- plot_df %>%
  filter(metabolite %in% valid_metabs, !is.na(log_value))

# -----------------------------
# Patient-level domination
# -----------------------------
patient_dom <- plot_df %>%
  group_by(long_subject) %>%
  summarise(ever_dom = as.integer(any(enterococc_dom == 1)), .groups = "drop")

plot_df <- plot_df %>%
  left_join(patient_dom, by = "long_subject") %>%
  mutate(col_group = ifelse(ever_dom == 1, "Dominated", "Never Dominated"))

# -----------------------------
# Statistical analysis (nlme)
# -----------------------------
stat_results <- tibble()

for (m in unique(plot_df$metabolite)) {
  df_met <- plot_df %>% filter(metabolite == m)
  
  mod <- lme(
    log_value ~ col_group * long_day,
    random = ~1 | long_subject,
    data = df_met,
    method = "REML"
  )
  
  ttab <- summary(mod)$tTable
  irow <- grep(":long_day", rownames(ttab))
  
  stat_results <- bind_rows(
    stat_results,
    tibble(
      metabolite = m,
      interaction_p = ttab[irow, "p-value"],
      interaction_slope = ttab[irow, "Value"]
    )
  )
}

annot_pos <- plot_df %>%
  group_by(metabolite) %>%
  summarise(
    x_pos = max(long_day),
    y_pos = max(log_value),
    .groups = "drop"
  ) %>%
  left_join(stat_results, by = "metabolite")

# -----------------------------
# Spaghetti plot (left-aligned last row)
# -----------------------------
spaghetti_plot <- ggplot(
  plot_df,
  aes(x = long_day, y = log_value, group = long_subject)
) +
  geom_line(aes(colour = col_group), alpha = 0.2, linewidth = 0.4) +
  geom_smooth(
    aes(colour = col_group, group = col_group),
    method = "loess",
    se = FALSE,
    linewidth = 1.2
  ) +
  geom_text(
    data = annot_pos,
    aes(
      x = x_pos,
      y = y_pos,
      label = paste0(
        "p = ", signif(interaction_p, 3),
        "\nslope = ", signif(interaction_slope, 3)
      )
    ),
    inherit.aes = FALSE,
    hjust = 1.05,
    vjust = 1.1,
    size = 3.3
  ) +
  facet_wrap(
    ~ metabolite,
    ncol = 4,
    nrow = 5,
    scales = "free_y"
  ) +
  scale_colour_manual(
    values = c("Dominated" = "red", "Never Dominated" = "black")
  ) +
  labs(
    x = "Day",
    y = "Log(Metabolite + 1)",
    colour = "Patient group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    strip.text = element_text(size = 11),
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 10),
    legend.position = "bottom"
  )

#ggsave("supp.fig.7.pdf", spaghetti_plot, width=12, height=10)




###########################################################################################
###########################################################################################

# FIGURE 7D -- TANES LONGITUDINAL

library(dplyr)
library(ggplot2)
library(patchwork)

# -----------------------------
# Prepare data
# -----------------------------
plot_df <- Tanes.df %>%
  select(
    long_subject,
    long_day,
    anaerobe_RA,
    shannon_raw,
    indolepropionate_raw,
    imidazole_propionate_raw,
    phenylalanine_raw
  ) %>%
  mutate(across(
    c(
      anaerobe_RA,
      shannon_raw,
      indolepropionate_raw,
      imidazole_propionate_raw
    ),
    ~ as.numeric(as.character(.))
  )) %>%
  mutate(
    day_bin = case_when(
      long_day >= 0  & long_day <= 5  ~ "0–5",
      long_day >= 6  & long_day <= 9  ~ "6–9",
      long_day >= 10 & long_day <= 15 ~ "10–15",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(day_bin))

# -----------------------------
# Significance labels
# -----------------------------
p_to_label <- function(p) {
  if (is.na(p)) "NS"
  else if (p < 0.001) "***"
  else if (p < 0.01) "**"
  else if (p < 0.05) "*"
  else "NS"
}

# -----------------------------
# Bin-wise statistics
# -----------------------------
compute_bin_stats <- function(df, yvar) {
  y <- rlang::sym(yvar)
  
  p1 <- wilcox.test(
    df %>% filter(day_bin == "0–5") %>% pull(!!y),
    df %>% filter(day_bin == "6–9") %>% pull(!!y)
  )$p.value
  
  p2 <- wilcox.test(
    df %>% filter(day_bin == "6–9") %>% pull(!!y),
    df %>% filter(day_bin == "10–15") %>% pull(!!y)
  )$p.value
  
  p3 <- wilcox.test(
    df %>% filter(day_bin == "0–5") %>% pull(!!y),
    df %>% filter(day_bin == "10–15") %>% pull(!!y)
  )$p.value
  
  tibble(
    label = c(
      p_to_label(p1),
      p_to_label(p2),
      p_to_label(p3)
    )
  )
}

# -----------------------------
# Plot function
# -----------------------------
make_plot <- function(df, yvar, ylab, scale_factor = 1) {

  # compute y values
  df <- df %>%
    mutate(y_plot = .data[[yvar]] / scale_factor) %>%
    filter(is.finite(y_plot))

  # compute significance labels
  stats <- compute_bin_stats(df, "y_plot")
  y_max <- max(df$y_plot, na.rm = TRUE)

  stat_df <- tibble(
    x    = c(2.5, 8, 2.5),
    xend = c(8, 12.5, 12.5),
    y    = y_max * c(1.10, 1.22, 1.38),
    label = stats$label
  )

  # build plot
  ggplot(df, aes(long_day, y_plot, group = long_subject)) +
    # spaghetti lines
    geom_line(alpha = 0.25, linewidth = 0.4) +
    
    # significance brackets
    geom_segment(
      data = stat_df,
      aes(x = x, xend = xend, y = y, yend = y),
      inherit.aes = FALSE
    ) +
    geom_text(
      data = stat_df,
      aes(x = (x + xend)/2, y = y, label = label),
      vjust = -0.4,
      size = 4,
      inherit.aes = FALSE
    ) +
    
    # smooth + CI on top, pastel blue CI
    geom_smooth(
      aes(group = 1),
      method = "loess",
      se = TRUE,
      linewidth = 1.2,
      fill = "#A6CEE3",   # pastel blue
      colour = "black"
    ) +
    
    # y scale with oob_keep
    scale_y_continuous(
      expand = expansion(mult = c(0.02, 0.26)),
      oob = scales::oob_keep
    ) +
    
    # axis labels
    labs(
      x = "Day",
      y = ylab
    ) +
    
    # theme
    theme_bw(base_size = 12)
}


# -----------------------------
# Prepare wide-format data with day_bin
# -----------------------------
wide_df <- Tanes.df %>%
  select(
    long_subject,
    long_day,
    anaerobe_RA,
    shannon_raw,
    indolepropionate_raw,
    imidazole_propionate_raw,
    phenylalanine_raw
  ) %>%
  mutate(across(
    c(anaerobe_RA, shannon_raw, indolepropionate_raw, imidazole_propionate_raw, phenylalanine_raw),
    ~ as.numeric(as.character(.))
  )) %>%
  mutate(
    day_bin = case_when(
      long_day >= 0  & long_day <= 5  ~ "0–5",
      long_day >= 6  & long_day <= 9  ~ "6–9",
      long_day >= 10 & long_day <= 15 ~ "10–15",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(day_bin))


# -----------------------------
# Create plots
# -----------------------------

p_anaerobe <- make_plot(
  plot_df,
  "anaerobe_RA",
  "Anaerobe relative abundance"
) +
  scale_y_continuous(
    labels = function(x) ifelse(x <= 1, x, ""),  # keep tick labels ≤ 1
    oob = scales::oob_keep
  )

# Nudge significance brackets down a tiny bit
p_anaerobe <- p_anaerobe +
  geom_segment(
    data = stat_df %>% mutate(y = y * 0.97),  # lower by 3%
    aes(x = x, xend = xend, y = y, yend = y),
    inherit.aes = FALSE
  ) +
  geom_text(
    data = stat_df %>% mutate(y = y * 0.97),
    aes(x = (x + xend)/2, y = y, label = label),
    vjust = -0.4,
    size = 4,
    inherit.aes = FALSE
  )


p_shannon <- make_plot(wide_df, "shannon_raw", "Shannon diversity")
p_indole <- make_plot(wide_df, "indolepropionate_raw",
                      expression(paste("Indole-3-propionate (", "\u00D7", "10"^7, ")")),
                      scale_factor = 1e7)
p_imidazole <- make_plot(wide_df, "imidazole_propionate_raw", "Imidazole-propionate")
p_phenyl <- make_plot(wide_df, "phenylalanine_raw",
                      expression(paste("Phenylalanine (", "\u00D7", "10"^8, ")")),
                      scale_factor = 1e8)




# -----------------------------
# Combine 2x2
# -----------------------------
library(patchwork)

# Top row: two plots centered with small spacers
top_row <- plot_spacer() | p_anaerobe | p_shannon | plot_spacer()

# Combine with relative widths: spacers smaller
top_row <- top_row + plot_layout(widths = c(0.5, 1, 1, 0.5))

# Bottom row: three plots, equal widths
bottom_row <- p_indole | p_imidazole | p_phenyl

# Combine top and bottom
p.fig7d <- top_row / bottom_row + 
  plot_layout(heights = c(1, 1))  # equal row heights

              
# p.fig7d

##### TURN ON IF WANT TO ACTUALLY SAVE THE FIGURE AGAIN

# saves the figure 
# ggsave("Fig7D.pdf", p.fig7d, width=8, height=6)





















