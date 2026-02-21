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

# END OF DATAFRAME PROCESSING -- all df should be available in global environment

###########################################################################################

# supplemental figure S2 - shows anaerobe RA and shannon for each study

###########################################################################################
###########################################################################################


library(dplyr)
library(ggplot2)
library(gridExtra)
library(patchwork)
library(RColorBrewer)
library(grid)

# -----------------------------
# Study-level summaries (MEDIAN ordering)
# -----------------------------
study_summary <- altbase.df %>%
  group_by(author) %>%
  summarise(
    n = n(),
    median_anaerobe = median(anaerobe_RA, na.rm = TRUE),
    mean_shannon = mean(shannon_raw, na.rm = TRUE),
    mean_anaerobe = mean(anaerobe_RA, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(median_anaerobe)

study_order <- study_summary$author

altbase.df$author <- factor(altbase.df$author, levels = study_order)
study_summary$author <- factor(study_summary$author, levels = study_order)

label_studies <- c("Gershuni", "Riwes", "Zeybel")

# -----------------------------
# Pastel palette
# -----------------------------
base_pastel <- brewer.pal(8, "Pastel2")
pastel_cols <- setNames(
  colorRampPalette(base_pastel)(length(study_order)),
  study_order
)

# -----------------------------
# TOP LEFT: Anaerobe RA boxplot
# -----------------------------
p_anaerobe <- ggplot(
  altbase.df,
  aes(x = author, y = anaerobe_RA, fill = author)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85) +
  geom_jitter(
    width = 0.15,
    size = 0.8,
    shape = 21,
    fill = "grey35",
    color = "black",
    stroke = 0.25,
    alpha = 0.7
  ) +
  scale_fill_manual(values = pastel_cols) +
  labs(x = NULL, y = "Anaerobe relative abundance") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# -----------------------------
# TOP RIGHT: Shannon boxplot
# -----------------------------
p_shannon <- ggplot(
  altbase.df,
  aes(x = author, y = shannon_raw, fill = author)
) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85) +
  geom_jitter(
    width = 0.15,
    size = 0.8,
    shape = 21,
    fill = "grey35",
    color = "black",
    stroke = 0.25,
    alpha = 0.7
  ) +
  scale_fill_manual(values = pastel_cols) +
  labs(x = NULL, y = "Shannon diversity index") +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

# -----------------------------
# BOTTOM LEFT: Bubble scatter
# -----------------------------
p_scatter <- ggplot(
  study_summary,
  aes(x = mean_shannon, y = mean_anaerobe, size = n)
) +
  geom_point(
    shape = 21,
    fill = "#9ecae1",
    color = "#6baed6",
    alpha = 0.7
  ) +
  geom_text(
    data = study_summary %>%
      filter(as.character(author) %in% label_studies),
    aes(label = author),
    size = 2,
    vjust = 1.9   # ONLY CHANGE: moved further DOWN
  ) +
  scale_size_area(max_size = 13) +
  labs(
    x = "Mean Shannon diversity index",
    y = "Mean anaerobe relative abundance",
    size = "Patients (n)"
  ) +
  theme_bw()

# -----------------------------
# BOTTOM RIGHT: Compact table
# -----------------------------
table_df <- data.frame(
  Study = c("Gershuni", "Riwes", "Zeybel"),
  `Anaerobe RA\n(calc)` = c("0.95", "0.91", "0.98"),
  `SDI\n(calc)` = c("2.15", "2.36", "1.65"),
  `SDI\n(reported)` = c("~1.9", "~2.5", "Not reported"),
  `Anaerobe RA\n(reported)` = c("Not reported", "Not reported", "~0.95"),
  check.names = FALSE
)

table_grob <- tableGrob(
  table_df,
  rows = NULL,
  widths = unit(c(1.7, 1.1, 1.1, 1.3, 1.5), "cm"),
  theme = ttheme_default(
    core = list(fontsize = 4),      # ONLY CHANGE: smaller font
    colhead = list(fontsize = 4, fontface = "bold")
  )
)

p_table <- ggplot() +
  annotation_custom(table_grob) +
  theme_void()

# -----------------------------
# Final 4-panel figure
# -----------------------------
supp.fig.s2 <- (p_anaerobe | p_shannon) /
                (p_scatter | p_table)

#ggsave("Supp.FigS2.pdf", supp.fig.s2, width = 12, height=9)


###########################################################################################

# -----------------------------
# Histogram of Anaerobe RA by group
# -----------------------------
# Create a grouping variable
altbase.df$anaerobe_group <- ifelse(altbase.df$anaerobe_RA < 0.7, "< 0.7", "> 0.7")

# Make the histogram
p_hist <- ggplot(altbase.df, aes(x = anaerobe_RA, fill = anaerobe_group)) +
  geom_histogram(position = "identity", alpha = 0.6, bins = 30, color = "black") +
  scale_fill_manual(values = c("< 0.7" = "#1f78b4", "> 0.7" = "#e31a1c")) +
  labs(
    x = "Anaerobe relative abundance",
    y = "Count",
    fill = "Anaerobe RA group"
  ) +
  theme_bw() +
  theme(
    legend.position = "top"
  )

# Print to check
p_hist

# -----------------------------
# Boxplots of Anaerobe RA by group (exclude NA)
# -----------------------------
p_box_group <- altbase.df %>%
  filter(!is.na(anaerobe_RA)) %>%  # remove NA values
  mutate(anaerobe_group = ifelse(anaerobe_RA < 0.7, "< 0.7", "> 0.7")) %>%  # create group
  ggplot(aes(x = anaerobe_group, y = anaerobe_RA, fill = anaerobe_group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85) +
  geom_jitter(
    width = 0.15,
    size = 1,
    shape = 21,
    fill = "grey35",
    color = "black",
    stroke = 0.25,
    alpha = 0.7
  ) +
  scale_fill_manual(values = c("< 0.7" = "#1f78b4", "> 0.7" = "#e31a1c")) +
  labs(
    x = "Anaerobe RA group",
    y = "Anaerobe relative abundance",
    fill = "Group"
  ) +
  theme_bw() +
  theme(
    legend.position = "none"
  )

# Print to check
p_box_group

library(dplyr)
library(ggplot2)

# -----------------------------
# Prepare data (exclude NAs)
# -----------------------------
altbase.df_hist <- altbase.df %>%
  filter(!is.na(anaerobe_RA)) %>%   # remove NAs
  mutate(
    anaerobe_group = ifelse(anaerobe_RA < 0.7, "< 0.7", "> 0.7")
  )

# -----------------------------
# Define bin edges with 0.7 as boundary
# Extend max slightly to include max value
# -----------------------------
all_breaks <- c(seq(0, 0.7, by = 0.05), seq(0.7, 1.01, by = 0.05)[-1])

# -----------------------------
# Compute counts and proportions per group
# -----------------------------
hist_df <- altbase.df_hist %>%
  mutate(bin = cut(
    anaerobe_RA,
    breaks = all_breaks,
    include.lowest = TRUE,
    right = FALSE
  )) %>%
  group_by(anaerobe_group, bin) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(anaerobe_group) %>%
  mutate(prop = count / sum(count)) %>%
  filter(!is.na(bin))  # remove any leftover NA bins

# -----------------------------
# Plot histogram
# -----------------------------
p_hist_group_prop <- ggplot(hist_df, aes(x = bin, y = prop, fill = anaerobe_group)) +
  geom_bar(stat = "identity", color = "black", alpha = 0.6, position = "identity") +
  scale_fill_manual(values = c("< 0.7" = "#1f78b4", "> 0.7" = "#e31a1c")) +
  labs(
    x = "Anaerobe relative abundance",
    y = "Proportion of group",
    fill = "Anaerobe RA group"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "top"
  )

p_hist_group_prop

library(patchwork)

# Combine figure
supp.fig.s2.v2 <- (p_anaerobe | p_shannon) /          # Top row
               (p_scatter | p_hist_group_prop) /   # Middle row
               p_table +                            # Bottom row, full width
               plot_layout(heights = c(1, 1, 0.5))  # adjust row heights

# Print combined figure
#supp.fig.s2.v2


#ggsave("Supp.FigS2.v2.pdf", supp.fig.s2, width = 12, height=12)



###########################################################################################

# supplement s8 -- longitudinal dynamics in rashidi

library(dplyr)
library(ggplot2)
library(mgcv)

Rashidi.df %>%
  filter(!is.na(anaerobe_RA), !is.na(long_day)) %>%
  
  # subject-level "ever dominated"
  group_by(long_subject) %>%
  mutate(
    ever_dom = ifelse(any(enterococc_dom == 1), 1, 0)
  ) %>%
  ungroup() %>%
  
  mutate(
    ever_dom = factor(
      ever_dom,
      levels = c(0, 1),
      labels = c("Never dominated", "Ever dominated")
    )
  ) %>%
  
  ggplot(aes(x = long_day, y = anaerobe_RA, color = ever_dom)) +

  # scatter points
  geom_point(
    size = 1.8,
    alpha = 0.65
  ) +

  # overall GAM smooth
  geom_smooth(
    aes(group = 1),
    method = "gam",
    formula = y ~ s(x, k = 6),
    se = TRUE,
    color = "black",
    fill = "#B3CDE3",
    linewidth = 1.2
  ) +

  scale_color_manual(
    values = c(
      "Never dominated" = "#4A6FA5",
      "Ever dominated"  = "#C44E52"
    )
  ) +

  scale_y_continuous(
    limits = c(0, 1),
    expand = expansion(mult = c(0.02, 0.08))
  ) +

  labs(
    x = "Day",
    y = "Anaerobe relative abundance",
    color = "Enterococcus status"
  ) +

  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 16),
    axis.text  = element_text(size = 13),
    legend.position = "bottom"
  )

###########################################################################################
###########################################################################################

# supplemental figure to create rashidi chronological trend figure

###########################################################################################
###########################################################################################
 
## NEW FOLDER REQUIRED ## metabolites/Rashidi

rashidi.df <- read.csv("AML_master.csv")



library(dplyr)
library(ggplot2)
library(mgcv)
library(ggnewscale)

plot_df <- rashidi.df %>%
  filter(!is.na(anaerobe_RA), !is.na(long_day)) %>%
  group_by(long_subject) %>%
  mutate(
    abx_start = as.numeric(abx.start),
    abx_end   = as.numeric(abx.end),
    
    # categorize exposure
    abx_group = case_when(
      is.na(abx_start) & is.na(abx_end) | long_day < abx_start ~ "Pre/No abx",
      long_day >= abx_start & long_day <= abx_end ~ "During abx",
      long_day > abx_end ~ "Post-abx"
    ),
    
    # compute days of exposure or days since end
    days_value = case_when(
      abx_group == "During abx" ~ long_day - abx_start + 1,
      abx_group == "Post-abx"   ~ long_day - abx_end,
      TRUE ~ NA_real_
    )
  ) %>%
  ungroup()

# Plot
ggplot() +

  # Pre/No abx points
  geom_point(
    data = subset(plot_df, abx_group == "Pre/No abx"),
    aes(x = long_day, y = anaerobe_RA),
    color = "#4D4D4D",  # darker grey
    size = 2.5
  ) +

  # new color scale for During abx
  ggnewscale::new_scale_color() +
  geom_point(
    data = subset(plot_df, abx_group == "During abx"),
    aes(x = long_day, y = anaerobe_RA, color = days_value),
    size = 2.5
  ) +
  scale_color_gradient(
    low = "#FED976",   # pastel yellow
    high = "#FC4E2A",  # saturated red
    name = "Days on\nAnti-Anaerobic Abx",
    guide = guide_colorbar(
      barwidth = 1,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.2,
      label.position = "right",
      label.hjust = 0.2,
      label.theme = element_text(size = 8),   # 50% smaller
      title.theme = element_text(size = 6)
    )
  ) +

  # new color scale for Post-abx
  ggnewscale::new_scale_color() +
  geom_point(
    data = subset(plot_df, abx_group == "Post-abx"),
    aes(x = long_day, y = anaerobe_RA, color = days_value),
    size = 2.5
  ) +
  scale_color_gradient(
    low = "#67A9CF",   # blue
    high = "#1A9850",  # green
    name = "Days after\nAnti-Anaerobic Abx",
    guide = guide_colorbar(
      barwidth = 1,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.2,
      label.position = "right",
      label.hjust = 0.2,
      label.theme = element_text(size = 8),   # 50% smaller
      title.theme = element_text(size = 6)
    )
  ) +

  # GAM smooth over all samples
  geom_smooth(
    data = plot_df,
    aes(x = long_day, y = anaerobe_RA),
    method = "gam",
    formula = y ~ s(x, k = 6),
    se = TRUE,
    color = "black",
    fill = "#B3CDE3",
    linewidth = 1.2
  ) +

  # Y-axis
  scale_y_continuous(limits = c(0, 1), expand = expansion(mult = c(0.02, 0.08))) +

  # Labels
  labs(
    x = "Day Relative to D1 of Chemotherapy",
    y = "Anaerobe Relative Abundance"
  ) +

  # Theme
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 16),
    axis.text  = element_text(size = 13),
    legend.position = "right"
  )



p.supp.figS8A <- ggplot() +

  # Pre/No abx points (lighter grey + legend entry)
  geom_point(
    data = subset(plot_df, abx_group == "Pre/No abx"),
    aes(x = long_day, y = shannon_raw, color = "No Anti-Anaerobic Abx"),
    size = 2.5
  ) +
  scale_color_manual(
    values = c("No Anti-Anaerobic Abx" = "#BDBDBD"),
    name = NULL,
    guide = guide_legend(order = 3)
  ) +

  # Reset color scale
  ggnewscale::new_scale_color() +

  # During abx
  geom_point(
    data = subset(plot_df, abx_group == "During abx"),
    aes(x = long_day, y = shannon_raw, color = days_value),
    size = 2.5
  ) +
  scale_color_gradient(
    low = "#FED976",
    high = "#FC4E2A",
    name = "Days on\nAnti-Anaerobic Abx",
    guide = guide_colorbar(
      order = 1,
      barwidth = 1,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.5,
      label.position = "right",
      label.hjust = 0.5,
      label.theme = element_text(size = 10),
      title.theme = element_text(size = 12)
    )
  ) +

  # Reset color scale
  ggnewscale::new_scale_color() +

  # Post-abx
  geom_point(
    data = subset(plot_df, abx_group == "Post-abx"),
    aes(x = long_day, y = shannon_raw, color = days_value),
    size = 2.5
  ) +
  scale_color_gradient(
    low = "#67A9CF",
    high = "#1A9850",
    name = "Days after\nAnti-Anaerobic Abx",
    guide = guide_colorbar(
      order = 2,
      barwidth = 1,
      barheight = 10,
      title.position = "top",
      title.hjust = 0.5,
      label.position = "right",
      label.hjust = 0.5,
      label.theme = element_text(size = 10),
      title.theme = element_text(size = 12)
    )
  ) +

  # GAM smooth
  geom_smooth(
    data = plot_df,
    aes(x = long_day, y = shannon_raw),
    method = "gam",
    formula = y ~ s(x, k = 6),
    se = TRUE,
    color = "black",
    fill = "#B3CDE3",
    linewidth = 1.2
  ) +

  # Labels
  labs(
    x = "Day Relative to D1 of Chemotherapy",
    y = "Shannon Diversity"
  ) +

  # Theme
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 16),
    axis.text  = element_text(size = 13),
    legend.position = "right"
  )

# p.supp.figS8A


library(dplyr)
library(ggplot2)
library(tidyr)

# -----------------------------
# Prepare averaged stacked bar data
# -----------------------------
stacked_df <- rashidi.df %>%
  select(long_day, anaerobe_RA, notanaerobe_RA) %>%
  mutate(
    anaerobe_RA = as.numeric(anaerobe_RA),
    notanaerobe_RA = as.numeric(notanaerobe_RA),
    other = 1 - (anaerobe_RA + notanaerobe_RA),
    other = ifelse(other < 0, 0, other),  # ensure non-negative
    
    # dynamic 5-day bins
    day_bin = paste0(floor(long_day / 5) * 5, "-", floor(long_day / 5) * 5 + 4)
  ) %>%
  pivot_longer(
    cols = c("anaerobe_RA", "notanaerobe_RA", "other"),
    names_to = "taxa",
    values_to = "fraction"
  ) %>%
  group_by(day_bin, taxa) %>%
  summarise(mean_fraction = mean(fraction, na.rm = TRUE), .groups = "drop") %>%
  # order bins by numeric start day
  mutate(
    day_bin = factor(day_bin, levels = unique(day_bin[order(as.numeric(sub("-.*", "", day_bin)))])),
    start_day = as.numeric(sub("-.*", "", day_bin)),
    end_day   = as.numeric(sub(".*-", "", day_bin)),
    mid_day   = (start_day + end_day) / 2
  )

# -----------------------------
# Right panel: stacked bar plot
# -----------------------------
p.supp.figS8B <- ggplot(stacked_df, aes(x = mid_day, y = mean_fraction, fill = taxa)) +
  geom_col(width = 4) +  # wider bars
  scale_fill_manual(
    values = c(
      "anaerobe_RA" = "#A6CEE3",      # pastel blue
      "notanaerobe_RA" = "#FDBF6F",   # pastel orange
      "other" = "#B2DF8A"             # pastel green
    ),
    labels = c("Anaerobes", "Non-anaerobes", "Other")
  ) +
  scale_x_continuous(
    breaks = stacked_df$mid_day,
    labels = stacked_df$day_bin,
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(
    x = "Day Relative to D1 of Chemotherapy",
    y = "Mean Relative Abundance",
    fill = NULL
  ) +
  theme_bw(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.title = element_text(size = 16),
    axis.text.x  = element_text(size = 13, angle = 45, hjust = 1),  # angled X-axis
    axis.text.y  = element_text(size = 13),                          # horizontal Y-axis
    legend.position = "right",                                       # legend on the right
    legend.text = element_text(size = 12)
  )

# -----------------------------
# Display figure
# -----------------------------
# p.supp.figS8B


library(patchwork)

# Wrap plots in wrap_plots to avoid ggnewscale issues
p.supp.figS8 <- patchwork::wrap_plots(
  p.supp.figS8A, 
  p.supp.figS8B,
  nrow = 1,
  widths = c(1, 1)  # left panel normal, right panel wider
) +
  plot_annotation(tag_levels = "A")

# Display
# p.supp.figS8

# ggsave("Supp.FigS8.pdf", p.supp.figS8, width=12, height=7)


###########################################################################################
###########################################################################################

# SUPPLEMENTAL FIGURE using alanine for sensitivity analysis with alanine


###########################################################################################
###########################################################################################

# first upload and process dataframe that contains alanine

process_master_dataframe("master.file.v2.csv", exclude_author = "Kordy")

# takes a df and outputs a new dataframe with metabolites normalized
# to the average of a specified amino acid (e.g., histidine or alanine)
normalize_metabolites_by_aa <- function(df, aa.col) {

  metabolite.cols <- c(
    "X3PPA_raw", "X5alphaandrostan3beta17alphadiol_raw", "cinnamoylglycine_raw",
    "deoxycholate_raw", "glycochenodeoxycholate_gluconoride_raw",
    "glycochenodeoxycholate_sulfate_raw", "glycochenodeoxycholate_raw",
    "glycolithocholate_sulfate_raw", "glycolithocholate_raw",
    "glycoursodeoxycholate_raw", "hippurate_raw", "hyodeoxycholate_raw",
    "imidazole_propionate_raw", "indolepropionate_raw", "isoursodeoxycholate_raw",
    "lithocholate_raw", "pcresol_glucuronide_raw", "pcresol_sulfate_raw",
    "PAG_raw", "phenylalanine_raw", "TMAO_raw", "ursodeoxycholate_raw",
    "cholate_raw", "chenodeoxycholate_raw", "tryptophan_raw",
    "tyrosine_raw"
  )

  # Coerce denominator to numeric ONCE
  df[[aa.col]] <- as.numeric(as.character(df[[aa.col]]))

  # Keep only rows with usable denominator and ≥1 metabolite
  complete.df <- df[
    !is.na(df[[aa.col]]) &
      rowSums(!is.na(df[, metabolite.cols])) > 0,
  ]

  norm.list <- list()
  included.authors <- c()
  excluded.authors <- c()

  for (auth in unique(complete.df$author)) {

    study.df <- subset(complete.df, author == auth)

    # Ensure metabolites numeric
    study.df[, metabolite.cols] <- lapply(
      study.df[, metabolite.cols],
      function(x) as.numeric(as.character(x))
    )

    aa.avg <- mean(study.df[[aa.col]], na.rm = TRUE)

    if (!is.na(aa.avg) && !is.nan(aa.avg)) {

      normalized.metabs <- study.df[, metabolite.cols] / aa.avg
      colnames(normalized.metabs) <- paste0(colnames(normalized.metabs), "_norm")

      norm.list[[auth]] <- cbind(
        study.df[, !(colnames(study.df) %in% metabolite.cols)],
        normalized.metabs
      )

      included.authors <- c(included.authors, auth)

    } else {
      excluded.authors <- c(excluded.authors, auth)
    }
  }

  final.df <- do.call(rbind, norm.list)

  message("Included authors: ", paste(included.authors, collapse = ", "))
  message("Excluded authors (no usable ", aa.col, "): ",
          paste(excluded.authors, collapse = ", "))

  return(final.df)
}


ala.altbase.df <- normalize_metabolites_by_aa(altbase.df, "alanine_raw")


###########################################################################################

# now run code to create ROC curves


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



ala.IUDCA.TMAO.ROC <- predict_anaerobe_metrics(
  ala.altbase.df,
  "isoursodeoxycholate_raw_norm",
  "TMAO_raw_norm",
  cutoff = 0.7,
  transform = TRUE,
  n_boot = 500
)

#ala.IUDCA.TMAO.ROC$metrics_table       # Table of AUC, Sens, Spec, Accuracy, PPV, NPV with 95% CI
#ala.IUDCA.TMAO.ROC$confusion_matrix   # Confusion matrix
#ala.IUDCA.TMAO.ROC$roc_plot           # ROC curve with 95% CI ribbon



ala.phenyl.GLCA.ROC <- predict_anaerobe_metrics(
  ala.altbase.df,
  "phenylalanine_raw_norm",
  "glycolithocholate_raw_norm",
  cutoff = 0.7,
  transform = TRUE,
  n_boot = 500
)

#ala.phenyl.GLCA.ROC$metrics_table       # Table of AUC, Sens, Spec, Accuracy, PPV, NPV with 95% CI
#ala.phenyl.GLCA.ROC$confusion_matrix   # Confusion matrix
#ala.phenyl.GLCA.ROC$roc_plot  


#ggsave("Supp.Fig5B.pdf", ala.IUDCA.TMAO.ROC$roc_plot, width=6, height=6)
#ggsave("Supp.Fig5C.pdf", ala.phenyl.GLCA.ROC$roc_plot , width=6, height=6)


###########################################################################################
###########################################################################################

# Supplemental FIGURE -- ROC curves for all individual metabolites

library(dplyr)
library(ggplot2)
library(pROC)
library(patchwork)
library(tidyr)

# -----------------------------
# Metabolite mapping
# -----------------------------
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
# ROC plotting function with CI for AUC
# -----------------------------
get_roc_plot <- function(x, y, metab_name){
  # skip if too few low-class samples
  if(sum(y == 1) < 5) return(ggplot() + ggtitle(paste0(metab_name, " (too few low-class)")) + theme_void())
  if(length(unique(x[!is.na(x)])) < 2) return(ggplot() + ggtitle(paste0(metab_name, " (no variability)")) + theme_void())
  
  roc_obj <- tryCatch(roc(y, x, quiet = TRUE), error = function(e) NULL)
  if(is.null(roc_obj)) return(ggplot() + ggtitle(paste0(metab_name, " (failed)")) + theme_void())
  
  # AUC and 95% CI
  auc_val <- auc(roc_obj)
  auc_ci <- ci.auc(roc_obj)
  
  # Confidence interval for ROC curve itself
  ci_df <- ci.se(roc_obj, specificities = seq(0, 1, 0.01))
  ci_plot <- data.frame(
    specificity = rev(attr(ci_df, "specificities")),
    sensitivity_lower = rev(ci_df[,1]),
    sensitivity_upper = rev(ci_df[,3])
  )
  
  roc_plot_df <- data.frame(
    specificity = rev(roc_obj$specificities),
    sensitivity = rev(roc_obj$sensitivities)
  )
  
  # Subtitle with AUC + 95% CI
  auc_text <- paste0("AUC = ", round(auc_val,3),
                     " (95% CI: ", round(auc_ci[1],3), "-", round(auc_ci[3],3), ")")
  
  ggplot() +
    # shaded ROC confidence band
    geom_ribbon(data = ci_plot, aes(x = 1 - specificity, ymin = sensitivity_lower, ymax = sensitivity_upper),
                fill = "#AEC6CF", alpha = 0.3) +
    # ROC line
    geom_line(data = roc_plot_df, aes(x = 1 - specificity, y = sensitivity), color = "#1F77B4", size = 1.2) +
    # diagonal null line
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "grey50") +
    labs(
      x = "1 - Specificity",
      y = "Sensitivity",
      title = metab_name,
      subtitle = auc_text
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 10),
      axis.title = element_text(face = "bold"),
      panel.grid = element_blank()
    )
}

# -----------------------------
# Generate ROC plots for all metabolites
# -----------------------------
roc_plots <- lapply(existing_metabs, function(m){
  df_plot <- his.altbase.df %>%
    mutate(anaerobe_low = ifelse(anaerobe_RA < 0.7, 1, 0)) %>%
    mutate(m_val = as.numeric(as.character(.data[[m]]))) %>%
    select(anaerobe_low, m_val) %>%
    drop_na()
  
  get_roc_plot(df_plot$m_val, df_plot$anaerobe_low, metab_map_norm[[m]])
})

# -----------------------------
# Fill grid to 6x4 (24 plots)
# -----------------------------
n_total <- 24
if(length(roc_plots) < n_total){
  n_empty <- n_total - length(roc_plots)
  empty_plots <- replicate(n_empty, ggplot() + theme_void(), simplify = FALSE)
  roc_plots <- c(roc_plots, empty_plots)
}

# Combine and display
final_roc_plot <- wrap_plots(roc_plots, ncol = 6)
#final_roc_plot


##### TURN ON IF WANT TO ACTUALLY SAVE THE FIGURE AGAIN

# saves the figure 
# ggsave("All_AUC_curves.pdf", final_roc_plot, width=20, height=20)





###########################################################################################
###########################################################################################












