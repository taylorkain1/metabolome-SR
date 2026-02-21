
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

# FIGURE 4 -- Shapes of metabolites

# want to create figure from altbase.df showing only specific studies and specific metabolites
# studies -- 4 with the largest variance in anaerobe RA
  # fulcher, rashidi, ma, tanes
# metabolites -- spearman > 0.4 in at least one of these studies and included in at least 2 studies
  # indole-3-propionate (schirmer-2016, fulcher, rashidi, ma, tanes)
  # p-cresol-glucuronide (schirmer-2016, fulcher, rashidi)
  # p-cresol-sulfate (schirmer-2016, fulcher, rashidi)
  # PAG (schirmer-2016, fulcher, rashidi, ma)
  # deoxycholate (schirmer-2016, fulcher, rashidi, ma)
  # hippurate (schirmer-2016, fulcher, rashidi, ma)
  # phenylalanine (schirmer-2016, fulcher, rashidi, ma, tanes)
  # ursodeoxycholate (fulcher, rashidi)

library(dplyr)
library(tidyr)
library(ggplot2)
library(purrr)

# -----------------------------
# Metabolite mapping (abbreviations)
# -----------------------------
metab_map <- c(
  deoxycholate_raw        = "DCA",
  ursodeoxycholate_raw    = "UDCA",
  indolepropionate_raw    = "I3P",
  hippurate_raw           = "Hippurate",
  phenylalanine_raw       = "Phenylalanine",
  pcresol_sulfate_raw     = "PCS",
  pcresol_glucuronide_raw = "PCG",
  PAG_raw                 = "PAG"
)

# -----------------------------
# Study–metabolite combinations
# -----------------------------
keep_map <- tibble::tribble(
  ~metabolite, ~author,
  "I3P",  c("Fulcher","Rashidi","Ma","Tanes"),
  "PCG",  c("Fulcher","Rashidi","Schirmer-2016"),
  "PCS",  c("Fulcher","Rashidi","Schirmer-2016"),
  "PAG",  c("Fulcher","Rashidi","Ma","Schirmer-2016"),
  "DCA",  c("Fulcher","Rashidi","Ma","Schirmer-2016"),
  "Hippurate", c("Fulcher","Rashidi","Ma","Schirmer-2016"),
  "Phenylalanine", c("Fulcher","Rashidi","Ma","Tanes","Schirmer-2016"),
  "UDCA", c("Fulcher","Rashidi")
) %>%
  unnest(author)

# -----------------------------
# Prepare long-format plotting data
# -----------------------------
plot_df <- altbase.df %>%
  mutate(
    author = recode(
      author,
      fulcher  = "Fulcher",
      rashidi  = "Rashidi",
      ma       = "Ma",
      tanes    = "Tanes",
      schirmer = "Schirmer-2016"
    )
  ) %>%
  mutate(across(all_of(names(metab_map)), as.numeric)) %>%  # <<< FIX
  select(author, anaerobe_RA, all_of(names(metab_map))) %>%
  pivot_longer(
    cols = names(metab_map),
    names_to = "metabolite_raw",
    values_to = "value"
  ) %>%
  mutate(metabolite = metab_map[metabolite_raw]) %>%
  filter(!is.na(value), !is.na(anaerobe_RA)) %>%
  inner_join(keep_map, by = c("metabolite", "author")) %>%
  group_by(author, metabolite) %>%
  mutate(
    value_z = as.numeric(scale(value)),
    mean_value_z = mean(value_z)
  ) %>%
  ungroup() %>%
  mutate(
    author = factor(author,
                    levels = c("Schirmer-2016", "Fulcher", "Rashidi", "Ma", "Tanes")),
    metabolite = factor(metabolite,
                        levels = c("DCA","UDCA","I3P","Hippurate",
                                   "Phenylalanine","PCS","PCG","PAG"))
  )


# -----------------------------
# Panel-specific lines
# -----------------------------
line_df <- plot_df %>%
  distinct(author, metabolite, mean_value_z)

vline_df <- plot_df %>%
  distinct(author, metabolite) %>%
  mutate(xintercept = 0.7)

# -----------------------------
# Quadrant percentages
# -----------------------------
quad_df <- plot_df %>%
  mutate(
    quad = case_when(
      anaerobe_RA < 0.7 & value_z < mean_value_z  ~ "LL",
      anaerobe_RA < 0.7 & value_z >= mean_value_z ~ "UL",
      anaerobe_RA >= 0.7 & value_z < mean_value_z ~ "LR",
      TRUE                                       ~ "UR"
    )
  ) %>%
  count(author, metabolite, quad) %>%
  group_by(author, metabolite) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup() %>%
  mutate(
    x = ifelse(quad %in% c("LL","UL"),
               min(plot_df$anaerobe_RA, na.rm = TRUE),
               max(plot_df$anaerobe_RA, na.rm = TRUE)),
    y = ifelse(quad %in% c("UL","UR"),
               max(plot_df$value_z, na.rm = TRUE),
               min(plot_df$value_z, na.rm = TRUE)),
    hjust = ifelse(quad %in% c("LL","UL"), -0.1, 1.1),
    vjust = ifelse(quad %in% c("UL","UR"), 1.1, -0.1)
  )

# -----------------------------
# Fisher exact test + odds ratio for L-shape
# -----------------------------
threshold_df <- plot_df %>%
  group_by(author, metabolite) %>%
  mutate(
    anaerobe_high = anaerobe_RA >= 0.7,
    metabolite_high = value_z >= mean(value_z)
  ) %>%
  ungroup()

fisher_stats <- threshold_df %>%
  group_by(author, metabolite) %>%
  summarise(
    tab = list(table(metabolite_high, anaerobe_high)),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    fisher_res = list(fisher.test(tab)),
    fisher_p  = fisher_res$p.value,
    fisher_OR = fisher_res$estimate,
    p_label   = ifelse(fisher_p < 0.001, "p < 0.001", paste0("p=", signif(fisher_p,3))),
    label     = paste0(p_label, " | OR=", signif(fisher_OR,2))
  )

# -----------------------------
# Study colours
# -----------------------------
study_cols <- c(
  `Schirmer-2016` = "#FB9A99",
  Fulcher         = "#A6CEE3",
  Rashidi         = "#B2DF8A",
  Ma              = "#FDBF6F",
  Tanes           = "#CAB2D6"
)

# -----------------------------
# Plot
# -----------------------------
p.shapes <- ggplot(plot_df,
                   aes(x = anaerobe_RA, y = value_z, colour = author)) +

  geom_vline(
    data = vline_df,
    aes(xintercept = xintercept),
    linetype = "dotted",
    linewidth = 0.4,
    alpha = 0.35,
    inherit.aes = FALSE
  ) +

  geom_hline(
    data = line_df,
    aes(yintercept = mean_value_z),
    linetype = "dotted",
    linewidth = 0.4,
    alpha = 0.35,
    inherit.aes = FALSE
  ) +

  geom_point(size = 1.2, alpha = 0.75) +

  geom_text(
    data = quad_df,
    aes(x = x, y = y,
        label = sprintf("%.0f%%", pct),
        hjust = hjust, vjust = vjust),
    inherit.aes = FALSE,
    size = 2.4
  ) +

  geom_text(
    data = fisher_stats,
    aes(x = 0.5, y = min(plot_df$value_z)-0.2, label = label),
    inherit.aes = FALSE,
    size = 2.6
  ) +

  facet_grid(
    rows = vars(metabolite),
    cols = vars(author)
  ) +

  scale_colour_manual(values = study_cols) +

  labs(
    x = "Anaerobe Relative Abundance",
    y = "Metabolite Concentration (Normalized within Study)"
  ) +

  theme_bw(base_size = 12) +
  theme(
    strip.text.y = element_text(size = 11),
    strip.text.x = element_text(size = 16),  # 50% bigger author labels
    axis.title = element_text(size = 13),
    axis.text = element_text(size = 10),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.2),
    strip.background = element_rect(fill = "grey95", color = NA)
  )

# print(p.shapes)

# SAVES THE FIGURE
# ggsave("figure4.v1.pdf", p.shapes, width=12, height=12)


# calcultates the CI and displays all the stats as a table
fisher_table <- threshold_df %>%
  group_by(author, metabolite) %>%
  summarise(
    tab = list(table(metabolite_high, anaerobe_high)),
    n   = n(),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(
    fisher = list(fisher.test(tab)),
    OR     = unname(fisher$estimate),
    CI_low = fisher$conf.int[1],
    CI_high= fisher$conf.int[2],
    p_value= fisher$p.value
  ) %>%
  ungroup() %>%
  select(author, metabolite, n, OR, CI_low, CI_high, p_value)



# fisher_table








