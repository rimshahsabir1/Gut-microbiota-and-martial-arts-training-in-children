# =========================================================
# Universal PICRUSt2 feature pipeline (KO / PFAM / CAZy / EC / COG / TIGRFAM)
# Aligned per-group Top-N with semicolon labels; bold Y ticks (size 10)
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)  # dplyr, tidyr, ggplot2, readr
  library(ggtext)     # bold tick labels via element_markdown()
})

#  CONFIG 
FEATURE_TSV   <- "/path/to/file/pred_metagenome_unstrat.tsv"  
FEATURE_NAME  <- "KO"         # change to "PFAM", "CAZy", "EC", "COG", "TIGRFAM", etc.
OUTDIR        <- paste0("/path/to/GO_metagenome_out/feature_outputs_r/", tolower(FEATURE_NAME))
TOP_N         <- 20

# Optional mapping file (2 cols: id<delim>description). Leave "" if none.
MAP_FILE      <- ""           # e.g., "/path/to/ko_mapping.tsv"
MAP_SEP       <- "\t"         # "\t" for TSV, "," for CSV, etc.

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# 1) Load feature table 
ab <- data.table::fread(FEATURE_TSV)
stopifnot(ncol(ab) >= 2)
colnames(ab)[1] <- "feature_id"

# keep numeric sample columns only
num_cols <- names(ab)[sapply(ab, is.numeric)]
ab <- ab[, c("feature_id", num_cols), with = FALSE]

# drop rows that are all zeros
nz  <- ab[, lapply(.SD, sum, na.rm = TRUE), .SDcols = setdiff(names(ab), "feature_id")]
ab  <- ab[rowSums(as.data.frame(nz)) > 0, ]
message(paste0("[INFO] Features: ", nrow(ab), " | Samples: ", ncol(ab) - 1))

# 2) Long + group/sample_id
long <- ab |>
  pivot_longer(-feature_id, names_to = "sample", values_to = "abundance") |>
  mutate(
    abundance = replace_na(abundance, 0),
    group     = sub("_.*", "", sample),
    sample_id = sub(".*_", "", sample)
  )

# 3) Relative abundance per sample
long <- long |>
  group_by(sample) |>
  mutate(rel_abundance = 100 * abundance / sum(abundance, na.rm = TRUE)) |>
  ungroup()

readr::write_csv(long, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_long_with_groups.csv")))

# 4) Means 
overall <- long |>
  group_by(feature_id) |>
  summarise(mean_rel_abundance = mean(rel_abundance, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(mean_rel_abundance)) |>
  mutate(rank = row_number())
readr::write_csv(overall, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_overall_means.csv")))

top_overall <- overall |> slice_head(n = TOP_N)
readr::write_csv(top_overall, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_top", TOP_N, "_overall.csv")))

by_group <- long |>
  group_by(group, feature_id) |>
  summarise(mean_rel_abundance = mean(rel_abundance, na.rm = TRUE), .groups = "drop")
readr::write_csv(by_group, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_group_means.csv")))

top_by_group <- by_group |>
  group_by(group) |>
  arrange(desc(mean_rel_abundance), .by_group = TRUE) |>
  slice_head(n = TOP_N) |>
  ungroup()
readr::write_csv(top_by_group, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_top", TOP_N, "_by_group.csv")))

# 5) Mapping (feature_id -> description)
if (nzchar(MAP_FILE) && file.exists(MAP_FILE)) {
  map_df <- readr::read_delim(MAP_FILE, delim = MAP_SEP, col_names = FALSE, show_col_types = FALSE) |>
    dplyr::rename(feature_id = 1, description = 2) |>
    distinct()
  message("[INFO] Loaded mapping file: ", MAP_FILE)
} else {
  ids <- sort(unique(by_group$feature_id))
  map_df <- tibble(feature_id = ids,
                   description = paste(FEATURE_NAME, "item", ids))
  message("[INFO] No mapping file given; using generic descriptions.")
}
readr::write_csv(map_df, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_mapping_used.csv")))

add_desc <- function(df) {
  df |>
    left_join(map_df, by = "feature_id") |>
    mutate(label = paste0(feature_id, "; ", description),
           label_bold = paste0("**", label, "**"))
}

overall_desc      <- add_desc(overall)
top_overall_desc  <- add_desc(top_overall)
by_group_desc     <- add_desc(by_group)
top_by_group_desc <- add_desc(top_by_group)

# 6) Highest / Lowest per group
highest_by_group <- by_group |> group_by(group) |>
  slice_max(order_by = mean_rel_abundance, n = 1, with_ties = FALSE) |>
  ungroup() |> add_desc()
readr::write_csv(highest_by_group, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_highest_by_group.csv")))

lowest_by_group <- by_group |> group_by(group) |>
  slice_min(order_by = mean_rel_abundance, n = 1, with_ties = FALSE) |>
  ungroup() |> add_desc()
readr::write_csv(lowest_by_group, file.path(OUTDIR, paste0(tolower(FEATURE_NAME), "_lowest_by_group.csv")))

# 7) Build aligned panel data (union of per-group Top-N)
panel_set <- unique(top_by_group$feature_id)
desc_map <- setNames(map_df$description, map_df$feature_id)

by_group_panel <- by_group |>
  filter(feature_id %in% panel_set) |>
  tidyr::complete(group, feature_id = panel_set,
                  fill = list(mean_rel_abundance = 0)) |>
  mutate(description = unname(desc_map[feature_id]),
         label      = paste0(feature_id, "; ", description),
         label_bold = paste0("**", label, "**"))

global_order <- overall |>
  filter(feature_id %in% panel_set) |>
  arrange(desc(mean_rel_abundance)) |>
  pull(feature_id)

label_order_bold <- paste0("**", global_order, "; ", unname(desc_map[global_order]), "**")

# 8) Theme (bold Y title & ticks size=10; no grids)
theme_pub <- theme_minimal(base_size = 11) +
  theme(
    axis.title      = element_text(face = "bold"),
    axis.title.y    = element_text(face = "bold"),
    axis.text.y     = ggtext::element_markdown(face = "bold", size = 10),
    plot.title      = element_text(face = "bold"),
    axis.text.x     = element_text(size = 10, angle = 60, hjust = 1),
    legend.title    = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text      = element_text(face = "bold", size = 12)
  )

# 9) GLOBAL Top-N plot
p_overall <- top_overall_desc |>
  arrange(mean_rel_abundance) |>
  mutate(label_bold = factor(label_bold, levels = label_bold)) |>
  ggplot(aes(x = mean_rel_abundance, y = label_bold)) +
  geom_col() +
  scale_y_discrete(labels = function(x) x) +
  labs(
    title = paste0("Top ", TOP_N, " ", FEATURE_NAME, " — overall mean across all samples"),
    x = "Mean relative abundance (%)",
    y = FEATURE_NAME
  ) +
  theme_pub

ggsave(file.path(OUTDIR, paste0("plot_top", TOP_N, "_overall_global.png")),
       p_overall, width = 12, height = max(4, 0.50 * nrow(top_overall_desc)), dpi = 600)

# 10) Per-group Top-N (aligned) 
p_group <- by_group_panel |>
  mutate(label_bold = factor(label_bold, levels = rev(label_order_bold))) |>
  ggplot(aes(x = mean_rel_abundance, y = label_bold, fill = group)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~group, scales = "fixed", nrow = 1) +
  scale_y_discrete(drop = FALSE, labels = function(x) x) +
  labs(
    title = paste0("Top ", TOP_N, " ", FEATURE_NAME, " per group (aligned)"),
    x = "Mean relative abundance (%)",
    y = FEATURE_NAME
  ) +
  theme_pub

ggsave(file.path(OUTDIR, paste0("plot_top", TOP_N, "_by_group_aligned.png")),
       p_group, width = 16, height = max(5, 0.55 * length(panel_set)), dpi = 600)

# 11) Highest / Lowest per group 
p_highest <- highest_by_group |>
  ggplot(aes(x = group, y = mean_rel_abundance, fill = group)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.4, fontface = "bold", size = 3) +
  labs(title = paste0("Highest ", FEATURE_NAME, " in each group"),
       x = "Group", y = "Mean relative abundance (%)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(OUTDIR, "plot_highest_by_group.png"),
       p_highest, width = 10, height = 5, dpi = 600)

p_lowest <- lowest_by_group |>
  ggplot(aes(x = group, y = mean_rel_abundance, fill = group)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.4, fontface = "bold", size = 3) +
  labs(title = paste0("Lowest ", FEATURE_NAME, " in each group"),
       x = "Group", y = "Mean relative abundance (%)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(OUTDIR, "plot_lowest_by_group.png"),
       p_lowest, width = 10, height = 5, dpi = 600)

