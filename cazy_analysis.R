# =========================================================
# CAZy (PICRUSt2) — aligned per-group Top-N with semicolon labels
# Bold y-axis tick labels, font size = 10
# =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(tidyverse)   # dplyr, tidyr, ggplot2, readr
  library(ggtext)      # for bold tick labels via element_markdown()
})

#CONFIG
CAZY_TSV <- "/path/to/file/pred_metagenome_unstrat.tsv"
OUTDIR   <- "/path/to/file/cazy_outputs_r11"
TOP_N    <- 20
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

# 1) Load
ab <- data.table::fread(CAZY_TSV)
stopifnot(ncol(ab) >= 2)
colnames(ab)[1] <- "cazy_function"

# keep numeric sample columns only
num_cols <- names(ab)[sapply(ab, is.numeric)]
ab <- ab[, c("cazy_function", num_cols), with = FALSE]

# drop rows that are all zeros
nz  <- ab[, lapply(.SD, sum, na.rm = TRUE), .SDcols = setdiff(names(ab), "cazy_function")]
ab  <- ab[rowSums(as.data.frame(nz)) > 0, ]
message(paste0("[INFO] Functions: ", nrow(ab), " | Samples: ", ncol(ab) - 1))

# 2) Long + group/sample_id
long <- ab |>
  pivot_longer(-cazy_function, names_to = "sample", values_to = "abundance") |>
  mutate(
    abundance = replace_na(abundance, 0),
    group     = sub("_.*", "", sample),   # prefix (BC/BSL/BSM)
    sample_id = sub(".*_", "", sample)    # suffix (ID)
  )

# 3) Relative abundance per sample
long <- long |>
  group_by(sample) |>
  mutate(rel_abundance = 100 * abundance / sum(abundance, na.rm = TRUE)) |>
  ungroup()

readr::write_csv(long, file.path(OUTDIR, "cazy_long_with_groups.csv"))

# 4) Means
overall <- long |>
  group_by(cazy_function) |>
  summarise(mean_rel_abundance = mean(rel_abundance, na.rm = TRUE), .groups = "drop") |>
  arrange(desc(mean_rel_abundance)) |>
  mutate(rank = row_number())
readr::write_csv(overall, file.path(OUTDIR, "cazy_overall_means.csv"))

top_overall <- overall |> slice_head(n = TOP_N)
readr::write_csv(top_overall, file.path(OUTDIR, paste0("cazy_top", TOP_N, "_overall.csv")))

by_group <- long |>
  group_by(group, cazy_function) |>
  summarise(mean_rel_abundance = mean(rel_abundance, na.rm = TRUE), .groups = "drop")
readr::write_csv(by_group, file.path(OUTDIR, "cazy_group_means.csv"))

top_by_group <- by_group |>
  group_by(group) |>
  arrange(desc(mean_rel_abundance), .by_group = TRUE) |>
  slice_head(n = TOP_N) |>
  ungroup()
readr::write_csv(top_by_group, file.path(OUTDIR, paste0("cazy_top", TOP_N, "_by_group.csv")))

# 5) CAZy mapping dictionary (codes -> readable names)
cazy_dict <- tribble(
  ~family, ~description,
  "GH13","Glycoside hydrolase family 13 (alpha-amylase)",
  "GT2","Glycosyltransferase family 2",
  "GH3","Glycoside hydrolase family 3",
  "GT4","Glycosyltransferase family 4",
  "CBM48","Carbohydrate-binding module family 48 (starch-binding)",
  "GH31","Glycoside hydrolase family 31 (alpha-glucosidase)",
  "GH77","Glycoside hydrolase family 77 (4-α-glucanotransferase)",
  "GT35","Glycosyltransferase family 35",
  "GT51","Glycosyltransferase family 51",
  "GT28","Glycosyltransferase family 28",
  "GT5","Glycosyltransferase family 5",
  "GT1","Glycosyltransferase family 1 (UGT-like)",
  "GH5","Glycoside hydrolase family 5 (endo-β-glucanase-like)",
  "GH9","Glycoside hydrolase family 9 (cellulase-like)",
  "GH32","Glycoside hydrolase family 32 (invertase/fructofuranosidase)",
  "GH51","Glycoside hydrolase family 51 (arabinofuranosidase-like)",
  "GH43","Glycoside hydrolase family 43 (xylosidase/arabinofuranosidase-like)",
  "GH23","Glycoside hydrolase family 23 (lysozyme-like)",
  "GH20","Glycoside hydrolase family 20 (β-hexosaminidase-like)",
  "GH105","Glycoside hydrolase family 105 (rhamnogalacturonyl hydrolase-like)",
  "GT36","Glycosyltransferase family 36"
)

# add any CAZy codes present in your data but not in the dictionary
all_fams <- sort(unique(by_group$cazy_function))
missing  <- setdiff(all_fams, cazy_dict$family)
if (length(missing) > 0) {
  cazy_dict <- bind_rows(cazy_dict,
                         tibble(family = missing,
                                description = paste("CAZy family", missing)))
}
readr::write_csv(cazy_dict, file.path(OUTDIR, "cazy_family_mapping.csv"))

# helper to attach description + build *semicolon* labels
add_desc <- function(df) {
  df |>
    left_join(cazy_dict, by = c("cazy_function" = "family")) |>
    mutate(label = paste0(cazy_function, "; ", description),
           label_bold = paste0("**", label, "**"))
}

overall_desc      <- add_desc(overall)
top_overall_desc  <- add_desc(top_overall)
by_group_desc     <- add_desc(by_group)
top_by_group_desc <- add_desc(top_by_group)

# 6) Highest / Lowest per group (with names)
highest_by_group <- by_group |> group_by(group) |>
  slice_max(order_by = mean_rel_abundance, n = 1, with_ties = FALSE) |>
  ungroup() |> add_desc()
readr::write_csv(highest_by_group, file.path(OUTDIR, "cazy_highest_by_group.csv"))

lowest_by_group <- by_group |> group_by(group) |>
  slice_min(order_by = mean_rel_abundance, n = 1, with_ties = FALSE) |>
  ungroup() |> add_desc()
readr::write_csv(lowest_by_group, file.path(OUTDIR, "cazy_lowest_by_group.csv"))

# 7) Build aligned panel data (union of per-group Top-N)
panel_set <- unique(top_by_group$cazy_function)

desc_map <- setNames(cazy_dict$description, cazy_dict$family)

by_group_panel <- by_group |>
  filter(cazy_function %in% panel_set) |>
  tidyr::complete(group, cazy_function = panel_set,
                  fill = list(mean_rel_abundance = 0)) |>
  mutate(description = unname(desc_map[cazy_function]),
         label      = paste0(cazy_function, "; ", description),
         label_bold = paste0("**", label, "**"))

# order functions by GLOBAL mean across all samples (within the panel set)
global_order <- overall |>
  filter(cazy_function %in% panel_set) |>
  arrange(desc(mean_rel_abundance)) |>
  pull(cazy_function)

label_order_bold <- paste0("**", global_order, "; ", unname(desc_map[global_order]), "**")

# 8) Plot theme (bold Y title & ticks, font size = 10; no grids)
theme_pub <- theme_minimal(base_size = 11) +
  theme(
    axis.title      = element_text(face = "bold"),
    axis.title.y    = element_text(face = "bold"),
    axis.text.y     = element_markdown(face = "bold", size = 10),  # bold + larger
    plot.title      = element_text(face = "bold"),
    axis.text.x     = element_text(angle = 60, hjust = 1),
    legend.title    = element_text(face = "bold"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# 9) GLOBAL Top-N
p_overall <- top_overall_desc |>
  arrange(mean_rel_abundance) |>
  mutate(label_bold = paste0("**", label, "**"),
         label_bold = factor(label_bold, levels = label_bold)) |>
  ggplot(aes(x = mean_rel_abundance, y = label_bold)) +
  geom_col() +
  scale_y_discrete(labels = function(x) x) +
  labs(
    title = paste0("Top ", TOP_N, " CAZy families — overall mean across all samples"),
    x = "Mean relative abundance (%)",
    y = "CAZy family"
  ) +
  theme_pub

ggsave(file.path(OUTDIR, paste0("plot_top", TOP_N, "_overall_global.png")),
       p_overall, width = 12, height = max(4, 0.50 * nrow(top_overall_desc)), dpi = 600)

# 10) Per-group Top-N (aligned) — with larger bold Y labels
p_group <- by_group_panel |>
  mutate(label_bold = factor(label_bold, levels = rev(label_order_bold))) |>
  ggplot(aes(x = mean_rel_abundance, y = label_bold, fill = group)) +
  geom_col(show.legend = FALSE) +
  facet_wrap(~group, scales = "fixed", nrow = 1) +
  scale_y_discrete(drop = FALSE, labels = function(x) x) +  # keep markdown; don't drop
  labs(
    title = paste0("Top ", TOP_N, " CAZy families per group (aligned)"),
    x = "Mean relative abundance (%)",
    y = "CAZy family"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    # no grid lines
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    # bigger + bold ticks on Y (markdown to preserve **bold**)
    axis.text.y  = ggtext::element_markdown(face = "bold", size = 10),
    # X ticks also a bit larger for readability
    axis.text.x  = element_text(size = 10, angle = 60, hjust = 1),
    # bold axis titles
    axis.title.y = element_text(face = "bold", size = 11),
    axis.title.x = element_text(face = "bold", size = 11),
    # bold facet strip titles and plot title
    strip.text   = element_text(face = "bold", size = 12),
    plot.title   = element_text(face = "bold", size = 13)
  )

ggsave(file.path(OUTDIR, paste0("plot_top", TOP_N, "_by_group_aligned.png")),
       p_group, width = 16, height = max(5, 0.55 * length(panel_set)), dpi = 600)


# 11) Highest / Lowest per group
p_highest <- highest_by_group |>
  ggplot(aes(x = group, y = mean_rel_abundance, fill = group)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.4, fontface = "bold", size = 3) +
  labs(title = "Highest CAZy function in each group",
       x = "Group", y = "Mean relative abundance (%)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(OUTDIR, "plot_highest_by_group.png"),
       p_highest, width = 10, height = 5, dpi = 600)

p_lowest <- lowest_by_group |>
  ggplot(aes(x = group, y = mean_rel_abundance, fill = group)) +
  geom_col(width = 0.6, show.legend = FALSE) +
  geom_text(aes(label = label), vjust = -0.4, fontface = "bold", size = 3) +
  labs(title = "Lowest CAZy function in each group",
       x = "Group", y = "Mean relative abundance (%)") +
  theme_pub +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5))
ggsave(file.path(OUTDIR, "plot_lowest_by_group.png"),
       p_lowest, width = 10, height = 5, dpi = 600)

# DONE 
message("\n[DONE]")
