library(readr)
library(ggpicrust2)
library(tibble)
library(tidyverse)
library(ggprism)
library(patchwork)


metadata <- read_delim(
  "/path/to/file/KO_metagenome_out/metadata.txt",
  delim = "\t",
  escape_double = FALSE,
  trim_ws = TRUE
)

# Step 2: Load KEGG pathway abundance

kegg_abundance <- ko2kegg_abundance("/path/to/files/picrust_out/KO_metagenome_out/pred_metagenome_unstrat.tsv")


# Filter features
feature_prevalence <- rowMeans(kegg_abundance > 0)
keep_features <- feature_prevalence >= 0.1
kegg_abundance_filtered <- kegg_abundance[keep_features, ]

# Step 3: Perform pathway differential abundance analysis (DAA)

daa_results_df <- pathway_daa(
  abundance = kegg_abundance,
  metadata = metadata,
  group = "group",         
  daa_method = "edgeR",    
  select = NULL,
  reference = NULL
)

# Step 4: Filter daa_results_df by method

# unique(daa_results_df$method)

daa_sub_method_results_df <- daa_results_df[daa_results_df$method == "edgeR", ]

# Step 5: Annotate pathway results using KO to KEGG conversion

daa_annotated_sub_method_results_df <- pathway_annotation(
  pathway = "KO",
  daa_results_df = daa_sub_method_results_df,
  ko_to_kegg = TRUE
)

# Step 6: Filter for one specific group comparison

# Check group comparisons available:
# unique_comparisons <- unique(paste(daa_annotated_sub_method_results_df$group1,
#                                   daa_annotated_sub_method_results_df$group2, sep = "_vs_"))
# print(unique_comparisons)


daa_one_comparison <- daa_annotated_sub_method_results_df[
  (daa_annotated_sub_method_results_df$group1 == "BC" & daa_annotated_sub_method_results_df$group2 == "BSL") |
    (daa_annotated_sub_method_results_df$group1 == "BSL" & daa_annotated_sub_method_results_df$group2 == "BC"),
]

# Step 7: Generate pathway error bar plot

p <- pathway_errorbar(
  abundance = kegg_abundance,
  daa_results_df = daa_one_comparison,
  Group = metadata$group,            
  p_values_threshold = 0.1,
  order = "pathway_class",
  select = NULL,
  ko_to_kegg = TRUE,
  p_value_bar = TRUE,
  colors = NULL,
  x_lab = "pathway_name"
)
library(scales)
p <- p +
  theme(
    # Bold y tick labels and axis titles
    axis.text.y.left = element_text(size = 16, face = "bold"),
    axis.title.y     = element_text(size = 14, face = "bold"),
    axis.title.x     = element_text(size = 14, face = "bold"),
    
    # Give x tick labels more breathing room; slight tilt to avoid overlap
    axis.text.x = element_text(size = 12,
                               angle = 30, hjust = 1, vjust = 1,
                               margin = margin(t = 10)),
    
    # Cosmetic tweaks
    strip.text.y    = element_text(face = "bold"),  # left facet headers
    plot.margin     = margin(12, 12, 18, 26),
    panel.spacing.y = grid::unit(0.05, "lines")
  ) +
  coord_cartesian(clip = "off")  # let the lowered x labels show fully

ggsave("ec_errorbar_nopesudocounts_fixed.png", plot = p, width = 23, height = 9, dpi = 600)
print(p)


#mytc-data

metadata <- read_delim("/path/to/files/KO_metagenome_out/metadata.txt", delim = "\t", escape_double = FALSE, trim_ws = TRUE)

# Load KO abundance as a data.frame
# data(ko_abundance)
ko_abundance <- read.delim("/path/to/files/pred_metagenome_unstrat.tsv")

# Perform pathway DAA using ALDEx2 method
daa_results_df <- pathway_daa(abundance = ko_abundance %>% column_to_rownames("sample_names"), metadata = metadata, group = "group", daa_method = "edgeR", select = NULL, reference = NULL)

# Filter results for ALDEx2_Kruskal-Wallace test method
daa_sub_method_results_df_ec<- daa_results_df[daa_results_df$method == "edgeR", ]

# Annotate pathway results without KO to KEGG conversion
daa_annotated_sub_method_results_df_ec <- pathway_annotation(pathway = "KO", daa_results_df = daa_sub_method_results_df_ec, ko_to_kegg = TRUE)

# Filter pairwise comparison results for groups BC vs BSL
daa_one_comparison_2 <- daa_annotated_sub_method_results_df_ec[
  (daa_annotated_sub_method_results_df_ec$group1 == "BC" & daa_annotated_sub_method_results_df_ec$group2 == "BSL") |
    (daa_annotated_sub_method_results_df_ec$group1 == "BSL" & daa_annotated_sub_method_results_df_ec$group2 == "BC"),
]

# drop a couple KO IDs from the DAA result
daa_one_comparison_2 <- daa_one_comparison_2 |>
  dplyr::filter(!feature %in% c("K02763","K02764"))

# Rebuild the plot (if you filtered):
p <- pathway_errorbar(
  abundance = ko_abundance |> column_to_rownames("sample_names"),
  daa_results_df = daa_one_comparison_2,
  Group = metadata$group,
  p_values_threshold = 0.05,
  order = "group",
  select = daa_one_comparison_2 |>
    arrange(p_adjust) |>
    slice(1:20) |>
    dplyr::select(feature) |>
    pull(),
  ko_to_kegg = TRUE,
  p_value_bar = TRUE,
  colors = NULL,
  x_lab = "pathway_name"
)

# pply styling TO p (this was the source of the error)
p <- p +
  theme(
    axis.text.y.left = element_text(size = 16, face = "bold"),
    axis.title.y     = element_text(size = 14, face = "bold"),
    axis.title.x     = element_text(size = 14, face = "bold"),
    axis.text.x      = element_text(size = 12, angle = 30, hjust = 1, vjust = 1,
                                    margin = margin(t = 10)),
    strip.text.y     = element_text(face = "bold"),
    plot.margin      = margin(12, 12, 18, 26),
    panel.spacing.y  = grid::unit(0.05, "lines")
  ) +
  coord_cartesian(clip = "off")   

ggsave("ec_errorbar_fixed.png", plot = p, width = 23, height = 9, dpi = 600)
print(p)
