#!/usr/bin/env Rscript

library(dplyr)
library(purrr)
library(readr)
library(ggplot2)

# ============================================================
# USER SETTINGS
# ============================================================

# MRCA dataframe
mrca_file <- "/home/bbg/mandrianova/Burst_kinetics/data_analysis/data_analysis/mice/LAD/results/Summary_LAD_with_symmetrical_no_mixtures.txt"

# Directory containing one mutation file per sample
mutation_dir <- "/home/bbg/mandrianova/Burst_kinetics/data_analysis/data_analysis/mice/data/encoded_data_all/"

# Output files
output_table <- "/home/bbg/mandrianova/Burst_kinetics/data_analysis/data_analysis/mice/LAD/results/LAD_vs_VAF_skew/MRCA_with_skew.tsv"
output_plot  <- "/home/bbg/mandrianova/Burst_kinetics/data_analysis/data_analysis/mice/LAD/results/LAD_vs_VAF_skew/MRCA_vs_Pearson_skew.png"

# Minimum number of mutations required to calculate skewness
min_mutations <- 10


# ============================================================
# READ MRCA DATA
# ============================================================

# Expected columns:
# Sample
# LAD_ML_segm

mrca_df <- read.table(mrca_file, header=TRUE, sep=",")
# Check that required columns exist
required_mrca_cols <- c("Sample", "LAD_ML_segm")

missing_cols <- setdiff(required_mrca_cols, colnames(mrca_df))

if (length(missing_cols) > 0) {
  stop(
    "Missing columns in MRCA dataframe: ",
    paste(missing_cols, collapse = ", ")
  )
}


# ============================================================
# FUNCTION TO CALCULATE PEARSON'S MEDIAN SKEWNESS
# ============================================================

calculate_skew <- function(sample_id, mutation_dir, min_mutations = 10) {

  message("Processing sample: ", sample_id)

  # ----------------------------------------------------------
  # Find corresponding mutation file
  # ----------------------------------------------------------

  files <- list.files(
    mutation_dir,
    pattern = paste0(sample_id, ".hmm"),
    full.names = TRUE
  )

  # No file found
  if (length(files) == 0) {
    warning("No mutation file found for sample: ", sample_id)

    return(
      tibble(
        sample = sample_id,
        n_mutations = NA_integer_,
        mean_VAF = NA_real_,
        median_VAF = NA_real_,
        sd_VAF = NA_real_,
        pearson_skew = NA_real_
      )
    )
  }

  # More than one possible file
  if (length(files) > 1) {
    warning(
      "More than one mutation file found for sample ",
      sample_id,
      ": ",
      paste(basename(files), collapse = ", ")
    )

    return(
      tibble(
        sample = sample_id,
        n_mutations = NA_integer_,
        mean_VAF = NA_real_,
        median_VAF = NA_real_,
        sd_VAF = NA_real_,
        pearson_skew = NA_real_
      )
    )
  }

  mutation_file <- files[1]

  message("  File: ", basename(mutation_file))


  ### Read mutations
  muts <- read.table(mutation_file, header=TRUE, sep=",")
  muts$depth <- muts$au + muts$gu + muts$cu + muts$tu


  # ----------------------------------------------------------
  # Check required columns
  # ----------------------------------------------------------

  required_mut_cols <- c("altCount", "refCount", "au", "cu", "tu", "gu")

  missing_mut_cols <- setdiff(
    required_mut_cols,
    colnames(muts)
  )

  if (length(missing_mut_cols) > 0) {

    warning(
      "Missing columns in ",
      basename(mutation_file),
      ": ",
      paste(missing_mut_cols, collapse = ", ")
    )

    return(
      tibble(
        sample = sample_id,
        n_mutations = NA_integer_,
        mean_VAF = NA_real_,
        median_VAF = NA_real_,
        sd_VAF = NA_real_,
        pearson_skew = NA_real_
      )
    )
  }


  # ----------------------------------------------------------
  # Calculate VAF
  # ----------------------------------------------------------

  muts <- muts %>%
    filter(
      !is.na(altCount),
      !is.na(depth),
      depth > 0
    ) %>%
    mutate(
      VAF = altCount / depth
    ) %>%
    filter(
      is.finite(VAF)
    )


  # Number of mutations
  n_mut <- nrow(muts)


  # ----------------------------------------------------------
  # Require enough mutations
  # ----------------------------------------------------------

  if (n_mut < min_mutations) {

    warning(
      sample_id,
      " has only ",
      n_mut,
      " mutations; minimum required = ",
      min_mutations
    )

    return(
      tibble(
        Sample = sample_id,
        n_mutations = n_mut,
        mean_VAF = NA_real_,
        median_VAF = NA_real_,
        sd_VAF = NA_real_,
        pearson_skew = NA_real_
      )
    )
  }


  # ----------------------------------------------------------
  # Calculate statistics
  # ----------------------------------------------------------

  mean_vaf <- mean(muts$VAF)
  median_vaf <- median(muts$VAF)
  sd_vaf <- sd(muts$VAF)


  # Pearson's median skewness coefficient:
  #
  # 3 * (mean - median) / SD

  if (is.na(sd_vaf) || sd_vaf == 0) {

    pearson_skew <- NA_real_

  } else {

    pearson_skew <- 3 * (mean_vaf - median_vaf) / sd_vaf

  }


  return(
    tibble(
      Sample = sample_id,
      n_mutations = n_mut,
      mean_VAF = mean_vaf,
      median_VAF = median_vaf,
      sd_VAF = sd_vaf,
      pearson_skew = pearson_skew
    )
  )
}


### Calculate skeweness for all samples in LAD df
mrca_df <- mrca_df[mrca_df$LAD_ML_segm != 0,]

skew_df <- map_dfr(
  mrca_df$Sample,
  ~ calculate_skew(
    sample_id = .x,
    mutation_dir = mutation_dir,
    min_mutations = min_mutations
  )
)

### Merge with LAD data
result_df <- mrca_df %>%
  left_join(skew_df, by = "Sample")

print(head(result_df))

### Save output table
write_tsv(result_df, output_table)

### Data for plot

plot_df <- result_df %>%
  filter(
    !is.na(LAD_ML_segm),
    !is.na(pearson_skew)
  )

message(
  "Samples used for correlation: ",
  nrow(plot_df)
)


# ============================================================
# CORRELATION TESTS
# ============================================================

pearson_test <- cor.test(
  as.numeric(plot_df$LAD_ML_segm),
  plot_df$pearson_skew,
  method = "pearson"
)
r <- unname(pearson_test$estimate)
p <- pearson_test$p.value
label <- sprintf("Pearson r = %.2f\np = %.2g", r, p)
spearman_test <- cor.test(
  as.numeric(plot_df$LAD_ML_segm),
  plot_df$pearson_skew,
  method = "spearman",
  exact = FALSE
)

print(pearson_test)
print(spearman_test)


### Plot

p <- ggplot(plot_df, aes(x = LAD_ML_segm, y = pearson_skew)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.7, size=1) +
  #annotate("text", x=Inf, y = Inf, label=label, hjust = 1.1, vjust = 1.2, size = 4) +
  labs(
    x = "Inferred LAD",
    y = "Pearson's median skewness coefficient"
  ) +
  theme_classic(
    base_size = 14
  ) +
  theme(
    axis.title = element_text(size = 14),
    axis.text = element_text(size = 12)
  )


ggsave(filename = output_plot, plot = p, width = 6, height = 5, dpi = 300)