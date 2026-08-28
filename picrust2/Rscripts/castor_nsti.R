#!/usr/bin/env Rscript

### This script will calculate nearest sequenced taxon index (NSTI) between study 
### sequences in a tree and the nearest reference sequence.

# Read in quietly to avoid outputting "Loading required package: Rcpp" to stderr.
library(castor, quietly = TRUE)
library(data.table, quietly = TRUE)

args <- commandArgs(TRUE)

# Read in command-line arguments.
full_tree <- read_tree(file = args[1], check_label_uniqueness = TRUE)

# Read in a file with each known tip, 1 per line.
known_tips <- data.table::fread(
  args[2],
  header = FALSE,
  stringsAsFactors = FALSE
)[[1]]

# Read in path to output file.
output_path <- args[3]

# Determine which tips are unknown and known.
unknown_tips_index <- which(!full_tree$tip.label %in% known_tips)
unknown_tips <- full_tree$tip.label[unknown_tips_index]
known_tip_range <- which(full_tree$tip.label %in% known_tips)

# Find nearest tips in a single call (avoids redundant tree traversal).
nearest_tips <- find_nearest_tips(
  full_tree,
  target_tips = known_tip_range,
  check_input = TRUE
)

nsti_values <- nearest_tips$nearest_distance_per_tip[unknown_tips_index]
nsti_genomes <- full_tree$tip.label[nearest_tips$nearest_tip_per_tip[unknown_tips_index]]

# Make dataframe of study sequences (unknown tips) and nsti values as 2nd column.
nsti_df <- data.table::data.table(
  "sequence" = unknown_tips,
  "metadata_NSTI" = nsti_values,
  "closest_reference_genome" = nsti_genomes
)

data.table::fwrite(
  x = nsti_df,
  file = output_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
