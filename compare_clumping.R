library(data.table)
library(dplyr)

setwd('/mnt/sannaLAB-Temp/dasha/PRS/data/')

# Parameters
window_size <- 250000  # 10 kb window
p_threshold <- 1e-7

# Read clumped data
full_clumped <- fread("../results/Plink/PSPN.tmp_clumped_full.clumps", stringsAsFactors = FALSE)
filtered_clumped <- fread("../results/Plink/PSPN.tmp_clumped.clumps", stringsAsFactors = FALSE)

# Get significant hits from full clumped dataset (P < 1e-5)
full_sig_hits <- full_clumped %>%
  filter(P < p_threshold) %>%
  select(CHROM = "#CHROM", ID = ID, POS = POS, P = P)

# Get all significant SNPs from filtered dataset (P < 1e-5)
filtered_sig_hits <- filtered_clumped %>%
  filter(P < p_threshold) %>%
  select(CHROM = "#CHROM", ID = ID, POS = POS, P = P)

# Function to check if a hit has nearby significant SNPs in filtered data
check_nearby_snps <- function(chr, bp, filtered_df, window = window_size) {
  filtered_df %>%
    filter(CHROM == chr,
           POS >= bp - window/2,
           POS <= bp + window/2) %>%
    nrow() > 0
}

# Check each significant hit from full dataset
missing_hits <- full_sig_hits %>%
  rowwise() %>%
  mutate(has_nearby = check_nearby_snps(CHROM, POS, filtered_sig_hits, window_size)) %>%
  filter(!has_nearby)

# Print results
if (nrow(missing_hits) > 0) {
  cat("The following significant hits from the full dataset are missing nearby SNPs in the filtered dataset:\n")
  print(missing_hits)
} else {
  cat("All significant hits from the full dataset have nearby SNPs in the filtered dataset.\n")
}

