library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
setwd('/mnt/sannaLAB-Temp/dasha/PRS/')

results <- data.frame()
prot <- read.delim("data/wrong_ids_olink_clean_CVD+INF_rm_outliers_4sd_average_across_timepoints.txt", as.is = T, check.names = F, sep = "\t", colClasses = c(ID = "character"))

for (prot_name in colnames(prot)[2:ncol(prot)]){
  
  print(prot_name)
  
  if (! file.exists(paste0("results/PRSice/", prot_name, ".best")) || ! file.exists(paste0("results/Plink/", prot_name, ".5e-08.sscore"))){
    print ("File doesn't exist")
    next
  }
  prsice <- read.delim(paste0("results/PRSice/", prot_name, ".best"), header = T, sep = " ", colClasses = c(IID = "character"))
  plink_8 <- read.delim(paste0("results/Plink/", prot_name, ".5e-08.sscore"), header = T, colClasses = c(IID = "character"))
  plink_5 <- read.delim(paste0("results/Plink/", prot_name, ".0.00001.sscore"), header = T, colClasses = c(IID = "character"))
  plink_4 <- read.delim(paste0("results/Plink/", prot_name, ".0.0001.sscore"), header = T, colClasses = c(IID = "character"))
  
  if ("NaN" %in% plink_8$SCORE1_AVG) next
  
  merged_data <- full_join(
    full_join(prot[,c("ID", prot_name)], plink_4[,c("IID", "SCORE1_AVG")], by = c("ID"="IID")),
    full_join(plink_5[,c("IID", "SCORE1_AVG")], plink_8[,c("IID",  "SCORE1_AVG")], by = "IID", suffix = c(".5", ".8")), 
    by = c("ID"='IID'))
  merged_data <- full_join(merged_data, prsice[,c(2,4)], by = c("ID" = "IID"))
  colnames(merged_data) <- c("ID","protein", "Plink_PRS_4", "Plink_PRS_5", "Plink_PRS_8", "PRSice_PRS")
  
  # For PRSice
  model_prsice <- lm(protein ~ PRSice_PRS, data = merged_data)
  rsq_prsice <- summary(model_prsice)$adj.r.squared
  
  # For p < 5e-8
  model_8 <- lm(protein ~ Plink_PRS_8, data = merged_data)
  rsq_8 <- summary(model_8)$adj.r.squared
  
  # For p < 1e-5
  model_5 <- lm(protein ~ Plink_PRS_5, data = merged_data)
  rsq_5 <- summary(model_5)$adj.r.squared
  
  # For p < 1e-4
  model_4 <- lm(protein ~ Plink_PRS_4, data = merged_data)
  rsq_4 <- summary(model_4)$adj.r.squared
  
  # Store results
  results <- rbind(results, data.frame(
    Protein = prot_name,
    Rsq_PRSice = rsq_prsice,
    Rsq_Plink_5e_8 = rsq_8,
    Rsq_Plink_1e_5 = rsq_5,
    Rsq_Plink_1e_4 = rsq_4
  ))
}

results_long <- results %>%
  pivot_longer(starts_with("Rsq"),  # Selects all Adj_Rsq columns
               names_to = "PRS_Threshold",      # New column for threshold names
               values_to = "Adj_R_squared"      # New column for R² values
  )

ggplot(results_long, aes ( x = Adj_R_squared, color = PRS_Threshold)) + geom_density() + theme_minimal()

prot_list <- results$Protein[sample(nrow(results),50,replace = F)]
ggplot(results_long[results_long$Protein %in% prot_list,], aes(
  x = factor(PRS_Threshold, levels = c("Rsq_Plink_1e_4", "Rsq_Plink_1e_5", "Rsq_Plink_5e_8", "Rsq_PRSice")),  # X-axis order
  y = Adj_R_squared,
  group = Protein,           # Connect points by protein
  color = Protein            # Color lines by protein
)) +
  geom_line(linewidth = 0.2) +   # Draw connecting lines
  geom_point(size = 0.5) +       # Add points
  labs(
    x = "PRS p-value threshold",
    y = "Adjusted R-squared",
    title = "Variance in protein levels explained by PRS"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels
    legend.position = "none"                          # Move legend to bottom
  )
  