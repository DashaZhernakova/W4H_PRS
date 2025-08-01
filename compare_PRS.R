library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
setwd('/mnt/sannaLAB-Temp/dasha/PRS/')

results_long <- data.frame()
make_plots = F
prot_name = 'PSPN'
prot <- read.delim("data/wrong_ids_olink_clean_CVD+INF_rm_outliers_4sd_average_across_timepoints.txt", as.is = T, check.names = F, sep = "\t", colClasses = c(ID = "character"))
ukb_cis_pqtls <- read.delim("data/ukb_cis_pqtls.txt")

for (prot_name in colnames(prot)[2:ncol(prot)]){

  print(prot_name)
  
  if (! file.exists(paste0("results/PRSice/", prot_name, ".best")) || ! file.exists(paste0("results/Plink/", prot_name, ".5e-08.sscore"))){
    print ("File doesn't exist")
    next
  }
  prsice <- read.delim(paste0("results/PRSice/", prot_name, ".best"), header = T, sep = " ", colClasses = c(IID = "character"))
  plink_8 <- read.delim(paste0("results/Plink/", prot_name, ".5e-08.sscore"), header = T, colClasses = c(IID = "character"))
  plink_5 <- read.delim(paste0("results/Plink/", prot_name, ".0.00001.sscore"), header = T, colClasses = c(IID = "character"))
  plink_3 <- read.delim(paste0("results/Plink/", prot_name, ".0.001.sscore"), header = T, colClasses = c(IID = "character"))
  plink_4 <- read.delim(paste0("results/Plink/", prot_name, ".0.0001.sscore"), header = T, colClasses = c(IID = "character"))
  
  if ("NaN" %in% plink_8$SCORE1_AVG) next
  
  plink_merged <- full_join(
    full_join(plink_3[,c("IID",  "SCORE1_AVG")], plink_4[,c("IID", "SCORE1_AVG")], by = "IID", suffix = c(".3", ".4")),
    full_join(plink_5[,c("IID", "SCORE1_AVG")], plink_8[,c("IID",  "SCORE1_AVG")], by = "IID", suffix = c(".5", ".8")), 
    by = 'IID')
  
  
  all_merged <- full_join(prot[,c("ID", prot_name)], 
                          full_join(prsice[,c("IID", "PRS")], plink_merged),
                          by = c("ID" = "IID"))
  all_merged_long <- all_merged %>% pivot_longer(cols = c(PRS, SCORE1_AVG.3, SCORE1_AVG.4, SCORE1_AVG.5, SCORE1_AVG.8))
  all_merged_long$name <- gsub("PRS", "PRSice_PRS",all_merged_long$name)
  all_merged_long$name <- gsub("SCORE1_AVG", "Plink_PRS",all_merged_long$name)
  
  colnames(all_merged_long)[2] <- "prot"
  
  all_merged_long$correl <- NA
  for(label in unique(all_merged_long$name)){
    subs <- all_merged_long[all_merged_long$name == label, ]
    all_merged_long[all_merged_long$name == label, "correl"] <- cor(subs$prot, subs$value, use = 'complete.obs')
  }
  all_merged_long$title_correl <- paste0(all_merged_long$name, "; r = ", formatC(all_merged_long$correl, digits = 2))
  
  results_long <- rbind(results_long, cbind(protein = prot_name, type = "PRS vs prot", unique(all_merged_long[,c("name", "correl")])))
  
  all_merged_long2 <- all_merged %>% pivot_longer(cols = c(SCORE1_AVG.3, SCORE1_AVG.4, SCORE1_AVG.5, SCORE1_AVG.8))
  all_merged_long2$name <- gsub("SCORE1_AVG", "Plink_PRS",all_merged_long2$name)
  all_merged_long2$correl <- NA
  for(label in unique(all_merged_long2$name)){
    subs <- all_merged_long2[all_merged_long2$name == label, ]
    all_merged_long2[all_merged_long2$name == label, "correl"] <- cor(subs$PRS, subs$value, use = 'complete.obs')
  }
  all_merged_long2$title_correl <- paste0(all_merged_long2$name, "; r = ", formatC(all_merged_long2$correl, digits = 2))
  
  results_long <- rbind(results_long, cbind(protein = prot_name, type = "Plink vs PRSice", unique(all_merged_long2[,c("name", "correl")])))
  
  if (make_plots){
    prsice_cor <- unique(all_merged_long[all_merged_long$name == 'PRSice_PRS', "title_correl"])
    p1 <- ggplot(all_merged_long[all_merged_long$name != 'PRSice_PRS',], aes(x = value, y = prot)) + geom_point() + ylab(prot_name) +
      geom_smooth(method = 'lm') + facet_wrap(~title_correl) + theme_minimal() + ggtitle("Protein vs PRS\nPlink")
    p2 <- ggplot(all_merged_long[all_merged_long$name == 'PRSice_PRS',], aes(x = value, y = prot)) + geom_point() + ylab(prot_name) +
      geom_smooth(method = 'lm') + ggtitle(prsice_cor)+ theme_minimal() 
    p3 <- ggplot(all_merged_long2, aes(x = PRS, y = value)) + geom_point() + facet_wrap(~title_correl) +
      geom_smooth(method = 'lm') + ggtitle("PRSice vs Plink") + theme_minimal() + xlab("PRSice PRS")
    pdf(paste0("results/plots/", prot_name, ".PRS_vs_prot.pdf"), width = 10, height = 10)
    (p1 + ( (p2 + plot_spacer()) / plot_spacer())) / (p3+ plot_spacer())
    dev.off()
  }
}

write.table(results_long, file = "results/comparison_PRS.txt", quote = F, sep = "\t", row.names = FALSE)

results_long$ukb_cis <- ifelse(results_long$protein %in% ukb_cis_pqtls$protein, T, F)
ggplot(results_long[results_long$type == "Plink vs PRSice",], aes(x = name, y = correl)) + geom_violin(trim = F) + geom_boxplot(width = 0.3) + geom_jitter(alpha = 0.2) + theme_minimal()

ggplot(results_long[results_long$type == "Plink vs PRSice",], aes(x = name, y = correl,  color = ukb_cis)) + geom_boxplot(width = 0.3) + geom_jitter(alpha = 0.2) + theme_minimal()

############
## Compare PRSice microarray vs MGS
############

prot_name = 'PSPN'
prot <- read.delim("../olink/association_analysis/proteins_part_06.txt", as.is = T, check.names = F, sep = "\t", header = F)
ukb_cis_pqtls <- read.delim("data/ukb_cis_pqtls.txt")

for (prot_name in prot[,1]){
  
  print(prot_name)
  
  if (! file.exists(paste0("results/PRSice/", prot_name, ".best")) || ! file.exists(paste0("results/Plink/", prot_name, ".5e-08.sscore"))){
    print ("File doesn't exist")
    next
  }
  prsice_a <- read.delim(paste0("results/PRSice/", prot_name, ".best"), header = T, sep = " ", colClasses = c(IID = "character"))
  prsice_w <- read.delim(paste0("results_wgs/PRSice/", prot_name, ".best"), header = T, sep = " ", colClasses = c(IID = "character"))
  
  prsice_a$In_Regression <- NULL
  prsice_w$In_Regression <- NULL
  
  m <- inner_join(prsice_a,prsice_w, by = 'IID')
  c <- cor(m$PRS.x, m$PRS.y)
}  


