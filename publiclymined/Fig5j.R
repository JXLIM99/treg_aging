# Libraries
library(Seurat)
library(dplyr)

# Load data (published ageing PBMC cohort, MASS Pilot; existing cell type annotation)
so <- readRDS("seurat_object.rds")
DefaultAssay(so) <- "RNA"
so$Age_group <- factor(ifelse(so$Sample_Name == "HC", "<66", "85"), levels = c("<66", "85"))
so$donor <- sub("_.*", "", colnames(so))

# Fig 5j: mean TIGIT in Tregs per individual
treg <- subset(so, subset = celltypes == "Tregs")
tigit_mean <- FetchData(treg, vars = c("donor", "Age_group", "TIGIT"), layer = "data") %>%
  group_by(Age_group, donor) %>%
  summarise(TIGIT = mean(TIGIT), .groups = "drop")
write.csv(tigit_mean, "Fig5j_TIGIT_mean_Treg_perIndividual.csv", row.names = FALSE)

# Fig 5j: frequency of TIGIT+FOXP3+ cells among CD4+ T cells per individual
cd4 <- subset(so, subset = celltypes %in% c("CD4 TNaive", "CD4 TCM", "CD4 Teff", "CD4 TRM", "Tregs"))
tigit_foxp3 <- FetchData(cd4, vars = c("donor", "Age_group", "TIGIT", "FOXP3"), layer = "data") %>%
  group_by(Age_group, donor) %>%
  summarise(pct_TIGITpos_FOXP3pos = 100 * mean(TIGIT > 0 & FOXP3 > 0), .groups = "drop")
write.csv(tigit_foxp3, "Fig5j_TIGITpos_FOXP3pos_of_CD4_perIndividual.csv", row.names = FALSE)
