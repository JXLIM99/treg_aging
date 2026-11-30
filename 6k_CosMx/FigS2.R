source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")
list2env(readRDS("community_analysis.rds"), environment())

# Fig S2a-c: non-immune compartment
nonimmune_types <- c("Basal KC", "Suprabasal KC", "Tumour", "HairFollicle", "SweatGland", "SebaceousGland",
                     "Fibroblast", "Pericyte", "SMC", "LEC", "BEC", "Cycling")
NonIC <- process(subset(cosmx_obj, subset = FinalCellType %in% nonimmune_types), nd = 40)
DimPlot(NonIC, group.by = "FinalCellType", cols = all_palette, raster = TRUE) |
  DimPlot(NonIC, group.by = "FinalCellType", split.by = "Age_group", cols = all_palette, raster = TRUE)
freq_bar(NonIC@meta.data, "FinalCellType", all_palette)
write.xlsx(find_markers(NonIC, "FinalCellType"), "DE_NonIC_FinalCellType.xlsx")

nonimmune_markers <- list(
  "Basal KC" = c("COL17A1", "COL7A1", "ITGB4"), "Suprabasal KC" = c("KRT1", "KRT10", "CSTA"),
  Tumour = c("MLANA", "SOX10", "MLPH"), SweatGland = c("SCGB2A2", "PIP", "KRT19"),
  SebaceousGland = c("FADS2", "ACSBG1", "ALOX15B"), Fibroblast = c("COL1A1", "DCN", "COL6A3"),
  Pericyte = c("NOTCH3", "ITGA7", "ABCC9"), SMC = c("DES", "ACTG2", "MYH11"),
  LEC = c("CCL21", "PROX1", "LYVE1"), BEC = c("VWF", "PECAM1", "PODXL"),
  Cycling = c("H3C2", "HMGB2", "STMN1"))
marker_dotplot(cosmx_obj, "FinalCellType", nonimmune_markers, names(all_palette))

# Fig S2d-f: immune compartment
immune_types <- c("Treg", "CD4_Tfh", "CD4_T", "CD8_T", "NK", "B", "Plasma",
                  "Mac_RTM", "Mac_LAM", "Mac_SPP1", "Mac_ISG", "Mac_Reg", "Mac", "Mono", "Neutrophil",
                  "Mast", "cDC1", "cDC2", "AS_DC", "pDC", "Langerhans", "mregDC", "DC_ISG")
IC <- process(subset(cosmx_obj, subset = FinalCellType %in% immune_types), nd = 50)
DimPlot(IC, group.by = "FinalCellType", cols = all_palette, raster = TRUE) |
  DimPlot(IC, group.by = "FinalCellType", split.by = "Age_group", cols = all_palette, raster = TRUE)
freq_bar(IC@meta.data, "FinalCellType", all_palette)
write.xlsx(find_markers(IC, "FinalCellType"), "DE_IC_FinalCellType.xlsx")

immune_markers <- list(
  CD4_T = c("IL7R", "TCF7"), CD4_Tfh = c("CXCL13", "PDCD1", "TOX"), Treg = c("FOXP3", "IL2RA", "CTLA4"),
  CD8_T = c("GZMK", "NKG7", "CCL5"), NK = c("GNLY", "KLRD1", "KLRC3"),
  B = c("MS4A1", "BANK1", "CD22"), Plasma = c("MZB1", "DERL3", "SDC1"),
  Mac_RTM = c("STAB1", "F13A1", "MAF"), Mac_LAM = c("CHIT1", "CYP27A1", "TREM2"),
  Mac_SPP1 = c("SPP1", "CHI3L1", "LPL"), Mac_ISG = c("CXCL9", "CXCL10", "GBP1"),
  Mac_Reg = c("CCL18", "CCL13", "ENPP2"), Mac = c("C1QA", "C1QB", "C1QC"),
  Mono = c("FCN1", "SERPINA1", "LILRB2"), Neutrophil = c("CSF3R", "TNFRSF10C"),
  Mast = c("TPSAB1/2", "CPA3", "MS4A2"), cDC1 = c("XCR1", "CLEC9A", "BATF3"),
  cDC2 = c("CD1C", "CLEC10A", "MNDA"), AS_DC = c("FCER1A", "AXL", "SVIL"),
  pDC = c("LILRA4", "CLEC4C", "GZMB"), Langerhans = c("CD207", "CD1A", "FCGBP"),
  mregDC = c("CCL22", "LAMP3", "CCR7"), DC_ISG = c("NR4A3", "NAMPT", "IDO1"))
marker_dotplot(cosmx_obj, "FinalCellType", immune_markers, names(all_palette))

# Fig S2g: raw community composition ordered by hierarchical clustering
comp_bar(neighb, "cluster", order = avg_neighb$cluster[hc$order])

# Fig S2h: clustree
tree_df <- nb_prop %>% select(all_of(ct_cols), cluster, agglom28, community)
names(tree_df)[(ncol(tree_df) - 2):ncol(tree_df)] <- paste0("Communities", c(41, 28, 16))
clustree(tree_df, prefix = "Communities")

# Fig S2i: robustness to k (k = 250 vs k = 350)
cl_k350 <- run_phenograph(nb_prop[, ct_cols], k = 350)
avg_k350 <- nb_prop[, ct_cols] %>% mutate(cluster = cl_k350) %>%
  group_by(cluster) %>% summarise(across(everything(), mean))
comparing_k <- bind_rows(mutate(avg_neighb, k_value = 250), mutate(avg_k350, k_value = 350))
set.seed(1)
tsne_k <- Rtsne(as.matrix(comparing_k[, ct_cols]), perplexity = min(10, floor((nrow(comparing_k) - 1) / 3)),
                check_duplicates = FALSE)
comparing_k$tSNE1 <- tsne_k$Y[, 1]; comparing_k$tSNE2 <- tsne_k$Y[, 2]
ggplot(comparing_k, aes(tSNE1, tSNE2, colour = factor(k_value))) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = c("#00203FFF", "#ADEFD1FF"), name = "k value") +
  theme_classic()

# Fig S2j: community composition per patient
comp_bar(neighb, "community") + facet_wrap(~ factor(patient, levels = patient_order))
