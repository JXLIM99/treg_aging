source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")
list2env(readRDS("community_analysis.rds"), environment())

# Fig 2a: tumour, vascular and immune hubs in a representative FOV
cosmx_obj$hub <- ifelse(cosmx_obj$community %in% c("1", "2", "9"), as.character(cosmx_obj$community), NA)
ImageDimPlot(cosmx_obj, fov = "B12_S4_MPN403", group.by = "hub", cols = community_palette[c("1", "2", "9")],
             na.value = "grey90", size = 0.6, border.size = NA, axes = FALSE)

# Fig 2b: composition of communities 1, 2 and 9
comp_bar(filter(neighb, community %in% c(1, 2, 9)), "community")

# Fig 2c-d: T cell distribution and ratios across communities
t_subsets <- c("CD4_T", "CD8_T", "Treg")
tcell_counts <- cosmx_obj@meta.data %>%
  mutate(community = as.character(community),
         FinalCellType = ifelse(FinalCellType == "CD4_Tfh", "CD4_T", as.character(FinalCellType))) %>%
  filter(community %in% hubs, FinalCellType %in% t_subsets) %>%
  count(Patient_ID, Age_group, community, FinalCellType) %>%
  complete(nesting(Patient_ID, Age_group), community = hubs, FinalCellType = t_subsets, fill = list(n = 0))

tcell_distribution <- tcell_counts %>%
  group_by(Patient_ID, FinalCellType) %>%
  mutate(pct_of_subset = 100 * n / sum(n)) %>% ungroup()
write.csv(tcell_distribution, "Fig2c_Tcell_distribution_perPatient.csv", row.names = FALSE)

ratio_pairs <- list(c("CD8_T", "CD4_T"), c("CD8_T", "Treg"), c("CD4_T", "Treg"))
tcell_ratios <- bind_rows(lapply(ratio_pairs, function(pr) {
  tcell_counts %>% select(-Age_group) %>%
    pivot_wider(names_from = FinalCellType, values_from = n) %>%
    transmute(Patient_ID, community, ratio = paste(pr, collapse = ":"),
              log2_ratio = log2((.data[[pr[1]]] + 0.5) / (.data[[pr[2]]] + 0.5)))
}))
write.csv(tcell_ratios, "Fig2d_Tcell_log2ratios_perPatient.csv", row.names = FALSE)

ggplot(tcell_distribution, aes(community, pct_of_subset)) +
  stat_summary(fun = mean, geom = "bar", fill = "grey80", colour = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.3) +
  geom_point(aes(colour = Age_group), position = position_jitter(width = 0.1)) +
  scale_colour_manual(values = age_cols) +
  facet_wrap(~ FinalCellType) +
  labs(x = "Community", y = "% of subset") +
  theme_classic()

# Fig 2e: CXCL9 expression in DCs and macrophages across communities
dc_types <- c("cDC1", "cDC2", "AS_DC", "pDC", "Langerhans", "mregDC", "DC_ISG")
mac_types <- c("Mac_RTM", "Mac_LAM", "Mac_SPP1", "Mac_ISG", "Mac_Reg", "Mac")
for (types in list(DC = dc_types, Mac = mac_types)) {
  r <- community_clusrank(cosmx_obj, types, "CXCL9")
  print(r$stats)
  print(ggplot(r$data, aes(community, value, fill = community)) +
          geom_violin(scale = "width", adjust = 0.5) +
          geom_jitter(width = 0.28, size = 0.5) +
          scale_fill_manual(values = community_palette) +
          stat_pvalue_manual(r$stats, label = "p", y.position = max(r$data$value) * 1.1, step.increase = 0.1) +
          labs(x = "Community", y = "CXCL9 expression") +
          theme_classic() + NoLegend())
}

# Fig 2f: CXCL9+ DC and macrophage frequency vs T cell frequency
cxcl9_counts <- LayerData(cosmx_obj, assay = "RNA", layer = "counts")["CXCL9", ]
cl <- data.frame(patient = cosmx_obj$Patient_ID, community = as.character(cosmx_obj$community),
                 ctype = as.character(cosmx_obj$FinalCellType), cxcl9 = as.numeric(cxcl9_counts)) %>%
  filter(community %in% hubs)

build_tab <- function(lineage_types) {
  cl %>% group_by(patient, community) %>%
    summarise(n_cells = n(),
              tcell_pct = 100 * mean(ctype %in% c("CD4_T", "CD8_T", "CD4_Tfh", "Treg")),
              n_lin = sum(ctype %in% lineage_types),
              cx9_frac = ifelse(n_lin >= 3, sum(ctype %in% lineage_types & cxcl9 >= 1) / n_lin, NA),
              .groups = "drop") %>%
    filter(n_cells >= 3, !is.na(cx9_frac)) %>%
    mutate(community = relevel(factor(community, levels = hubs), ref = "1"))
}

lrt_fit <- function(d) {
  m0 <- lmer(tcell_pct ~ community + (1 | patient), data = d)
  m1 <- lmer(tcell_pct ~ community + cx9_frac + (1 | patient), data = d)
  a <- anova(m0, m1)
  data.frame(chisq = a$Chisq[2], df = a$Df[2], p = a$`Pr(>Chisq)`[2], slope = fixef(m1)[["cx9_frac"]])
}

partial_resid <- function(d) {
  d$y_resid <- residuals(lmer(tcell_pct ~ community + (1 | patient), data = d))
  d$x_resid <- residuals(lmer(cx9_frac ~ community + (1 | patient), data = d))
  d
}

lrt_res <- bind_rows(DC = lrt_fit(build_tab(dc_types)), Mac = lrt_fit(build_tab(mac_types)), .id = "population")
print(lrt_res)
resid_df <- bind_rows(DC = partial_resid(build_tab(dc_types)), Mac = partial_resid(build_tab(mac_types)),
                      .id = "population")
ggplot(resid_df, aes(100 * x_resid, y_resid)) +
  geom_smooth(method = "lm", colour = "black") +
  geom_point(aes(colour = community, shape = patient), size = 3) +
  scale_colour_manual(values = community_palette) +
  facet_wrap(~ population, scales = "free_x") +
  labs(x = "CXCL9+ cells, % of lineage (adjusted)", y = "T cells, % (adjusted)") +
  theme_classic()

# Fig 2g: Treg subclustering
treg_obj <- subset(cosmx_obj, subset = FinalCellType == "Treg")
DefaultAssay(treg_obj) <- "RNA"
treg_obj <- NormalizeData(treg_obj)
treg_obj <- FindVariableFeatures(treg_obj)
treg_obj <- ScaleData(treg_obj)
treg_obj <- RunPCA(treg_obj, npcs = 20)
treg_obj <- RunHarmony(treg_obj, group.by.vars = "Patient_ID")
treg_obj <- RunUMAP(treg_obj, reduction = "harmony", dims = 1:6)
treg_obj <- FindNeighbors(treg_obj, reduction = "harmony", dims = 1:6)
treg_obj <- FindClusters(treg_obj, resolution = 0.5)
DimPlot(treg_obj, group.by = "RNA_snn_res.0.5", label = TRUE)

# Fig 2h: Slingshot trajectories
naive_markers <- c("CCR7", "SELL", "TCF7", "LEF1", "IL7R", "KLF2", "BACH2")
sce <- as.SingleCellExperiment(treg_obj, assay = "RNA")
reducedDim(sce, "DR") <- Embeddings(treg_obj, "harmony")[, 1:6]
reducedDim(sce, "UMAP") <- Embeddings(treg_obj, "umap")
sce$cluster <- as.character(treg_obj$RNA_snn_res.0.5)
naive_score <- Matrix::colMeans(logcounts(sce)[intersect(naive_markers, rownames(sce)), ])
start_cluster <- names(which.max(tapply(naive_score, sce$cluster, mean)))
sce <- slingshot(sce, clusterLabels = "cluster", reducedDim = "DR", start.clus = start_cluster,
                 approx_points = 150, extend = "n")
sds <- SlingshotDataSet(sce)
umap_curves <- embedCurves(sce, "UMAP")
curve_df <- bind_rows(lapply(seq_along(slingCurves(umap_curves)), function(i) {
  s <- slingCurves(umap_curves)[[i]]$s[slingCurves(umap_curves)[[i]]$ord, ]
  data.frame(UMAP_1 = s[, 1], UMAP_2 = s[, 2], lineage = paste0("Lineage", i))
}))
DimPlot(treg_obj, group.by = "RNA_snn_res.0.5") +
  geom_path(data = curve_df, aes(UMAP_1, UMAP_2, group = lineage), inherit.aes = FALSE, linewidth = 1)

state_lab <- c("0" = "Naive", "3" = "Effector", "2" = "Transition", "1" = "exTreg")
treg_obj$state <- factor(state_lab[as.character(treg_obj$RNA_snn_res.0.5)], levels = state_lab)
treg_obj@meta.data %>% count(Patient_ID, Age_group, state) %>%
  group_by(Patient_ID) %>% mutate(pct = 100 * n / sum(n)) %>%
  ggplot(aes(factor(Patient_ID, levels = patient_order), pct, fill = state)) +
  geom_col() +
  labs(x = NULL, y = "% of Tregs") +
  theme_classic()

# Fig 2i: naive and effector marker expression across Treg subclusters
state_markers <- c("KLF2", "SELL", "CCR7", "TCF7", "LEF1", "FOXP3", "CTLA4", "IKZF2", "IL2RA",
                   "TNFRSF9", "TNFRSF18", "TIGIT", "PDCD1", "TNFRSF8", "LAG3", "HAVCR2", "HLA-DRA")
avg <- AverageExpression(treg_obj, features = intersect(state_markers, rownames(treg_obj)),
                         group.by = "RNA_snn_res.0.5", assays = "RNA", layer = "data")$RNA
pheatmap(t(scale(t(as.matrix(avg)))), cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), border_color = NA)

# Fig 2j: differentially expressed genes across Treg subclusters
Idents(treg_obj) <- "RNA_snn_res.0.5"
DE_TregCluster <- FindAllMarkers(treg_obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25) %>%
  filter(p_val_adj < 0.05)
write.xlsx(DE_TregCluster, "DE_TregCluster.xlsx")
top_genes <- DE_TregCluster %>% group_by(cluster) %>% slice_max(avg_log2FC, n = 10) %>% pull(gene) %>% unique()
avg <- AverageExpression(treg_obj, features = top_genes, group.by = "RNA_snn_res.0.5",
                         assays = "RNA", layer = "data")$RNA
pheatmap(t(scale(t(as.matrix(avg)))), cluster_rows = FALSE, cluster_cols = FALSE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), border_color = NA)

saveRDS(list(treg_obj = treg_obj, sce = sce, sds = sds), "treg_trajectory.rds")
