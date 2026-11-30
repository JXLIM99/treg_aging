source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")
list2env(readRDS("treg_trajectory.rds"), environment())

# Spatially informed CellChat
cosmx_obj$sample_id <- paste(cosmx_obj$slide_ID_numeric, cosmx_obj$Patient_ID, cosmx_obj$tissue, sep = "_")
Idents(cosmx_obj) <- "FinalCellType"
cellchat_all <- run_by_age(cosmx_obj)

saveRDS(cellchat_all, "cellchat_by_age.rds")

# Fig 3a: Treg as receiver, <60 vs >60 yrs
netVisual_bubble(cellchat_all$merged, targets.use = "Treg", comparison = c(1, 2),
                 max.dataset = 2, angle.x = 90, remove.isolate = TRUE,
                 title.name = "Treg as receiver (<60 vs >60 yrs)", color.text = unname(age_cols))

# Fig 3b: ligand and receptor transcripts in representative FOVs
zoom_interaction <- function(obj, cells, molecules, pad_um = 30, fov = "B12_S4_MPN403") {
  xy <- GetTissueCoordinates(obj[[fov]], which = "centroids")
  xy <- xy[xy$cell %in% cells, ]
  obj[["zoom"]] <- Crop(obj[[fov]], x = range(xy$x) + c(-1, 1) * pad_um / 0.12028,
                        y = range(xy$y) + c(-1, 1) * pad_um / 0.12028, coords = "plot")
  ImageDimPlot(obj, fov = "zoom", group.by = "FinalCellType", cols = all_palette, border.color = "black",
               molecules = molecules, mols.cols = c("red", "cyan"), mols.size = 0.8, axes = FALSE)
}

# Fig 3c: Treg gene expression along the effector trajectory by age
sce$Age_group <- factor(treg_obj$Age_group, levels = c("<60 yrs", ">60 yrs"))
traj_genes <- c("FOXP3", "IKZF2", "IL2RA", "TIGIT")
sce_ts <- fitGAM(counts = counts(sce), sds = sds, conditions = sce$Age_group, nknots = 5,
                 offset = log(colSums(counts(sce))), genes = which(rownames(sce) %in% traj_genes))
age_test <- conditionTest(sce_ts, lineages = TRUE)
print(age_test)

pt <- slingPseudotime(sds)
eff_lineage <- which(sapply(slingLineages(sds), function(l) tail(l, 1)) == "3")
cells_eff <- data.frame(cell = rownames(pt), pseudotime = pt[, eff_lineage]) %>%
  filter(!is.na(pseudotime)) %>%
  mutate(age = treg_obj@meta.data[cell, "Age_group"], state = treg_obj@meta.data[cell, "state"]) %>%
  filter(state %in% c("Naive", "Transition", "Effector"))
expr <- FetchData(treg_obj, vars = traj_genes, layer = "data", cells = cells_eff$cell)
gdf <- cbind(cells_eff, expr) %>% pivot_longer(all_of(traj_genes), names_to = "gene") %>%
  mutate(gene = factor(gene, levels = traj_genes), age = factor(age, levels = c("<60 yrs", ">60 yrs")))
p_genes <- ggplot(gdf, aes(pseudotime, value, colour = age, fill = age)) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 5), linewidth = 0.9, alpha = 0.15) +
  facet_grid(gene ~ ., scales = "free_y", switch = "y") +
  scale_colour_manual(values = age_cols) + scale_fill_manual(values = age_cols) +
  labs(x = NULL, y = "Normalized expression level") +
  theme_classic()
p_strip <- ggplot(cells_eff, aes(pseudotime, factor(age, levels = c("<60 yrs", ">60 yrs")), colour = state)) +
  geom_jitter(height = 0.3, width = 0, size = 0.6) +
  scale_colour_manual(values = c(Naive = "#BDBDBD", Transition = "#D6604D", Effector = "#F4A582")) +
  labs(x = "Pseudotime", y = NULL) +
  theme_classic()
p_genes / p_strip + plot_layout(heights = c(4, 1.2))

# Treg zone analysis
md <- cosmx_obj@meta.data %>%
  transmute(cellID = colnames(cosmx_obj), Patient_ID, Age_group,
            FOV_ID = paste(Patient_ID, fov, sep = "_"),
            FinalCellType = as.character(FinalCellType),
            community = as.character(community),
            X = x_slide_mm * 1000, Y = y_slide_mm * 1000,
            is_treg = FinalCellType == "Treg")
treg_fovs <- md %>% group_by(FOV_ID) %>% filter(sum(is_treg) >= 1) %>% pull(FOV_ID) %>% unique()

treg_zones <- function(md, anchor) {
  zone <- anchor_distance(md, anchor)
  anchors_fov <- tapply(anchor, md$FOV_ID, sum)
  keep_fov <- intersect(treg_fovs, names(anchors_fov)[anchors_fov >= 1])
  keep_fov <- keep_fov[!sub("_.*", "", keep_fov) %in% names(which(tapply(anchor, md$Patient_ID, sum) < 3))]
  md %>% mutate(TregZone = zone, is_anchor = anchor) %>%
    filter(FOV_ID %in% keep_fov, !is.na(TregZone)) %>%
    mutate(FinalCellType = ifelse(is_anchor, paste0(FinalCellType, "_anchor"), FinalCellType)) %>%
    count(Patient_ID, Age_group, FOV_ID, TregZone, FinalCellType) %>%
    complete(nesting(Patient_ID, Age_group, FOV_ID), TregZone, FinalCellType, fill = list(n = 0)) %>%
    group_by(FOV_ID, FinalCellType) %>%
    mutate(type_cells = sum(n), freq = ifelse(type_cells > 0, 100 * n / type_cells, NA)) %>%
    ungroup()
}

zone_ttest <- function(cnt) {
  pt <- cnt %>% filter(is.finite(freq)) %>%
    group_by(FinalCellType, TregZone, Age_group, Patient_ID) %>%
    summarise(freq = mean(freq), .groups = "drop")
  st <- pt %>% group_by(FinalCellType, TregZone) %>%
    filter(sum(Age_group == "<60 yrs") >= 2, sum(Age_group == ">60 yrs") >= 2, any(freq != 0)) %>%
    summarise(mean_under60 = mean(freq[Age_group == "<60 yrs"]), mean_over60 = mean(freq[Age_group == ">60 yrs"]),
              p_ttest = t.test(freq[Age_group == ">60 yrs"], freq[Age_group == "<60 yrs"], var.equal = TRUE)$p.value,
              .groups = "drop")
  list(per_patient = pt, stats = st)
}

zone_results <- lapply(setNames(hubs, paste0("C", hubs)), function(k)
  zone_ttest(treg_zones(md, md$is_treg & md$community == k)))
for (k in names(zone_results)) {
  write.csv(zone_results[[k]]$per_patient, paste0("TregZone_", k, "_perPatient.csv"), row.names = FALSE)
  write.csv(zone_results[[k]]$stats, paste0("TregZone_", k, "_stats.csv"), row.names = FALSE)
}

# Fig 3d-f, S3d-f: cell type frequency across distance zones from Tregs in C1, C2 and C9
zone_profile <- function(res, title) {
  pt <- filter(res$per_patient, !grepl("_anchor$", FinalCellType))
  stars <- res$stats %>% filter(p_ttest < 0.05) %>%
    mutate(star = as.character(cut(p_ttest, c(-Inf, 0.001, 0.01, 0.05), c("***", "**", "*"))))
  ggplot(pt, aes(TregZone, freq, colour = factor(Age_group, levels = c("<60 yrs", ">60 yrs")),
                 group = factor(Age_group, levels = c("<60 yrs", ">60 yrs")))) +
    stat_summary(fun = mean, geom = "line", position = position_dodge(0.3)) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, position = position_dodge(0.3)) +
    geom_point(position = position_dodge(0.3), size = 1, alpha = 0.6) +
    geom_text(data = filter(stars, !grepl("_anchor$", FinalCellType)), aes(TregZone, Inf, label = star),
              inherit.aes = FALSE, vjust = 1.2) +
    facet_wrap(~ FinalCellType, scales = "free_y", ncol = 6) +
    scale_colour_manual(values = age_cols, name = NULL) +
    labs(x = "Distance to Treg", y = "Frequency (%)", title = title) +
    theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
for (k in names(zone_results)) print(zone_profile(zone_results[[k]], k))

# Fig 3g: TIGIT, PDCD1 and TNFRSF8 in Tregs across C1, C2 and C9
treg_hub <- subset(cosmx_obj, subset = FinalCellType == "Treg" & community %in% hubs)
treg_hub$community <- droplevels(treg_hub$community)
vln_list <- lapply(c("TIGIT", "PDCD1", "TNFRSF8"), function(g) {
  r <- community_clusrank(treg_hub, "Treg", g)
  ymax <- max(r$data$value)
  VlnPlot(treg_hub, features = g, group.by = "community", cols = community_palette, log = FALSE, adjust = 0.4) +
    stat_pvalue_manual(r$stats %>% mutate(label = ifelse(p.adj < 0.05, signif(p.adj, 2), "ns")),
                       label = "label", y.position = ymax * c(1.08, 1.18, 1.28)) +
    labs(x = NULL, y = paste(g, "expression")) + NoLegend()
})
wrap_plots(vln_list, nrow = 1)

# Fig 3h-j: Treg as receiver within C2, C1 and C9
community_types <- list(
  "1" = c("Treg", "CD8_T", "Mac", "Mac_RTM", "Mac_LAM", "Mac_ISG", "Mono", "Fibroblast", "Tumour"),
  "2" = c("Treg", "CD8_T", "CD4_T", "Mac", "Mac_RTM", "cDC2", "Mono", "Fibroblast", "Tumour", "Pericyte", "BEC"),
  "9" = c("CD4_T", "CD4_Tfh", "Treg", "CD8_T", "NK", "B", "Plasma", "Mac", "Mac_RTM", "Mac_LAM",
          "Mac_ISG", "Mac_Reg", "Mono", "cDC1", "cDC2", "mregDC", "DC_ISG", "pDC", "Langerhans", "Fibroblast"))
cellchat_comm <- lapply(names(community_types), function(k) {
  so <- subset(cosmx_obj, subset = community == k & FinalCellType %in% community_types[[k]])
  so$FinalCellType <- droplevels(factor(so$FinalCellType))
  run_by_age(so)
})
names(cellchat_comm) <- paste0("C", names(community_types))
for (k in c("C2", "C1", "C9")) {
  print(netVisual_bubble(cellchat_comm[[k]]$merged, targets.use = "Treg",
                         comparison = c(1, 2), max.dataset = 2, angle.x = 90, remove.isolate = TRUE,
                         title.name = paste("Treg as receiver within", k), color.text = unname(age_cols)))
}
