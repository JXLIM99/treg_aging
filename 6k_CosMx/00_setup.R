# Libraries
library(Seurat)
library(harmony)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(scCustomize)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(pheatmap)
library(RColorBrewer)
library(data.table)
library(dbscan)
library(Rphenograph)
library(clustree)
library(Rtsne)
library(clusrank)
library(ggpubr)
library(lme4)
library(SingleCellExperiment)
library(slingshot)
library(tradeSeq)
library(CellChat)
library(RANN)
library(openxlsx)

options(future.globals.maxSize = 8000 * 1024^2)

# Colour palettes
celltype_coarse_palette <- c(
  "Adnexal" = "#2F4F4F", "Basal KC" = "#7F7F7F", "Suprabasal KC" = "#C7C7C7",
  "Tumour" = "#8B0000", "Fibroblast" = "#F1A9A0", "Pericyte" = "#3F007D",
  "BEC" = "#2AB0C5", "LEC" = "#8DD3C7", "Treg" = "#0000FF", "T" = "#9D00FF",
  "NK" = "#FF00FF", "B" = "#E8601C", "Plasma" = "#F0C808", "Mast" = "#145A32",
  "Macrophage" = "#17807E", "cDC2" = "#33A02C", "cDC1" = "#B2DF8A", "pDC" = "#A6D854",
  "mregDC" = "#B15928", "Cycling" = "#4B0082")

all_palette <- c(
  "Basal KC" = "#BDBDBD", "Suprabasal KC" = "#4A4A4A", "Tumour" = "#7A0016",
  "HairFollicle" = "#8C5E3C", "SweatGland" = "#E8C547", "SebaceousGland" = "#F7EBBF",
  "Fibroblast" = "#F1A9A0", "Pericyte" = "#C25E00", "SMC" = "#BFA06B",
  "LEC" = "#7FB2E5", "BEC" = "#0B4F9C",
  "Treg" = "#3B2FE8", "CD4_Tfh" = "#9B30FF", "CD4_T" = "#D9A0FF", "CD8_T" = "#F2C6E8", "NK" = "#FF00FF",
  "B" = "#E8601C", "Plasma" = "#F5A623",
  "Mac_RTM" = "#00494E", "Mac_LAM" = "#1B9E8F", "Mac_SPP1" = "#7FD4C1", "Mac_ISG" = "#2E6E3F",
  "Mac_Reg" = "#D7E8A0", "Mac" = "#9FBF3B", "Mono" = "#5CA904", "Neutrophil" = "#00E5B0", "Mast" = "#E7298A",
  "cDC1" = "#2C1E5C", "cDC2" = "#6A4FA3", "AS_DC" = "#9333A8", "pDC" = "#8B1A6B",
  "Langerhans" = "#AD1457", "mregDC" = "#D4739A", "DC_ISG" = "#F48FB1",
  "Cycling" = "#4B0082")

niches_palette <- c("1" = "#442288", "2" = "#6CA2EA", "3" = "#B5D33D", "4" = "#FED23F",
                    "5" = "#EB7D5B", "6" = "#882255", "7" = "#117733", "8" = "#DDCC77")

community_palette <- c(
  "1" = "#772288", "2" = "#332288", "3" = "#6CA2EA", "4" = "#88CCEE", "5" = "#44AA99",
  "6" = "#117733", "7" = "#B5D33D", "8" = "#999933", "9" = "#DDCC77", "10" = "#FED23F",
  "11" = "#EB7D5B", "12" = "#CC6677", "13" = "#882255", "14" = "#AA4499", "15" = "#D67BC5",
  "16" = "#9E6BB5")

age_cols <- c("<60 yrs" = "#2166ac", ">60 yrs" = "#d6604d")
patient_order <- c("Pt1", "Pt3", "Pt5", "Pt2", "Pt4", "Pt6")
hubs <- c("1", "2", "9")

# Helper functions
process <- function(so, nd) {
  DefaultAssay(so) <- "RNA"
  if ("SCT" %in% Assays(so)) so[["SCT"]] <- NULL
  so@reductions <- list(); so@graphs <- list(); so@neighbors <- list()
  so[["RNA"]] <- JoinLayers(so[["RNA"]])
  so[["RNA"]] <- split(so[["RNA"]], f = so$Patient_ID)
  so <- SCTransform(so, assay = "RNA", verbose = FALSE)
  so <- RunPCA(so, npcs = min(50, ncol(so) - 1), verbose = FALSE)
  so <- RunHarmony(so, group.by.vars = "Patient_ID", reduction.use = "pca",
                   dims.use = 1:nd, reduction.save = "harmony")
  so <- RunUMAP(so, reduction = "harmony", dims = 1:nd)
  so <- FindNeighbors(so, reduction = "harmony", dims = 1:nd)
  so[["RNA"]] <- JoinLayers(so[["RNA"]])
  NormalizeData(so, assay = "RNA")
}

find_markers <- function(so, ident) {
  Idents(so) <- ident
  FindAllMarkers(so, assay = "RNA", slot = "data", only.pos = TRUE,
                 min.pct = 0.1, logfc.threshold = 0.25) %>% filter(p_val_adj < 0.05)
}

freq_bar <- function(md, fill_col, palette) {
  md %>% mutate(Patient_ID = factor(Patient_ID, levels = patient_order)) %>%
    ggplot(aes(Patient_ID, fill = .data[[fill_col]])) +
    geom_bar(position = "fill") +
    scale_y_continuous(labels = scales::percent_format()) +
    scale_fill_manual(values = palette) +
    labs(x = NULL, y = "Frequency (%)", fill = NULL) +
    theme_classic()
}

marker_dotplot <- function(obj, group_col, markers, levels_use) {
  markers <- lapply(markers, function(g) g[g %in% rownames(obj)])
  features <- unname(unlist(markers))
  keep <- which(as.character(obj@meta.data[[group_col]]) %in% names(markers))
  dat <- LayerData(obj, assay = "RNA", layer = "data")[features, keep, drop = FALSE]
  ct <- factor(as.character(obj@meta.data[[group_col]])[keep], levels = names(markers))
  exp_mean <- t(apply(dat, 1, function(g) tapply(g, ct, mean)))
  exp_pos <- t(apply(dat, 1, function(g) tapply(g, ct, function(x) 100 * mean(x > 0))))
  mat <- data.frame(gene = factor(rep(features, ncol(exp_mean)), levels = features),
                    celltype = factor(rep(colnames(exp_mean), each = length(features)),
                                      levels = intersect(levels_use, colnames(exp_mean))),
                    exp_mean = as.vector(exp_mean), exp_pos = as.vector(exp_pos))
  mat$exp_pos[mat$exp_pos < 1] <- NA
  hlines <- head(cumsum(lengths(markers)), -1) + 0.5
  ggplot(mat) +
    geom_hline(yintercept = hlines, colour = "lightgrey", linetype = "dashed") +
    geom_point(aes(celltype, gene, fill = exp_mean, size = exp_pos), colour = "black", shape = 21) +
    scale_fill_gradientn(colours = colorRampPalette(c("white", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(100),
                         limits = c(0, 3), oob = scales::squish, name = "Mean expression") +
    scale_size(range = c(0, 7), name = "Percent expressed") +
    coord_flip() +
    theme_bw(base_size = 15) +
    theme(axis.title = element_blank(), legend.position = "bottom", panel.grid = element_blank(),
          axis.text.x = element_text(angle = 270, hjust = 0, vjust = 0.5, colour = "black", face = "italic"),
          axis.text.y = element_text(colour = "black"),
          panel.border = element_rect(linewidth = 1.2, colour = "black"))
}

comp_bar <- function(df, x, fill = "cellType", order = NULL) {
  df[[x]] <- factor(df[[x]], levels = if (is.null(order)) sort(unique(df[[x]])) else order)
  ggplot(df, aes(.data[[x]], fill = .data[[fill]])) +
    geom_bar(position = "fill") +
    scale_fill_manual(values = all_palette) +
    scale_y_continuous(labels = scales::percent) +
    coord_flip() +
    labs(x = "Community", y = "Percentage distribution", fill = NULL) +
    theme_classic()
}

community_clusrank <- function(obj, types, gene, comms = hubs) {
  d <- FetchData(obj, vars = c(gene, "community", "Patient_ID", "FinalCellType")) %>%
    filter(FinalCellType %in% types, community %in% comms)
  names(d)[1] <- "value"
  d$community <- as.character(d$community)
  res <- bind_rows(lapply(combn(comms, 2, simplify = FALSE), function(pr) {
    s <- filter(d, community %in% pr)
    data.frame(group1 = pr[1], group2 = pr[2],
               p = clusWilcox.test(value ~ community + cluster(Patient_ID), data = s, method = "ds")$p.value)
  }))
  res$p.adj <- p.adjust(res$p, "BH")
  list(data = d, stats = res)
}

process_cellchat <- function(so) {
  data.input <- GetAssayData(so, assay = "RNA", layer = "data")
  meta <- so@meta.data
  meta$FinalCellType <- droplevels(as.factor(meta$FinalCellType))
  meta$samples <- factor(meta$sample_id)
  spatial.locs <- data.frame(x = meta$x_slide_mm * 1000, y = meta$y_slide_mm * 1000, row.names = rownames(meta))
  spatial.factors <- data.frame(ratio = 1, tol = 0, row.names = levels(meta$samples))
  cc <- createCellChat(object = data.input, meta = meta, group.by = "FinalCellType", datatype = "spatial",
                       coordinates = spatial.locs, spatial.factors = spatial.factors)
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "truncatedMean", trim = 0.1, distance.use = TRUE,
                          interaction.range = 250, scale.distance = 0.14, k.min = 3,
                          contact.dependent = TRUE, contact.range = 15, population.size = FALSE)
  cc <- filterCommunication(cc, min.cells = 3)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  netAnalysis_computeCentrality(cc, slot.name = "netP")
}

run_by_age <- function(so) {
  cc <- lapply(c("<60 yrs" = "<60 yrs", ">60 yrs" = ">60 yrs"), function(g) process_cellchat(subset(so, subset = Age_group == g)))
  group.new <- union(levels(cc[[1]]@idents), levels(cc[[2]]@idents))
  cc <- lapply(cc, liftCellChat, group.new = group.new)
  c(cc, list(merged = mergeCellChat(cc, add.names = names(cc))))
}

zone_levels <- c("<15um", "15-50um", "50-100um", ">100um")
anchor_distance <- function(md, anchor) {
  d <- rep(NA_real_, nrow(md))
  for (i in split(seq_len(nrow(md)), md$Patient_ID)) {
    a <- i[anchor[i]]
    if (length(a) < 3) next
    nn <- nn2(as.matrix(md[a, c("X", "Y")]), as.matrix(md[i, c("X", "Y")]), k = 2)
    self <- md$cellID[a][nn$nn.idx[, 1]] == md$cellID[i]
    d[i] <- ifelse(self, nn$nn.dists[, 2], nn$nn.dists[, 1])
  }
  factor(as.character(cut(d, c(-Inf, 15, 50, 100, Inf), labels = zone_levels)), levels = zone_levels)
}
