# Libraries
library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(clusrank)
library(scCustomize)
library(openxlsx)

# Colour palettes
imm_palette <- c(
  "CD14+ CD16- CD11c+" = "#B15928", "CD14- CD16+ CD11c+" = "#5E3C11", "Naive B cell" = "#F0C808",
  "Memory B cells" = "#E8601C", "Naive CD4+ T cell" = "#6BAED6", "CD4+ TCM" = "#2171B5",
  "CD4+ T effector" = "#08306B", "Treg" = "#0000FF", "CD8+ TCM" = "#33A02C", "NK-like CD8+ T cell" = "#A6D854",
  "CD8+ NKT" = "#145A32", "NK" = "#FF00FF", "NKT" = "#C51B8A", "ILC" = "#17BEBB")

# Load data
so <- readRDS("seurat_object.rds")

# Quality control
so <- subset(so, subset = Sample_Tag != "Multiplet" & Sample_Tag != "Undetermined" &
               nCount_RNA >= 1200 & nCount_RNA <= 60000 & nFeature_RNA >= 55 & nFeature_RNA <= 200)

# Separate AbSeq antibody features from RNA
counts <- LayerData(so, assay = "RNA", layer = "counts")
abseq <- grep("-pAbO$", rownames(counts), value = TRUE)
so[["ADT"]] <- CreateAssay5Object(counts = counts[abseq, ])
so[["RNA"]] <- CreateAssay5Object(counts = counts[setdiff(rownames(counts), abseq), ])
so <- NormalizeData(so, assay = "ADT", normalization.method = "CLR", margin = 2)
DefaultAssay(so) <- "RNA"

# Normalisation, integration and clustering (RNA only)
so_list <- SplitObject(so, split.by = "Sample_ID")
so_list <- lapply(so_list, function(x) FindVariableFeatures(NormalizeData(x), nfeatures = 2000))
features <- SelectIntegrationFeatures(so_list, nfeatures = 2000)
anchors <- FindIntegrationAnchors(so_list, anchor.features = features, reduction = "cca", dims = 1:30, k.anchor = 5)
so <- IntegrateData(anchors, dims = 1:30)
DefaultAssay(so) <- "integrated"
so <- ScaleData(so)
so <- RunPCA(so, npcs = 50)
so <- FindNeighbors(so, dims = 1:15)
so <- RunUMAP(so, dims = 1:15)
so <- FindClusters(so, resolution = 0.6)
DefaultAssay(so) <- "RNA"
so[["RNA"]] <- JoinLayers(so[["RNA"]])
so <- NormalizeData(so)

# Fig 5c: UMAP of HC and HCC PBMCs
so$celltypes <- factor(so$celltypes, levels = names(imm_palette))
DimPlot(so, reduction = "umap", group.by = "celltypes", cols = imm_palette, raster = FALSE)
DimPlot(so, reduction = "umap", group.by = "celltypes", split.by = "Sample_Name", cols = imm_palette, raster = FALSE)

# Fig 5d: TIGIT in Tregs, HC vs HCC (clustered Wilcoxon rank-sum test)
treg <- subset(so, subset = celltypes == "Treg")
treg_tigit <- FetchData(treg, vars = c("Sample_Name", "Sample_ID", "TIGIT"), layer = "data")
p_clus <- clusWilcox.test(x = treg_tigit$TIGIT, cluster = treg_tigit$Sample_ID,
                          group = treg_tigit$Sample_Name, method = "ds")$p.value
so$celltypes_split <- paste(so$Sample_Name, so$celltypes, sep = "_")
Idents(so) <- "celltypes_split"
VlnPlot(so, features = "TIGIT", idents = c("HC_Treg", "LC_Treg"), cols = c("darkcyan", "salmon"), adjust = 0.8) +
  stat_pvalue_manual(data.frame(group1 = "HC_Treg", group2 = "LC_Treg", p = signif(p_clus, 2),
                                y.position = max(treg_tigit$TIGIT) * 1.1), label = "p = {p}", tip.length = 0)

# Fig 5e: mean TIGIT in Tregs per individual (plotted and tested by Student's t-test in GraphPad Prism)
tigit_mean <- treg_tigit %>% group_by(Sample_Name, Sample_ID) %>% summarise(TIGIT = mean(TIGIT), .groups = "drop")
write.csv(tigit_mean, "Fig5e_TIGIT_mean_perIndividual.csv", row.names = FALSE)

# Fig S5d: cell type frequency per individual
ggplot(so@meta.data, aes(Sample_ID, fill = celltypes)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = imm_palette) +
  labs(x = NULL, y = "Frequency (%)", fill = NULL) +
  theme_classic()

# Fig S5c: marker gene expression across cell types
Idents(so) <- "celltypes"
DE_celltype <- FindAllMarkers(so, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) %>% filter(p_val_adj < 0.05)
write.xlsx(DE_celltype, "DE_celltype_HC_HCC.xlsx")

marker_genes <- list(
  "Pan-immune" = c("CD3D", "TRAC", "HLA-DRA"),
  "Naive B cell" = c("MS4A1", "CD79A", "IGHD-membrane", "TCL1A", "FCER2"),
  "Memory B cells" = c("IGHG1-secreted", "IGHA1-secreted", "JCHAIN"),
  "Naive CD4+ T cell" = c("CCR7", "SELL", "LEF1", "PIK3IP1"),
  "CD4+ TCM" = c("LTB", "TCF7"),
  "CD4+ T effector" = c("CD4", "IL7R", "TRAT1"),
  "Treg" = c("FOXP3", "CTLA4", "IL2RA"),
  "CD8+ TCM" = c("CD8A", "CD8B"),
  "CD8+ NKT" = c("GZMK", "KLRB1", "DUSP2"),
  "NK-like CD8+ T cell" = c("GZMH", "CX3CR1", "KLRG1"),
  "NKT" = c("TARP-refseq", "CCL5"),
  "NK" = c("KLRF1", "GNLY", "PRF1", "GZMB", "NKG7", "TBX21"),
  "ILC" = c("KLRC1"),
  "Pan-myeloid" = c("FCER1G", "ITGAX"),
  "CD14+ CD16- CD11c+" = c("CD14", "S100A9", "S100A12", "FCN1", "CD163"),
  "CD14- CD16+ CD11c+" = c("FCGR3A", "CXCL16", "VMO1"))
genes <- unname(unlist(marker_genes))
dat <- LayerData(so, assay = "RNA", layer = "data")[genes, ]
exp_mean <- t(apply(dat, 1, function(g) tapply(g, so$celltypes, mean)))
exp_pos <- t(apply(dat, 1, function(g) tapply(g, so$celltypes, function(x) 100 * mean(x > 0))))
mat <- data.frame(gene = factor(rep(genes, ncol(exp_mean)), levels = genes),
                  celltype = factor(rep(colnames(exp_mean), each = length(genes)), levels = names(imm_palette)),
                  exp_mean = as.vector(exp_mean), exp_pos = as.vector(exp_pos))
mat$exp_pos[mat$exp_pos < 1] <- NA
ggplot(mat) +
  geom_hline(yintercept = head(cumsum(lengths(marker_genes)), -1) + 0.5, colour = "lightgrey", linetype = "dashed") +
  geom_point(aes(celltype, gene, fill = exp_mean, size = exp_pos), colour = "black", shape = 21) +
  scale_fill_gradientn(colours = colorRampPalette(c("white", "#FDDBC7", "#F4A582", "#D6604D", "#B2182B"))(100),
                       limits = c(0, 3), oob = scales::squish, name = "Mean expression") +
  scale_size(range = c(0, 7), name = "Percent expressed") +
  coord_flip() +
  theme_bw(base_size = 15) +
  theme(axis.title = element_blank(), legend.position = "bottom", panel.grid = element_blank(),
        axis.text.x = element_text(angle = 270, hjust = 0, vjust = 0.5, colour = "black", face = "italic"),
        axis.text.y = element_text(colour = "black"))
