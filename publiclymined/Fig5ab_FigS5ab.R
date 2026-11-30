# Libraries
library(Seurat)
library(Matrix)
library(data.table)
library(dplyr)
library(ggplot2)
library(openxlsx)

# Colour palettes
celltype_palette <- c("CD8 T" = "#F0C808", "NK" = "#E8601C", "Treg" = "#0000FF", "CD4 T" = "#9D00FF",
                      "CAF" = "#F1A9A0", "Melanoma" = "#8B0000", "B" = "#33A02C", "Macrophage" = "#17807E",
                      "Endo" = "#8DD3C7")
age_cols <- c("<60 yrs" = "#2166ac", ">60 yrs" = "#d6604d")
tumour_order <- c("Mel72", "Mel88", "Mel94", "Mel89", "Mel58", "Mel60", "Mel84", "Mel53", "Mel80", "Mel82")

# Load data 
raw <- fread("GSE72056_melanoma_single_cell_revised_v2.txt.gz", header = FALSE, data.table = FALSE)
cells <- as.character(unlist(raw[1, -1]))
expr <- as.matrix(raw[-(1:4), -1]); storage.mode(expr) <- "double"
dimnames(expr) <- list(raw[-(1:4), 1], cells)
tpm <- rowsum(pmax(2^expr - 1, 0), group = rownames(expr), reorder = FALSE)
meta <- data.frame(tumor = paste0("Mel", as.integer(unlist(raw[2, -1]))), row.names = cells)
mel <- CreateSeuratObject(counts = Matrix(tpm, sparse = TRUE), meta.data = meta)

# Normalisation and clustering
mel <- NormalizeData(mel)
mel <- FindVariableFeatures(mel, nfeatures = 2000)
mel <- ScaleData(mel)
mel <- RunPCA(mel, npcs = 50)
mel <- RunUMAP(mel, dims = 1:5)
mel <- FindNeighbors(mel, dims = 1:5)
mel <- FindClusters(mel, resolution = 0.15)

# Patients with known age
mel <- subset(mel, subset = tumor %in% tumour_order)
mel$Age_group <- factor(ifelse(mel$tumor %in% c("Mel72", "Mel88", "Mel94"), "<60 yrs", ">60 yrs"),
                        levels = names(age_cols))

# T cell subclustering
tc <- subset(mel, subset = celltype %in% c("CD4 T", "CD8 T", "Treg"))
tc <- FindVariableFeatures(tc, nfeatures = 2000)
tc <- ScaleData(tc)
tc <- RunPCA(tc, npcs = 30)
tc <- FindNeighbors(tc, dims = 1:20)
tc <- FindClusters(tc, resolution = 0.8)
tc <- RunUMAP(tc, dims = 1:20)

# Fig 5a: UMAP of metastatic melanoma
DimPlot(mel, group.by = "celltype", cols = celltype_palette, raster = FALSE) |
  DimPlot(mel, group.by = "celltype", split.by = "Age_group", cols = celltype_palette, raster = FALSE)

# Fig 5b: mean TIGIT in Tregs per individual (plotted and tested by Student's t-test in GraphPad Prism)
treg <- subset(mel, subset = celltype == "Treg")
tigit_mean <- FetchData(treg, vars = c("Age_group", "tumor", "TIGIT"), layer = "data") %>%
  group_by(Age_group, tumor) %>% summarise(TIGIT = mean(TIGIT), .groups = "drop")
write.csv(tigit_mean, "Fig5b_TIGIT_mean_perIndividual.csv", row.names = FALSE)

# Fig S5a: marker gene expression across cell types
Idents(mel) <- "celltype"
DE_celltype <- FindAllMarkers(mel, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25) %>% filter(p_val_adj < 0.05)
write.xlsx(DE_celltype, "DE_celltype_melanoma.xlsx")

marker_genes <- list(
  "CD8 T" = c("CD3E", "CD8A", "NKG7", "CCL4", "GZMA", "IFNG"),
  "NK" = c("KLRF1", "GNLY", "KLRC1", "PRF1"),
  "Treg" = c("CD4", "FOXP3", "IL2RA", "CTLA4"),
  "CD4 T" = c("IL7R", "TCF7", "CD40LG"),
  "CAF" = c("COL1A1", "COL3A1", "DCN", "LUM"),
  "Melanoma" = c("MLANA", "TYR", "MIA", "CDH19"),
  "B" = c("BANK1", "MS4A1", "CD79A", "CD19"),
  "Macrophage" = c("CSF1R", "CD14", "CD163"),
  "Endo" = c("CDH5", "CLDN5", "VWF"))
genes <- unname(unlist(marker_genes))
dat <- LayerData(mel, assay = "RNA", layer = "data")[genes, ]
exp_mean <- t(apply(dat, 1, function(g) tapply(g, mel$celltype, mean)))
exp_pos <- t(apply(dat, 1, function(g) tapply(g, mel$celltype, function(x) 100 * mean(x > 0))))
mat <- data.frame(gene = factor(rep(genes, ncol(exp_mean)), levels = genes),
                  celltype = factor(rep(colnames(exp_mean), each = length(genes)), levels = names(celltype_palette)),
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

# Fig S5b: cell type frequency per patient
ggplot(mel@meta.data, aes(factor(tumor, levels = tumour_order), fill = celltype)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = celltype_palette) +
  facet_grid(~ Age_group, scales = "free_x", space = "free_x") +
  labs(x = NULL, y = "Frequency (%)", fill = NULL) +
  theme_classic()
