source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")

# Fig S1d: broad cell type marker dot plot
broad_markers <- list(
  "Basal KC" = c("KRT5", "KRT15", "COL17A1"), "Suprabasal KC" = c("KRT1", "KRT10", "CSTA"),
  Tumour = c("MLANA", "SOX10", "MLPH"), Adnexal = c("SCGB2A2", "ALOX15B", "KRT7"),
  Fibroblast = c("COL1A1", "DCN", "COL6A3"), Pericyte = c("NOTCH3", "TAGLN", "ITGA7"),
  LEC = c("CCL21", "PROX1", "LYVE1"), BEC = c("VWF", "PECAM1", "PLVAP"),
  T = c("CD3D", "CD3E", "IL7R"), Treg = c("FOXP3", "CTLA4", "IL2RA"), NK = c("GNLY", "NKG7", "KLRD1"),
  B = c("MS4A1", "CD19", "CD22"), Plasma = c("IGHG1/2", "IGHA1", "MZB1"),
  Macrophage = c("C1QC", "CD163", "CD14"), Mast = c("TPSAB1/2", "CPA3", "HDC"),
  cDC1 = c("CLEC9A", "XCR1", "IRF8"), cDC2 = c("CD1C", "FCER1A", "CLEC10A"),
  pDC = c("CLEC4C", "LILRA4", "PLD4"), mregDC = c("LAMP3", "CCR7", "CD83"),
  Cycling = c("H3C2", "MKI67", "TOP2A"))
marker_dotplot(cosmx_obj, "celltype_coarse", broad_markers, names(celltype_coarse_palette))

# Fig S1e: Treg marker expression
FeaturePlot_scCustom(cosmx_obj, features = c("CD4", "FOXP3", "IL2RA"), na_cutoff = 3,
                     max.cutoff = "q98", order = TRUE, na_color = "lightgray",
                     colors_use = viridis_light_high)

# Fig S1g: niche frequency per patient
freq_bar(cosmx_obj@meta.data, "niches", niches_palette)
