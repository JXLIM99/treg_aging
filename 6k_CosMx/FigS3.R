source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")
cellchat_all <- readRDS("cellchat_by_age.rds")

# Fig S3a: differential interaction strength
netVisual_heatmap(cellchat_all$merged, measure = "weight", color.heatmap = c("blue", "red"),
                  title.name = "Differential interaction strength (<60 vs >60 yrs)")

# Fig S3b: outgoing and incoming interaction strength
g.under60 <- netAnalysis_signalingRole_scatter(cellchat_all[["<60 yrs"]], title = "<60 yrs")
g.over60 <- netAnalysis_signalingRole_scatter(cellchat_all[[">60 yrs"]], title = ">60 yrs")
xr <- range(c(g.under60$data$x, g.over60$data$x)); yr <- range(c(g.under60$data$y, g.over60$data$y))
(g.under60 + xlim(xr) + ylim(yr)) | (g.over60 + xlim(xr) + ylim(yr))

# Fig S3c: representative FOV of Treg distance zones
md <- cosmx_obj@meta.data %>%
  transmute(cellID = colnames(cosmx_obj), Patient_ID, Age_group,
            FOV_ID = paste(Patient_ID, fov, sep = "_"),
            FinalCellType = as.character(FinalCellType),
            community = as.character(community),
            X = x_slide_mm * 1000, Y = y_slide_mm * 1000,
            is_treg = FinalCellType == "Treg")
cosmx_obj$TregZoneLab <- ifelse(md$is_treg, "Treg", as.character(anchor_distance(md, md$is_treg)))
ImageDimPlot(cosmx_obj, fov = "B12_S4_MPN403", group.by = "TregZoneLab", size = 0.8, border.size = NA,
             cols = c("Treg" = "#3B2FE8", "<15um" = "#1B5E20", "15-50um" = "#4C9A52",
                      "50-100um" = "#9BC995", ">100um" = "#E3EFE1"))
