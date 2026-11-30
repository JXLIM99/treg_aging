source("00_setup.R")
cosmx_obj <- readRDS("cosmx_processed.rds")
list2env(readRDS("community_analysis.rds"), environment())

# Fig 1a: UMAP of broad cell types
DimPlot(cosmx_obj, group.by = "celltype_coarse", cols = celltype_coarse_palette, raster = TRUE) |
  DimPlot(cosmx_obj, group.by = "celltype_coarse", split.by = "Age_group",
          cols = celltype_coarse_palette, raster = TRUE)

# Fig 1b: broad cell type frequency per patient
freq_bar(cosmx_obj@meta.data, "celltype_coarse", celltype_coarse_palette)

# Fig 1c-d: spatial niches and cell types
ImageDimPlot(cosmx_obj, fov = "B12_S4_MPN403", group.by = "niches", cols = niches_palette,
             size = 0.3, border.size = NA, axes = FALSE)
ImageDimPlot(cosmx_obj, fov = "B12_S4_MPN403", group.by = "celltype_coarse", cols = celltype_coarse_palette,
             size = 0.3, border.size = NA, axes = FALSE)

# Fig 1e: cell type enrichment in niches
niche_heatmap <- function(obj, niche_palette, cell_palette, star_min_z = 0.5) {
  meta <- obj@meta.data %>%
    transmute(niche = factor(niches, levels = names(niche_palette)),
              celltype = factor(celltype_coarse, levels = names(cell_palette)),
              patient = Patient_ID) %>%
    filter(!is.na(niche), !is.na(celltype))
  mat <- meta %>% count(niche, celltype) %>% complete(niche, celltype, fill = list(n = 0)) %>%
    group_by(niche) %>% mutate(prop = n / sum(n)) %>% ungroup() %>%
    select(-n) %>% pivot_wider(names_from = celltype, values_from = prop) %>%
    tibble::column_to_rownames("niche") %>% as.matrix()
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  z <- scale(mat); z[is.na(z)] <- 0
  pp <- meta %>% count(patient, niche, celltype) %>%
    complete(patient, niche, celltype, fill = list(n = 0)) %>%
    group_by(patient, niche) %>% mutate(prop = n / sum(n)) %>% ungroup() %>% filter(!is.na(prop))
  st <- expand.grid(niche = rownames(z), celltype = colnames(z), stringsAsFactors = FALSE)
  st$p <- mapply(function(nc, ct) {
    x <- pp$prop[pp$niche == nc & pp$celltype == ct]
    y <- pp$prop[pp$niche != nc & pp$celltype == ct]
    suppressWarnings(wilcox.test(x, y, alternative = "greater")$p.value)
  }, st$niche, st$celltype)
  st$p_adj <- p.adjust(st$p, "BH")
  st$z <- z[cbind(st$niche, st$celltype)]
  st$star <- case_when(is.na(st$p_adj) | abs(st$z) < star_min_z ~ "",
                       st$p_adj < 0.001 ~ "***", st$p_adj < 0.01 ~ "**", st$p_adj < 0.05 ~ "*", TRUE ~ "")
  stars <- matrix("", nrow(z), ncol(z), dimnames = dimnames(z))
  stars[cbind(st$niche, st$celltype)] <- st$star
  row_hc <- hclust(dist(z), method = "complete")
  col_ord <- order(match(apply(z, 2, which.max), rev(row_hc$order)), -apply(z, 2, max))
  z <- z[, col_ord]; stars <- stars[, col_ord]
  ht <- Heatmap(z, name = "Enrichment Score", col = colorRamp2(c(-2, 0, 2), c("#2166ac", "white", "#b2182b")),
                cluster_rows = row_hc, cluster_columns = FALSE, border = TRUE,
                left_annotation = rowAnnotation(Niche = rownames(z), col = list(Niche = niche_palette),
                                                show_annotation_name = FALSE),
                top_annotation = HeatmapAnnotation(CellType = colnames(z), col = list(CellType = cell_palette),
                                                   show_annotation_name = FALSE),
                cell_fun = function(j, i, x, y, w, h, fill)
                  grid.text(stars[i, j], x, y, vjust = 0.75,
                            gp = gpar(fontsize = 9, col = ifelse(abs(z[i, j]) > 1.5, "white", "black"))))
  draw(ht)
  invisible(st)
}
niche_stats <- niche_heatmap(cosmx_obj, niches_palette, celltype_coarse_palette)

# Fig 1f: niche proportion by age group
cosmx_obj@meta.data %>% count(Age_group, niches) %>% group_by(Age_group) %>%
  mutate(prop = n / sum(n)) %>%
  ggplot(aes("", prop, fill = niches)) +
  geom_col(width = 1, colour = "white") +
  coord_polar("y") +
  geom_text(aes(label = scales::percent(prop, accuracy = 1)), position = position_stack(vjust = 0.5), size = 3) +
  facet_wrap(~ factor(Age_group, levels = c("<60 yrs", ">60 yrs"))) +
  scale_fill_manual(values = niches_palette) +
  theme_void()

# Fig 1g: UMAP of finer cell types
DimPlot(cosmx_obj, group.by = "FinalCellType", cols = all_palette, raster = TRUE) |
  DimPlot(cosmx_obj, group.by = "FinalCellType", split.by = "Age_group", cols = all_palette, raster = TRUE)

# Fig 1h: finer cell type frequency per patient
freq_bar(cosmx_obj@meta.data, "FinalCellType", all_palette)

# Fig 1i: community composition
comp_bar(neighb, "community")

# Fig 1j: spatial distribution of communities
ImageDimPlot(cosmx_obj, fov = "B12_S4_MPN403", group.by = "community", cols = community_palette,
             size = 0.3, border.size = NA, axes = FALSE)
