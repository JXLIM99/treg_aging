source("00_setup.R")

# Load data
cosmx_obj <- readRDS("seurat_object.rds")

cosmx_obj@meta.data <- cosmx_obj@meta.data %>%
  mutate(Patient_ID = case_when(fov >= 1 & fov <= 11 ~ "Pt5",
                                fov >= 12 & fov <= 24 ~ "Pt6",
                                fov >= 25 & fov <= 35 ~ "Pt4",
                                fov >= 36 & fov <= 44 ~ "Pt3",
                                fov >= 45 & fov <= 53 ~ "Pt1",
                                fov >= 54 & fov <= 64 ~ "Pt2"),
         Age_group = ifelse(Patient_ID %in% c("Pt1", "Pt3", "Pt5"), "<60 yrs", ">60 yrs"))

cosmx_obj <- AddMetaData(cosmx_obj, read.csv("CellType_annotation.csv", row.names = 1))

# Quality control
VlnPlot(cosmx_obj, features = c("nCount_RNA", "nFeature_RNA"), group.by = "Patient_ID", pt.size = 0)
cosmx_obj <- subset(cosmx_obj, subset = nFeature_RNA > 50 & nFeature_RNA < 3500 &
                      nCount_RNA > 100 & nCount_RNA < 10000)

# Normalisation and integration
cosmx_obj <- process(cosmx_obj, nd = 50)

# Niche analysis
cosmx_obj <- BuildNicheAssay(object = cosmx_obj, fov = "B12_S4_MPN403", group.by = "celltype_coarse",
                             niches.k = 8, neighbors.k = 50)
cosmx_obj$niches <- factor(cosmx_obj$niches, levels = names(niches_palette))

# Community analysis: 15 um neighbourhoods
celldata <- data.frame(cellID = colnames(cosmx_obj),
                       cellType = as.character(cosmx_obj$FinalCellType),
                       patient = cosmx_obj$Patient_ID,
                       x = cosmx_obj$x_slide_mm * 1000,
                       y = cosmx_obj$y_slide_mm * 1000)

nb_table <- rbindlist(lapply(split(celldata, celldata$patient), function(d) {
  nn <- frNN(as.matrix(d[, c("x", "y")]), eps = 15)
  data.table(first = d$cellID[rep(seq_len(nrow(d)), lengths(nn$id))],
             second = d$cellID[unlist(nn$id)])
}))

ct <- setNames(celldata$cellType, celldata$cellID)
nb_long <- rbind(data.table(first = nb_table$first, type = ct[nb_table$second]),
                 data.table(first = celldata$cellID, type = celldata$cellType))
nb_counts <- dcast(nb_long, first ~ type, fun.aggregate = length, value.var = "type")
nb_prop <- as.data.frame(nb_counts)
rownames(nb_prop) <- nb_prop$first
nb_prop <- nb_prop[celldata$cellID, -1]
nb_prop <- nb_prop / rowSums(nb_prop)
colnames(nb_prop) <- make.names(colnames(nb_prop))
ct_cols <- colnames(nb_prop)

# Community analysis: Louvain clustering and agglomeration
run_phenograph <- function(mat, k) {
  set.seed(12345)
  as.integer(igraph::membership(Rphenograph(as.matrix(mat), k = k)[[2]]))
}
nb_prop$cluster <- run_phenograph(nb_prop[, ct_cols], k = 250)

avg_neighb <- nb_prop %>% group_by(cluster) %>% summarise(across(all_of(ct_cols), mean))
avg_mat <- as.matrix(avg_neighb[, ct_cols]); rownames(avg_mat) <- avg_neighb$cluster
hc <- hclust(dist(avg_mat), method = "average")

nb_prop$agglom28 <- cutree(hc, k = 28)[as.character(nb_prop$cluster)]
nb_prop$community <- cutree(hc, k = 16)[as.character(nb_prop$cluster)]
cosmx_obj$community <- factor(nb_prop$community[match(colnames(cosmx_obj), rownames(nb_prop))],
                              levels = names(community_palette))
neighb <- cbind(celldata, nb_prop[celldata$cellID, c("cluster", "community")])

saveRDS(cosmx_obj, "cosmx_processed.rds")
saveRDS(list(nb_prop = nb_prop, neighb = neighb, avg_neighb = avg_neighb, hc = hc, ct_cols = ct_cols),
        "community_analysis.rds")
