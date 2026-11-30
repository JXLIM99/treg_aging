import numpy as np
import pandas as pd

from macsima_utils import OUT_DIR

cells = pd.read_csv(OUT_DIR / "cells_qc.csv")
lineage_markers = ["CD3", "CD4", "CD8", "FOXP3", "CD20", "CD38", "CD11b", "CD11c", "CD68", "Tryptase",
                   "PMEL", "PanCK", "EPCAM", "Vimentin", "SMA", "Collagen_I"]

# Per-ROI marker thresholds
def roi_threshold(x, n_sd=3):
    return np.median(x) + n_sd * 1.4826 * np.median(np.abs(x - np.median(x)))

thr = cells.groupby("roi")[lineage_markers].agg(roi_threshold)

# Manual adjustment of thresholds after review against the images
for r in pd.read_csv("threshold_adjustments.csv").itertuples():     
    thr.loc[r.roi, r.marker] = r.threshold
thr.to_csv(OUT_DIR / "thresholds_used.csv")
pos = pd.DataFrame({m: cells[m].to_numpy() >= thr.loc[cells.roi, m].to_numpy() for m in lineage_markers})

# Cell type assignment
rules = {
    "Mast": pos.Tryptase,
    "B": pos.CD20,
    "Treg": pos.CD4 & pos.FOXP3,
    "CD4 T": pos.CD3 & pos.CD4 & ~pos.FOXP3,
    "CD8 T": pos.CD3 & pos.CD8,
    "Plasma": pos.CD38,
    "Tumor": pos.PMEL,
    "Mac": pos.CD68 | pos.CD11b,
    "DC": pos.CD11c,
    "KC_Adnexal": pos.PanCK | pos.EPCAM,
    "SMA_Stromal": pos.SMA,
    "COL1_Stromal": pos.Collagen_I,
    "T cell (other)": pos.CD3,
    "Vim+": pos.Vimentin}
lineages = [pos.CD3 | pos.CD4 | pos.CD8, pos.CD20, pos.CD38, pos.Tryptase, pos.PMEL,
            pos.CD68 | pos.CD11b | pos.CD11c, pos.PanCK | pos.EPCAM, pos.SMA | pos.Collagen_I]
cells["cell_type"] = np.select(list(rules.values()), list(rules), default="Unassigned")
cells.loc[(sum(lineages) > 1).to_numpy(), "cell_type"] = "Unassigned (multi-lineage)"
cells = cells.join(pos.add_suffix("_pos"))

# TIGIT, PD1, CD30 and GZMB positivity (75th percentile)
t_cells = cells.cell_type.isin(["Treg", "CD4 T", "CD8 T"])
for m in ["TIGIT", "PD1", "CD30"]:
    cells[f"{m}_pos"] = cells[m] >= cells.loc[t_cells, m].quantile(0.75)
cells["GZMB_pos"] = cells.GZMB >= cells.GZMB.quantile(0.75)
for m in ["TIGIT", "PD1", "GZMB"]:
    cells[f"{m}_pos_roi"] = cells[m] >= cells.roi.map(cells[t_cells].groupby("roi")[m].quantile(0.75))

cells.to_csv(OUT_DIR / "cells_typed.csv", index=False)
