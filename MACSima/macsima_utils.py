from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from scipy.spatial import cKDTree

# Settings
RAW_DIR = Path("raw")
OUT_DIR = Path("output")
PIXEL_SIZE = 0.17
AGE_GROUPS = ["<60 yrs", ">60 yrs"]
AGE_COLS = {"<60 yrs": "#3C6DB0", ">60 yrs": "#D96A5B"}
PATIENT_ORDER = ["Pt1", "Pt3", "Pt5", "Pt2", "Pt4", "Pt6"]
ZONE_LEVELS = ["<15um", "15-50um", "50-100um", ">100um"]

CELLTYPE_PALETTE = {
    "Plasma": "#F5A623", "B": "#E8601C", "Mast": "#E7298A", "CD8 T": "#FF00FF", "CD4 T": "#9B30FF",
    "T cell (other)": "#B08FC7", "Treg": "#3B2FE8", "Mac": "#5CA904", "DC": "#2E6E3F",
    "KC_Adnexal": "#8C5E3C", "SMA_Stromal": "#BFA06B", "COL1_Stromal": "#F1A9A0", "Tumor": "#7A0016",
    "Vim+": "#7FB2E5", "Unassigned": "#D8D8D8", "Unassigned (multi-lineage)": "#8A8A8A"}


def load_cells():
    cells = pd.read_csv(OUT_DIR / "cells_typed.csv")
    return cells[cells.is_control == 0].reset_index(drop=True)


# Student's t-test, <60 vs >60 yrs, per patient
def age_ttest(df, value, by):
    return (df.groupby(by, observed=True)
              .apply(lambda g: pd.Series({
                  "mean_under60": g.loc[g.Age_group == AGE_GROUPS[0], value].mean(),
                  "mean_over60": g.loc[g.Age_group == AGE_GROUPS[1], value].mean(),
                  "p_ttest": stats.ttest_ind(g.loc[g.Age_group == AGE_GROUPS[1], value],
                                             g.loc[g.Age_group == AGE_GROUPS[0], value]).pvalue}))
              .reset_index())


def dot_plot(df, value, panel_col, panels, ylabel, outfile):
    fig, axes = plt.subplots(1, len(panels), figsize=(2.2 * len(panels), 3), squeeze=False)
    for ax, p in zip(axes[0], panels):
        d = df[df[panel_col] == p]
        for i, g in enumerate(AGE_GROUPS):
            v = d.loc[d.Age_group == g, value]
            ax.bar(i, v.mean(), yerr=v.sem(), color="white", edgecolor="black", capsize=4)
            ax.scatter([i] * len(v), v, color=AGE_COLS[g], edgecolor="black", zorder=3)
        ax.set_title(p); ax.set_xticks([0, 1]); ax.set_xticklabels(AGE_GROUPS); ax.set_ylabel(ylabel)
    fig.tight_layout(); fig.savefig(outfile); plt.close(fig)


# Distance zone analysis
def zone_frequencies(cells, anchor, rest_label):
    xy = cells[["x_um", "y_um"]].to_numpy()
    dist = np.full(len(cells), np.nan)
    for _, idx in cells.groupby("patient").indices.items():
        a = idx[anchor[idx]]
        if len(a) >= 3:
            d, i = cKDTree(xy[a]).query(xy[idx], k=2)
            dist[idx] = np.where(a[i[:, 0]] == idx, d[:, 1], d[:, 0])
    c = cells.assign(zone=pd.cut(dist, [-np.inf, 15, 50, 100, np.inf], labels=ZONE_LEVELS),
                     CellType=np.where(anchor, "anchor", cells.cell_type))
    anchor_type = cells.cell_type[anchor].iloc[0]
    c.loc[(c.cell_type == anchor_type) & ~anchor, "CellType"] = rest_label
    c = c[c.roi.isin(c.roi[anchor].unique()) & c.zone.notna()]
    cnt = c.groupby(["patient", "Age_group", "roi", "CellType", "zone"], observed=False).size().rename("n").reset_index()
    cnt["type_cells"] = cnt.groupby(["roi", "CellType"]).n.transform("sum")
    cnt = cnt[cnt.type_cells >= 3].assign(freq=lambda d: 100 * d.n / d.type_cells)
    per_patient = cnt.groupby(["CellType", "zone", "Age_group", "patient"], observed=True).freq.mean().reset_index()
    return per_patient, age_ttest(per_patient, "freq", ["CellType", "zone"])


def zone_plot(per_patient, cell_types, title, outfile):
    fig, axes = plt.subplots(1, len(cell_types), figsize=(2.8 * len(cell_types), 3), squeeze=False)
    for ax, ct in zip(axes[0], cell_types):
        for g in AGE_GROUPS:
            s = per_patient[(per_patient.CellType == ct) & (per_patient.Age_group == g)]
            s = s.groupby("zone", observed=False).freq.agg(["mean", "sem"]).reindex(ZONE_LEVELS)
            ax.errorbar(range(4), s["mean"], yerr=s["sem"], color=AGE_COLS[g], marker="o", capsize=2, label=g)
        ax.set_xticks(range(4)); ax.set_xticklabels(["<15", "15-50", "50-100", ">100"]); ax.set_title(ct)
    axes[0][0].set_ylabel("Frequency (%)"); axes[0][-1].legend(frameon=False)
    fig.suptitle(title); fig.tight_layout(); fig.savefig(outfile); plt.close(fig)
