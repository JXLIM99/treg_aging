import pandas as pd
import matplotlib.pyplot as plt

from macsima_utils import OUT_DIR, CELLTYPE_PALETTE, load_cells, age_ttest, dot_plot, zone_frequencies, zone_plot

FIG = OUT_DIR / "FigS4"
FIG.mkdir(parents=True, exist_ok=True)
cells = load_cells()

# Fig S4e: percentage of marker-positive cells in each cell type
markers = ["Tryptase", "CD20", "FOXP3", "CD4", "CD8", "CD3", "CD38", "PMEL", "CD68", "CD11c", "PanCK",
           "EPCAM", "SMA", "Collagen_I", "Vimentin"]
pct = cells.groupby("cell_type")[[f"{m}_pos" for m in markers]].mean().mul(100).reindex(list(CELLTYPE_PALETTE))
plt.figure(figsize=(8, 6))
plt.imshow(pct, cmap="magma", vmin=0, vmax=100, aspect="auto")
plt.xticks(range(len(markers)), markers, rotation=90); plt.yticks(range(len(pct)), pct.index)
plt.colorbar(label="% positive"); plt.tight_layout(); plt.savefig(FIG / "FigS4e.pdf"); plt.close()

# Fig S4f: other Boolean Treg subsets
boolean = pd.read_csv(OUT_DIR / "Treg_boolean_subsets.csv")
subsets = ["TIGIT+PD1+CD30-", "TIGIT-PD1+CD30-", "TIGIT+PD1-CD30+", "TIGIT-PD1+CD30+", "TIGIT+PD1+CD30+",
           "TIGIT-PD1-CD30-"]
dot_plot(boolean, "freq", "subset", subsets, "% of Treg", FIG / "FigS4f.pdf")
age_ttest(boolean[boolean.subset.isin(subsets)], "freq", "subset").to_csv(FIG / "FigS4f_stats.csv", index=False)

# Fig S4g-i: distance zones, other cell types
zone_sets = {
    "FigS4g": ((cells.cell_type == "Treg") & cells.TIGIT_pos, "Treg (TIGIT-)", "TIGIT+ Treg", ["DC", "Mast", "Tumor"]),
    "FigS4h": ((cells.cell_type == "Treg") & cells.PD1_pos, "Treg (PD1-)", "PD1+ Treg", ["DC", "Mast", "Tumor"]),
    "FigS4i": ((cells.cell_type == "CD8 T") & cells.GZMB_pos, "CD8 T (GZMB-)", "GZMB+ CD8 T",
               ["CD4 T", "Mac", "Mast", "Plasma", "DC", "B"])}
for name, (anchor, rest, label, show) in zone_sets.items():
    per_patient, zone_stats = zone_frequencies(cells, anchor.to_numpy(), rest)
    zone_stats.to_csv(FIG / f"{name}_stats.csv", index=False)
    zone_plot(per_patient, show, f"Distance to {label}", FIG / f"{name}.pdf")
