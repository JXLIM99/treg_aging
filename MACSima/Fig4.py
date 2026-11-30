from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy import stats
from scipy.spatial import cKDTree
from statsmodels.stats.multitest import multipletests

from macsima_utils import (OUT_DIR, AGE_GROUPS, PATIENT_ORDER, CELLTYPE_PALETTE, load_cells, age_ttest, dot_plot,
                           zone_frequencies, zone_plot)

FIG = OUT_DIR / "Fig4"
FIG.mkdir(parents=True, exist_ok=True)
cells = load_cells()
age = cells.groupby("patient").Age_group.first()

# Fig 4b: cell type annotation in a representative ROI
roi = cells[cells.roi == 20]
plt.figure(figsize=(7, 7))
for ct, col in CELLTYPE_PALETTE.items():
    plt.scatter(roi.loc[roi.cell_type == ct, "x_um"], roi.loc[roi.cell_type == ct, "y_um"], s=3, color=col, label=ct)
plt.gca().invert_yaxis(); plt.axis("equal"); plt.axis("off"); plt.legend(markerscale=3, fontsize=7)
plt.savefig(FIG / "Fig4b.pdf"); plt.close()

# Fig 4c: cell type frequency per patient
comp = pd.crosstab(cells.patient, cells.cell_type, normalize="index").mul(100)
comp = comp.reindex(index=PATIENT_ORDER, columns=list(CELLTYPE_PALETTE), fill_value=0)
comp.plot.bar(stacked=True, color=CELLTYPE_PALETTE, ylabel="Frequency (%)").legend(bbox_to_anchor=(1, 1))
plt.tight_layout(); plt.savefig(FIG / "Fig4c.pdf"); plt.close()

# Fig 4e: cell type frequency, <60 vs >60 yrs
freq = comp.stack().rename("freq").reset_index().assign(Age_group=lambda d: d.patient.map(age))
types_4e = ["Treg", "CD8 T", "CD4 T", "B", "Plasma", "DC", "Mac", "Mast", "T cell (other)"]
dot_plot(freq, "freq", "cell_type", types_4e, "% Frequency", FIG / "Fig4e.pdf")
age_ttest(freq[freq.cell_type.isin(types_4e)], "freq", "cell_type").to_csv(FIG / "Fig4e_stats.csv", index=False)

# Fig 4f: TIGIT+, PD1+ and CD30+ Tregs
tregs = cells[cells.cell_type == "Treg"].copy()
coreceptor = (tregs.groupby(["patient", "Age_group"])[["TIGIT_pos", "PD1_pos", "CD30_pos"]].mean().mul(100)
              .reset_index().melt(id_vars=["patient", "Age_group"], var_name="marker", value_name="freq"))
dot_plot(coreceptor, "freq", "marker", ["TIGIT_pos", "PD1_pos", "CD30_pos"], "% of Treg", FIG / "Fig4f.pdf")
age_ttest(coreceptor, "freq", "marker").to_csv(FIG / "Fig4f_stats.csv", index=False)

# Fig 4g: Tregs co-expressing 0-3 of TIGIT, PD1 and CD30
tregs["n_coreceptors"] = tregs[["TIGIT_pos", "PD1_pos", "CD30_pos"]].sum(axis=1)
degree = pd.crosstab(tregs.Age_group, tregs.n_coreceptors, normalize="index")
fig, axes = plt.subplots(1, 2)
for ax, g in zip(axes, AGE_GROUPS):
    ax.pie(degree.loc[g], labels=degree.columns, autopct="%1.0f%%"); ax.set_title(f"Treg in {g}")
fig.savefig(FIG / "Fig4g.pdf"); plt.close(fig)

# Fig 4h: Boolean Treg subsets
sign = lambda b: np.where(b, "+", "-")
tregs["subset"] = "TIGIT" + sign(tregs.TIGIT_pos) + "PD1" + sign(tregs.PD1_pos) + "CD30" + sign(tregs.CD30_pos)
boolean = (pd.crosstab([tregs.patient, tregs.Age_group], tregs.subset, normalize="index").mul(100)
           .stack().rename("freq").reset_index())
boolean.to_csv(OUT_DIR / "Treg_boolean_subsets.csv", index=False)
dot_plot(boolean, "freq", "subset", ["TIGIT+PD1-CD30-", "TIGIT-PD1-CD30+"], "% of Treg", FIG / "Fig4h.pdf")
age_ttest(boolean, "freq", "subset").to_csv(FIG / "Fig4h_stats.csv", index=False)

# Fig 4i-k: cell type frequency across distance zones
zone_sets = {
    "Fig4i": ((cells.cell_type == "Treg") & cells.TIGIT_pos, "Treg (TIGIT-)", "TIGIT+ Treg",
              ["B", "CD4 T", "CD8 T", "Mac", "Plasma"]),
    "Fig4j": ((cells.cell_type == "Treg") & cells.PD1_pos, "Treg (PD1-)", "PD1+ Treg",
              ["B", "CD4 T", "CD8 T", "Mac", "Plasma"]),
    "Fig4k": ((cells.cell_type == "CD8 T") & cells.GZMB_pos, "CD8 T (GZMB-)", "GZMB+ CD8 T", ["Treg", "Tumor"])}
for name, (anchor, rest, label, show) in zone_sets.items():
    per_patient, zone_stats = zone_frequencies(cells, anchor.to_numpy(), rest)
    zone_stats.to_csv(FIG / f"{name}_stats.csv", index=False)
    zone_plot(per_patient, show, f"Distance to {label}", FIG / f"{name}.pdf")

# Fig 4l: Treg subsets within 15 µm of GZMB+ CD8 T
rows = []
for roi, d in cells.groupby("roi"):
    cd8 = d[(d.cell_type == "CD8 T") & d.GZMB_pos_roi]
    tr = d[d.cell_type == "Treg"]
    if cd8.empty or tr.empty:
        continue
    near = np.array([len(h) > 0 for h in cKDTree(cd8[["x_um", "y_um"]]).query_ball_point(tr[["x_um", "y_um"]], 15)])
    for m in ["TIGIT", "PD1"]:
        p = tr[f"{m}_pos_roi"].to_numpy()
        if min(p.sum(), (~p).sum()) >= 3:
            for status, sel in [("-", ~p), ("+", p)]:
                rows.append(dict(roi=roi, patient=tr.patient.iloc[0], Age_group=tr.Age_group.iloc[0],
                                 marker=m, status=status, pct_within_15um=100 * near[sel].mean()))
rates = pd.DataFrame(rows)
rates.to_csv(FIG / "Fig4l_perROI.csv", index=False)

# Fig 4l: three-way ANOVA (marker x status x age; patient and ROI as random effects)
anova = smf.mixedlm("pct_within_15um ~ C(marker) * C(status, Treatment('-')) * C(Age_group, Treatment('>60 yrs'))",
                    rates, groups="patient",
                    re_formula="1", vc_formula={"roi": "0 + C(roi)"}).fit(reml=False)
print(anova.wald_test_terms())

# Fig 4l: pairwise comparisons with Sidak's multiple comparison test
pairs = []
for m, d in rates.groupby("marker"):
    arms = {f"{m}{s} {g}": d[(d.status == s) & (d.Age_group == g)].set_index("roi").pct_within_15um
            for s in ["-", "+"] for g in AGE_GROUPS}
    for (g1, a), (g2, b) in combinations(arms.items(), 2):
        if g1.split(" ", 1)[1] == g2.split(" ", 1)[1]:
            roi = a.index.intersection(b.index)
            p = stats.ttest_rel(a[roi], b[roi]).pvalue
        else:
            p = stats.ttest_ind(a, b).pvalue
        pairs.append(dict(marker=m, group1=g1, group2=g2, p=p))
pairs = pd.DataFrame(pairs)
pairs["p_sidak"] = pairs.groupby("marker").p.transform(lambda p: multipletests(p, method="sidak")[1])
pairs.to_csv(FIG / "Fig4l_stats.csv", index=False)
