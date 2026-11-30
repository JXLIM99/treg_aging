import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from scipy import stats

COHORTS = ["ABF300", "AIDA", "CIMA", "KCL", "OneK1K", "SPAC", "SoundLife", "UCSF"]
DECADES = ["18-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80-89", "90+"]
donors = pd.read_csv("treg_donor_means.csv")


def stars(p):
    return "****" if p <= 1e-4 else "***" if p <= 1e-3 else "**" if p <= 0.01 else "*"


# One-way ANOVA across decades (>= 3 donors per decade) with Tukey's multiple comparisons
def decade_anova(d, gene):
    n = d.decade.value_counts()
    dec = [x for x in DECADES if n.get(x, 0) >= 3]
    groups = [d.loc[d.decade == x, gene].to_numpy() for x in dec]
    p = stats.f_oneway(*groups).pvalue
    pairs = []
    if p < 0.05:
        tk = stats.tukey_hsd(*groups).pvalue
        pairs = [(dec[i], dec[j], tk[i, j]) for i in range(len(dec)) for j in range(i + 1, len(dec)) if tk[i, j] < 0.05]
    return p, pairs


# Two-way ANOVA (cohort + decade) with Tukey's multiple comparisons, and cohort-adjusted donor values
def pooled_anova(d, gene):
    n = d.decade.value_counts()
    dec = [x for x in DECADES if n.get(x, 0) >= 3]
    t = d[d.decade.isin(dec)].rename(columns={gene: "y"})
    fit = smf.ols(f"y ~ C(cohort) + C(decade, levels={dec})", t).fit()
    cohort_effect = t.cohort.map(lambda c: fit.params.get(f"C(cohort)[T.{c}]", 0.0))
    adjusted = d.assign(y=d[gene] - d.cohort.map(lambda c: fit.params.get(f"C(cohort)[T.{c}]", 0.0)) + cohort_effect.mean())
    effect = lambda x: f"C(decade, levels={dec})[T.{x}]"
    pairs = []
    for i in range(len(dec)):
        for j in range(i + 1, len(dec)):
            L = pd.Series(0.0, index=fit.params.index)
            if i > 0:
                L[effect(dec[i])] = -1
            L[effect(dec[j])] = 1
            t_value = fit.t_test(L.to_numpy()).tvalue.item()
            p = stats.studentized_range.sf(abs(t_value) * np.sqrt(2), len(dec), fit.df_resid)
            if p < 0.05:
                pairs.append((dec[i], dec[j], p))
    return adjusted, pairs


def decade_plot(ax, d, value, pairs, title):
    dec = [x for x in DECADES if (d.decade == x).any()]
    for i, x in enumerate(dec):
        v = d.loc[d.decade == x, value]
        ax.scatter(i + np.random.uniform(-0.25, 0.25, len(v)), v, s=4, alpha=0.4, color="#6250d6")
        ax.errorbar(i, v.mean(), yerr=v.sem(), color="black", capsize=3, marker="_", ms=15)
    top = d[value].max()
    for k, (a, b, p) in enumerate(pairs):
        y = top * (1.05 + 0.07 * k)
        ax.plot([dec.index(a), dec.index(a), dec.index(b), dec.index(b)], [y * 0.98, y, y, y * 0.98], color="black", lw=0.8)
        ax.text((dec.index(a) + dec.index(b)) / 2, y, stars(p), ha="center", fontsize=7)
    ax.set_xticks(range(len(dec))); ax.set_xticklabels(dec, rotation=60); ax.set_title(title)


def cohort_grid(gene, outfile):
    fig, axes = plt.subplots(1, len(COHORTS), figsize=(3 * len(COHORTS), 3.2))
    rows = []
    for ax, c in zip(axes, COHORTS):
        d = donors[donors.cohort == c]
        p, pairs = decade_anova(d, gene)
        decade_plot(ax, d, gene, pairs, f"{c} (n={len(d)})")
        rows.append(dict(gene=gene, cohort=c, anova_p=p, tukey_pairs=pairs))
    axes[0].set_ylabel(f"mean {gene} in Treg per individual")
    fig.tight_layout(); fig.savefig(outfile); plt.close(fig)
    return pd.DataFrame(rows)


def pooled_grid(genes, outfile):
    fig, axes = plt.subplots(1, len(genes), figsize=(4 * len(genes), 3.2), squeeze=False)
    rows = []
    for ax, g in zip(axes[0], genes):
        adjusted, pairs = pooled_anova(donors, g)
        decade_plot(ax, adjusted, "y", pairs, g)
        rows.append(dict(gene=g, tukey_pairs=pairs))
    axes[0][0].set_ylabel("mean mRNA expression in Treg (cohort-adjusted)")
    fig.tight_layout(); fig.savefig(outfile); plt.close(fig)
    return pd.DataFrame(rows)


def spearman_grid(gene, outfile):
    fig, axes = plt.subplots(1, len(COHORTS), figsize=(3 * len(COHORTS), 3))
    rows = []
    for ax, c in zip(axes, COHORTS):
        d = donors[donors.cohort == c]
        rho, p = stats.spearmanr(d.age, d[gene])
        ax.scatter(d.age, d[gene], s=5, alpha=0.5, color="#2a78d6")
        ax.plot(d.age.sort_values(), np.polyval(np.polyfit(d.age, d[gene], 1), d.age.sort_values()), color="black")
        ax.set_title(f"{c} (n={len(d)})\nrho = {rho:+.2f}, p = {p:.2g}", fontsize=9); ax.set_xlabel("Age (yrs)")
        rows.append(dict(gene=gene, cohort=c, n=len(d), spearman_rho=rho, spearman_p=p))
    axes[0].set_ylabel(f"mean {gene} in Treg per individual")
    fig.tight_layout(); fig.savefig(outfile); plt.close(fig)
    return pd.DataFrame(rows)


# Fig 5k: TIGIT across age decades in each cohort
cohort_grid("TIGIT", "Fig5k.pdf").to_csv("Fig5k_stats.csv", index=False)

# Fig 5l: TIGIT and PDCD1 across age decades, pooled cohorts
pooled_grid(["TIGIT", "PDCD1"], "Fig5l.pdf").to_csv("Fig5l_stats.csv", index=False)

# Fig 5m: correlation between age and TIGIT in each cohort
spearman_grid("TIGIT", "Fig5m.pdf").to_csv("Fig5m_stats.csv", index=False)

# Fig S5e: PDCD1, TNFRSF8, LAG3 and HAVCR2 across age decades in each cohort
pd.concat([cohort_grid(g, f"FigS5e_{g}.pdf") for g in ["PDCD1", "TNFRSF8", "LAG3", "HAVCR2"]]) \
    .to_csv("FigS5e_stats.csv", index=False)

# Fig S5f: TNFRSF8, LAG3 and HAVCR2 across age decades, pooled cohorts
pooled_grid(["TNFRSF8", "LAG3", "HAVCR2"], "FigS5f.pdf").to_csv("FigS5f_stats.csv", index=False)

# Fig S5g: correlation between age and PDCD1, TNFRSF8, LAG3 and HAVCR2 in each cohort
pd.concat([spearman_grid(g, f"FigS5g_{g}.pdf") for g in ["PDCD1", "TNFRSF8", "LAG3", "HAVCR2"]]) \
    .to_csv("FigS5g_stats.csv", index=False)
