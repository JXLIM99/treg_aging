import numpy as np
import pandas as pd
import anndata as ad

COHORTS = {"ABF300": "ABF300_reannotated.h5ad", "AIDA": "AIDA_reannotated.h5ad", "CIMA": "CIMA_reannotated.h5ad",
           "KCL": "KCL_reannotated.h5ad", "OneK1K": "OneK1K_reannotated.h5ad",
           "SPAC": "SPAC_filtered_donors_reannotated.h5ad", "SoundLife": "SoundLife_reannotated.h5ad",
           "UCSF": "UCSF_reannotated.h5ad"}
GENES = ["TIGIT", "PDCD1", "TNFRSF8", "LAG3", "HAVCR2"]


def decade(age):
    d = int(age // 10 * 10)
    return "18-19" if d == 10 else "90+" if d >= 90 else f"{d}-{d + 9}"


tables = []
for cohort, path in COHORTS.items():
    # Load data and select annotated Tregs
    a = ad.read_h5ad(path, backed="r")
    keep = np.where(a.obs.annotation.astype(str).str.contains("Treg"))[0]
    counts = a.raw.X[keep]
    genes = list(a.raw.var_names)

    # Log-normalisation of raw counts (log1p CP10K)
    total = np.asarray(counts.sum(axis=1)).ravel()
    expr = counts[:, [genes.index(g) for g in GENES]].toarray()
    expr = np.log1p(expr / total[:, None] * 1e4)

    cells = pd.DataFrame(expr, columns=GENES)
    cells["cohort"] = cohort
    cells["donor_id"] = a.obs.donor_id.astype(str).to_numpy()[keep]
    cells["age"] = pd.to_numeric(a.obs.age.to_numpy()[keep])
    tables.append(cells)

# Mean expression per donor (donors with >= 3 Tregs)
cells = pd.concat(tables, ignore_index=True)
donors = cells.groupby(["cohort", "donor_id"]).agg(age=("age", "first"), n_treg=("age", "size"),
                                                  **{g: (g, "mean") for g in GENES}).reset_index()
donors = donors[donors.n_treg >= 3]
donors["decade"] = donors.age.map(decade)
donors.to_csv("treg_donor_means.csv", index=False)
