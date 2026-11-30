import numpy as np
import pandas as pd
import tifffile
from cellpose import models
from scipy.ndimage import shift as nd_shift
from skimage.measure import regionprops_table
from skimage.registration import phase_cross_correlation
from skimage.segmentation import expand_labels

from macsima_utils import RAW_DIR, OUT_DIR, PIXEL_SIZE

# Load data
marker_config = pd.read_csv("marker_config.csv")       
roi_meta = pd.read_csv("roi_metadata.csv")             
model = models.CellposeModel(gpu=True)
tables = []

for meta in roi_meta.itertuples():
    roi_dir = RAW_DIR / f"ROI{meta.roi}"
    dapi_ref = tifffile.imread(roi_dir / "C-1_DAPI.tif").astype(float)

    # Cell segmentation (Cellpose-SAM on cycle-1 DAPI)
    nuclei, _, _ = model.eval(dapi_ref)
    cells = expand_labels(nuclei, distance=3 / PIXEL_SIZE)
    tifffile.imwrite(OUT_DIR / f"ROI{meta.roi}_cells.tif", cells.astype(np.int32))

    # Cycle alignment to cycle-1 DAPI and marker quantification (background-corrected stain images)
    df = pd.DataFrame(regionprops_table(cells, properties=["label", "centroid"]))
    df["nucleus_area_um2"] = np.bincount(nuclei.ravel(), minlength=cells.max() + 1)[df.label] * PIXEL_SIZE ** 2
    dapi_corr = []
    for cycle, markers in marker_config.groupby("cycle"):
        dapi = tifffile.imread(roi_dir / f"C-{cycle}_DAPI.tif").astype(float)
        offset = phase_cross_correlation(dapi_ref, dapi, upsample_factor=4)[0]
        dapi = nd_shift(dapi, offset, order=0)
        dapi_corr.append([np.corrcoef(dapi_ref[cells == l], dapi[cells == l])[0, 1] for l in df.label])
        for m in markers.itertuples():
            img = nd_shift(tifffile.imread(roi_dir / m.file).astype(float), offset, order=0)
            df[m.marker] = regionprops_table(cells, img, properties=["intensity_mean"])["intensity_mean"]
    df["dapi_corr_median"] = np.median(dapi_corr, axis=0)

    df["x_um"] = meta.x0_um + df["centroid-1"] * PIXEL_SIZE
    df["y_um"] = meta.y0_um + df["centroid-0"] * PIXEL_SIZE
    tables.append(df.assign(roi=meta.roi, patient=meta.patient, Age_group=meta.Age_group, is_control=meta.is_control))

# Quality control
cells = pd.concat(tables, ignore_index=True)
cells = cells[cells.nucleus_area_um2.between(10, 300) & (cells.dapi_corr_median >= 0.5)]
cells.to_csv(OUT_DIR / "cells_qc.csv", index=False)
