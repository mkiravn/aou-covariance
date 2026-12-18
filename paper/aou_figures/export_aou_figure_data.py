"""Data tables behind the All of Us figures in the paper (figS_empirical_aou_*.pdf),
for remaking them in another format.

Reads the tables exported from the Workbench by aou-covariance
notebooks/11c_slide_panels.ipynb ($AOU_FIG_DIR/tables/) and the panel index written by
make_aou_paper_figures.R ($AOU_FIG_DIR/paper_figures/supplementary_panels_aou.csv).
Nothing is re-estimated. Writes $AOU_FIG_DIR/paper_figure_data/:

  aou_traits.csv            one row per trait: figure, panel, h2_Unrel
  aou_points.csv            binned mean cross-products, SE and pair counts
  aou_fits.csv              the fitted lines as drawn (polylines)
  aou_fit_coefficients.csv  slope and intercept of each fit, per band

    python export_aou_figure_data.py
"""
import glob
import os

import numpy as np
import pandas as pd

ROOT = os.path.expanduser(os.environ.get("AOU_FIG_DIR", "~/Library/CloudStorage/Box-Box/Fall 2026/slide_panels_1kg_eur"))   # README.md
SRC = os.path.join(ROOT, "tables")
INDEX = os.path.join(ROOT, "paper_figures", "supplementary_panels_aou.csv")
HERE = os.path.join(ROOT, "paper_figure_data")

PO_XOFF = 0.004        # the notebook nudged parent-offspring points right by this, for drawing only
STEM_PHENO = {"Standing_height": "height", "Body_mass_index_BMI": "bmi",
              "Waist_circumference": "waist_circumference", "Alcohol_use_AUDIT_C": "alcohol_audit_c_score"}
# what each fit is, as fitted in the notebook (he_estimators definitions)
MODEL_INFO = {
    "FS":              ("0.4 <= x < 0.6",   "slope + intercept (full-sib range)",       "b2_FS"),
    "HS":              ("0.2 <= x < 0.3",   "slope + intercept (UKB's half-sib window)", ""),
    "Rel":             ("0.02 <= x < 0.7",  "slope + intercept (related pairs)",          "h2_Rel"),
    "OneSlopeOffsets": ("0.09 <= x < 0.7",  "one slope, an intercept per band: "
                                            "[0.09,0.18), [0.18,0.36), [0.36,0.7)",       "h2_OneSlopeOffsets"),
}
DRAWN = {"FS"}         # fits currently drawn in the paper figures (make_aou_paper_figures.R: FITS)


def display_bin_edges(x):
    """The notebook's display grid: 0.005-wide cells below 0.02 (the merge's
    0.001 bins pooled), the merge's own 0.01 bins to 0.2 and 0.02 bins above."""
    w = np.where(x < 0.02, 0.005, np.where(x < 0.2, 0.01, 0.02))
    return np.round(x - w / 2, 4), np.round(x + w / 2, 4)


index = pd.read_csv(INDEX)
index["label"] = "S-fig:emp-aou-" + index["file"].str.replace("figS_empirical_aou_", "", regex=False)
index["phenotype"] = [STEM_PHENO.get(s, s) for s in index["stem"]]
params = pd.read_csv(os.path.join(SRC, "panel_params.csv"))
traits = index.merge(params[["phenotype", "h2_unrel"]], on="phenotype", how="left", validate="one_to_one")
assert traits["h2_unrel"].notna().all(), traits.loc[traits["h2_unrel"].isna(), "trait"].tolist()
traits = traits.rename(columns={"file": "figure", "group": "trait_group"})
traits["figure"] += ".pdf"
traits = traits[["trait", "phenotype", "stem", "trait_group", "figure", "label", "panel", "h2_unrel"]]

points, fits = [], []
for r in traits.itertuples():
    p = pd.read_csv(os.path.join(SRC, f"{r.stem}_points.csv"))
    po = p["group"] == "parent_offspring"
    p.loc[po, "x"] = (p.loc[po, "x"] - PO_XOFF).round(6)          # back to the bin midpoint
    p["bin_lo"], p["bin_hi"] = display_bin_edges(p["x"].to_numpy())
    p["pairs"] = np.where(po, "parent_offspring", "all_except_parent_offspring")
    p.insert(0, "trait", r.trait)
    points.append(p[["trait", "pairs", "x", "bin_lo", "bin_hi", "y", "se", "n_pairs"]])
    f = pd.read_csv(os.path.join(SRC, f"{r.stem}_fits.csv"))
    f.insert(0, "trait", r.trait)
    fits.append(f)
points = pd.concat(points, ignore_index=True)
fits = pd.concat(fits, ignore_index=True)
fits["drawn_in_paper"] = fits["model"].isin(DRAWN)

# Each polyline segment is straight, so its end points give its slope and intercept exactly.
coef = []
for (trait, model, seg), g in fits.groupby(["trait", "model", "segment"], sort=False):
    g = g.sort_values("x")
    x0, x1, y0, y1 = g["x"].iloc[0], g["x"].iloc[-1], g["y"].iloc[0], g["y"].iloc[-1]
    slope = (y1 - y0) / (x1 - x0)
    assert np.allclose(g["y"], y0 + slope * (g["x"] - x0), atol=1e-9), (trait, model, seg)
    coef.append({"trait": trait, "model": model, "segment": seg, "x_from": x0, "x_to": x1,
                 "slope": slope, "intercept": y0 - slope * x0})
coef = pd.DataFrame(coef)
# Pieces of one line that share a slope and intercept were only split for drawing (at
# band edges): merge them, leaving one row per fit and one per band of OneSlopeOffsets.
coef["_key"] = list(zip(coef["slope"].round(12), coef["intercept"].round(12)))
coef = (coef.groupby(["trait", "model", "_key"], sort=False)
            .agg(x_from=("x_from", "min"), x_to=("x_to", "max"), slope=("slope", "first"),
                 intercept=("intercept", "first")).reset_index().drop(columns="_key"))
coef.insert(2, "band", coef.groupby(["trait", "model"]).cumcount())
# number segments within each fit (the notebook's segment ids run across models)
fits["segment"] = fits.groupby(["trait", "model"])["segment"].transform(lambda s: pd.factorize(s)[0])
info = pd.DataFrame([(m, *v) for m, v in MODEL_INFO.items()],
                    columns=["model", "fitted_range", "design", "he_estimator"])
coef = coef.merge(info, on="model", how="left")
coef["drawn_in_paper"] = coef["model"].isin(DRAWN)

# OneSlopeOffsets has one slope shared by its bands; check the polylines agree
for trait, g in coef[coef["model"] == "OneSlopeOffsets"].groupby("trait"):
    assert np.allclose(g["slope"], g["slope"].iloc[0], rtol=1e-6), trait

# jackknife SEs (run_all.sh's extra 11c cell), matched to each row by its estimate
sef = os.path.join(SRC, "coef_se.csv")
if os.path.isfile(sef):
    se = pd.read_csv(sef).merge(index[["stem", "trait"]], on="stem")
    def se_of(trait, model, value):
        g = se[(se["trait"] == trait) & (se["model"] == model)]
        hit = g[np.isclose(g["estimate"], value, rtol=1e-6, atol=1e-12)]
        return hit["se"].iloc[0] if len(hit) else np.nan
    coef["slope_se"] = [se_of(t, m, v) for t, m, v in zip(coef["trait"], coef["model"], coef["slope"])]
    coef["intercept_se"] = [se_of(t, m, v) for t, m, v in zip(coef["trait"], coef["model"], coef["intercept"])]
    u = se[se["model"] == "Unrel"].set_index("trait")["se"]
    traits["h2_Unrel_se"] = traits["trait"].map(u)

assert points["n_pairs"].min() >= 50
traits.to_csv(os.path.join(HERE, "aou_traits.csv"), index=False)
points.to_csv(os.path.join(HERE, "aou_points.csv"), index=False)
fits.to_csv(os.path.join(HERE, "aou_fits.csv"), index=False)
coef.to_csv(os.path.join(HERE, "aou_fit_coefficients.csv"), index=False)
print(f"{len(traits)} traits | {len(points)} points (smallest bin {points['n_pairs'].min()} pairs) | "
      f"{fits[['trait', 'model']].drop_duplicates().shape[0]} fitted lines | {len(coef)} coefficient rows")
