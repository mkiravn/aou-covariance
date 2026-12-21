#!/bin/bash
# All of Us paper figures, from the merged cross-product tables to the PDFs.
#   bash paper/aou_figures/run_all.sh            # on the Workbench VM, from the repo root
#   AOU_WORK=~/grm_pheno_cov_1kg_eur_projpcs AOU_GS=<bucket>/1kg_eur/06_crossproducts_projpcs AOU_FIG_DIR=~/aou_paper_figures_projpcs bash ...   # 08p results
# Steps: 11c_slide_panels (all traits) -> tables/ -> figS_empirical_aou_* -> paper_figure_data/ -> figED_empirical_aou_*
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd); REPO=$(cd "$HERE/../.." && pwd)
export AOU_FIG_DIR=${AOU_FIG_DIR:-$HOME/aou_paper_figures}
mkdir -p "$AOU_FIG_DIR"/{tables,paper_figures,paper_figure_data}

# 0. inputs: the merged tables 08_accumulate wrote; fetched from the bucket if this VM doesn't have them
export WORK=${AOU_WORK:-$HOME/grm_pheno_cov_1kg_eur}
GS=${AOU_GS:-gs://cloned-shared-env-pilot-wb-swift-sprout-7231/phenotypic_covariance_v9/1kg_eur/06_crossproducts}
mkdir -p "$WORK"
ls "$WORK"/*_merged.jk.tsv >/dev/null 2>&1 || gcloud storage cp "$GS/*_merged.full.tsv" "$GS/*_merged.jk.tsv" "$GS/bins_wide.txt" "$WORK/"

# 1. 11c on a copy: every trait, output here, no deck font needed (it only affects the slide PNGs, not tables/)
NB="$AOU_FIG_DIR/11c_slide_panels_all.ipynb"
python - "$REPO/notebooks/11c_slide_panels.ipynb" "$NB" <<'PY'
import json, os, re, sys
nb = json.load(open(sys.argv[1]))
sets = {"ALL_TRAITS": "True", "REQUIRE_TENORITE": "False", "OUT_DIR": repr(os.environ["AOU_FIG_DIR"] + "/11c"),
        "WORK_DIR": repr(os.environ["WORK"])}
done = set()
for c in nb["cells"]:
    src = "".join(c["source"])
    for k, v in sets.items():
        src, n = re.subn(rf"^{k}(\s*)=.*$", rf"{k}\g<1>= {v}", src, count=1, flags=re.M)
        done |= {k} if n else set()
    if "def check_legend" in src:   # slide PNG legend fit is font-dependent; the tables are not
        src += "\ncheck_legend = lambda *a, **k: None\n"
    c["source"] = src.splitlines(True)
assert done == set(sets), f"11c settings not found: {set(sets) - done}"
# extra cell: delete-block jackknife SE of every fitted coefficient, one refit per left-out block
nb["cells"].append({"cell_type": "code", "metadata": {}, "execution_count": None, "outputs": [], "source": """
rows = []
for r in SLIDES.itertuples():
    sums, jks = load_sums(r.full_tsv), load_jk(r.jk_tsv)
    B = len(jks[CLASSES[0]][0])
    for name, (ranges, design) in {**FITS, "Unrel": UNREL}.items():
        beta, _ = fit(sums, ranges, design)
        if beta is None:
            continue
        reps = [fit({c: (jks[c][0][b], jks[c][1][b]) for c in CLASSES}, ranges, design)[0] for b in range(B)]
        if any(x is None for x in reps):
            se = np.full(len(beta), np.nan)
        else:
            R = np.array(reps)
            se = np.sqrt((B - 1) / B * ((R - R.mean(0)) ** 2).sum(0))
        rows += [{"stem": r.stem, "model": name, "term": t, "estimate": e, "se": v} for t, (e, v) in enumerate(zip(beta, se))]
pd.DataFrame(rows).to_csv(f"{OUT_DIR}/tables/coef_se.csv", index=False)
print(len(rows), "coefficient SEs")
"""})
json.dump(nb, open(sys.argv[2], "w"), indent=1)
PY
(cd "$AOU_FIG_DIR" && jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.timeout=-1 "$NB")
cp "$AOU_FIG_DIR"/11c/tables/*.csv "$AOU_FIG_DIR/tables/"

# 2-4. figures (R: ggplot2 patchwork dplyr readr)
cd "$HERE"
Rscript make_aou_paper_figures.R
python export_aou_figure_data.py
Rscript make_aou_ed_figures.R
ls -l "$AOU_FIG_DIR/paper_figures"
