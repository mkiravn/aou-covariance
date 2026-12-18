# All of Us figures in the paper

| figure | script | reads |
|---|---|---|
| `figS_empirical_aou_*.pdf` (supplement, 6 trait groups) | `make_aou_paper_figures.R` | `tables/` |
| `figED_empirical_aou_{1,2}.pdf` (Extended Data, `main-nat.tex`) | `make_aou_ed_figures.R` | `paper_figure_data/` |
| `paper_figure_data/*.csv` (source-data tables, see its README on Box) | `export_aou_figure_data.py` | `tables/`, `paper_figures/supplementary_panels_aou.csv` |

Upstream, all in this repo, run `1kg_eur`, `invnorm` / `base_pcs`:

```
notebooks/08_accumulate.ipynb      ~/grm_pheno_cov_1kg_eur/<pheno>__invnorm__base_pcs_merged.{full,jk}.tsv, bins_wide.txt
notebooks/11c_slide_panels.ipynb   tables/<stem>_{points,fits}.csv, panel_params.csv   (ALL_TRAITS = True for all 36)
make_aou_paper_figures.R           paper_figures/figS_empirical_aou_*, supplementary_panels_aou.csv
export_aou_figure_data.py          paper_figure_data/aou_{traits,points,fits,fit_coefficients}.csv
make_aou_ed_figures.R              paper_figures/figED_empirical_aou_{1,2}
```

Data and outputs stay out of git, in `$AOU_FIG_DIR`, which holds `tables/`, `paper_figures/`
and `paper_figure_data/`. It defaults to the Box copy (`Fall 2026/slide_panels_1kg_eur`).
`run_all.sh` sets it to `~/aou_paper_figures`.

## On the Workbench, from the merged tables

```bash
cd ~/aou-covariance && git pull && bash paper/aou_figures/run_all.sh
```

This needs the 1kg_eur merged tables (`.full.tsv`, `.jk.tsv`, `bins_wide.txt`). `run_all.sh` fetches
them from `1kg_eur/06_crossproducts/` in the bucket if `~/grm_pheno_cov_1kg_eur` lacks them;
`08_accumulate` uploads all three (before 2026-12 it uploaded `.full.tsv` only, so rerun it once). Every point is a bin of 50+
pairs, so the PDFs are aggregate and can be downloaded.

## On a laptop, from the exported tables

```bash
Rscript make_aou_paper_figures.R && python export_aou_figure_data.py && Rscript make_aou_ed_figures.R
```

The Extended Data figures use Helvetica.
