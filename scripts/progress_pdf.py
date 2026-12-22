"""Progress figures for collaborators, from what the stages already saved to report/, into one PDF + a zip of the PNGs.
    python scripts/progress_pdf.py [runs ...] [--out FILE]"""
import argparse, datetime, glob, json, os, shutil, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from aoucov import load_run

RUNS = ["chb_chs", "stu_itu_beb", "pjl", "yri", "lwk", "asw_10k", "mxl", "asw", "even_10k", "uniform_10k", "ceu_gbr_10k"]
# (section, stage, figure glob, per run?)
SECTIONS = [
    ("1. Sample sets", [("pop_gates", "kept_by_population", False)]),
    ("2. iLASH relatives", [("ilash_relatives", "relatives_by_group", False), ("ilash_relatives", "ibd_partners", False), ("ibd_pileup", "ibd_pileup_*", False)]),
    ("3. IBD vs other relatedness estimators", [("ibd_vs_kinship", "binned_by_ibd", True), ("greml_across_pops", "relatedness_hist", False)]),
    ("4. Phenotypic covariance on IBD", [("pheno_cov_ibd", "ibd_binned_covariance", True), ("pheno_cov_ibd", "ibd_binned_covariance_bulk", True), ("pheno_cov_ibd", "ibd_bin_counts", True)]),
    ("5. Phenotypic covariance on GRM, PC-Relate, Weir-Goudet", [("pheno_cov_ibd|kin_pheno_cov", "binned_covariance_*", True)]),
    ("6. Slope coefficients", [("pheno_cov_ibd|kin_pheno_cov", "fit_coefficients", True), ("pheno_cov_ibd|kin_pheno_cov", "fit_coefficients_by_scope", True)]),
    ("7. GREML h2", [("greml_across_pops", "h2_by_trait", False)]),
    ("8. HE h2 vs cross-product slope", [("greml_across_pops", "he_vs_crossproduct_slope", False)]),
    ("9. Estimators and relatedness matrices", [("greml_across_pops", "greml_vs_he", False), ("greml_across_pops", "matrix_vs_grm*", False)]),
    ("10. Unrelated vs related slopes, GRM < 0.05 vs IBD", [("unrel_vs_rel", "scatter", False), ("unrel_vs_rel", "forest_diff*", False), ("unrel_vs_rel", "diff_by_trait", False), ("unrel_vs_rel", "grm_unrel_vs_ibd", False)]),
    ("11. Geography (zip3) vs relatedness", [("geo_cov", "geo_binned", True), ("geo_cov", "geo_fit_coefficients", True), ("geo_cov", "ses_binned", True), ("geo_cov", "ses_fit_coefficients", True)]),
]


def captions(d):
    try:
        return {f["file"]: f.get("caption", "") for f in json.load(open(f"{d}/summary.json"))["files"]}
    except Exception:
        return {}


def find(cfgs, stages, pat, per_run):
    """[(label, png, caption)]; per run: first stage that has it; cross-run: newest copy in any run's report/."""
    out = []
    for run, cfg in cfgs.items():
        for st in stages.split("|"):
            d = cfg.path("report", st)
            hits = sorted(glob.glob(f"{d}/{pat}.png"))
            if hits:
                cap = captions(d)
                out += [(run, h, cap.get(os.path.basename(h), "")) for h in hits]
                break
    if per_run or not out:
        return out
    newest = {}
    for _, png, cap in out:   # one copy per figure name
        b = os.path.basename(png)
        if b not in newest or os.path.getmtime(png) > os.path.getmtime(newest[b][0]):
            newest[b] = (png, cap)
    return [("all", png, cap) for png, cap in newest.values()]


def page(pdf, title, png, caption):
    img = plt.imread(png); h, w = img.shape[:2]
    fig = plt.figure(figsize=(11, 8.5))
    ax = fig.add_axes([0.03, 0.08, 0.94, 0.84]); ax.imshow(img); ax.axis("off")
    fig.text(0.03, 0.96, title, fontsize=13, weight="bold", va="top")
    fig.text(0.03, 0.02, caption, fontsize=8, wrap=True)
    pdf.savefig(fig, dpi=200); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="*", default=RUNS)
    ap.add_argument("--out", default=os.path.expanduser(f"~/aucov_runs/progress_{datetime.date.today():%Y%m%d}.pdf"))
    a = ap.parse_args()
    cfgs = {}
    for r in a.runs:
        try:
            cfgs[r] = load_run(r)
        except Exception as e:
            print(r, "skipped:", e)
    figdir = a.out[:-4] + "_figs"; shutil.rmtree(figdir, ignore_errors=True); os.makedirs(figdir)
    manifest, k = [], 0
    with PdfPages(a.out) as pdf:
        for sec, items in SECTIONS:
            n0 = len(manifest)
            for stages, pat, per_run in items:
                for lab, png, cap in find(cfgs, stages, pat, per_run):
                    k += 1
                    name = f"{k:03d}_{lab}_{os.path.basename(png)}"
                    shutil.copy(png, f"{figdir}/{name}")
                    page(pdf, f"{sec}: {lab}", png, cap)
                    manifest.append({"section": sec, "group": lab, "file": name, "caption": cap})
            print(f"{sec}: {len(manifest) - n0} figures" + ("  <- nothing found" if len(manifest) == n0 else ""))
    json.dump(manifest, open(f"{figdir}/manifest.json", "w"), indent=1)
    shutil.make_archive(figdir, "zip", figdir)
    print("wrote", a.out, "and", figdir + ".zip")


if __name__ == "__main__":
    main()
