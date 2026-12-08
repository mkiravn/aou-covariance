// Progress deck from scripts/progress_pdf.py's PNG folder:  node slides/build_progress.js <figs_dir> [out.pptx]
const fs = require("fs"), path = require("path"), os = require("os"), cp = require("child_process");
const pptxgen = require("pptxgenjs"), sizeOf = require("image-size");

const DIR = process.argv[2], OUT = process.argv[3] || "progress_deck.pptx";
const M = JSON.parse(fs.readFileSync(path.join(DIR, "manifest.json")));
const pres = new pptxgen();
pres.layout = "LAYOUT_WIDE";   // 13.33 x 7.5
pres.theme = { headFontFace: "Calibri", bodyFontFace: "Calibri" };
pres.title = "Relatedness and phenotypic covariance: progress";
pres.defineSlideMaster({ title: "TITLE", background: { color: "FFFFFF" }, objects: [
  { placeholder: { options: { name: "title", type: "title", x: 0.8, y: 2.3, w: 11.5, h: 1.6, fontSize: 36, bold: true, color: "1A1A1A", valign: "bottom" }, text: "" } },
  { placeholder: { options: { name: "body", type: "body", x: 0.8, y: 4.1, w: 11.5, h: 1.0, fontSize: 18, color: "444444" }, text: "" } },
] });
pres.defineSlideMaster({ title: "CONTENT", background: { color: "FFFFFF" }, slideNumber: { x: 12.4, y: 7.0, fontSize: 10, color: "999999" }, objects: [
  { placeholder: { options: { name: "title", type: "title", x: 0.5, y: 0.25, w: 12.3, h: 0.7, fontSize: 26, bold: true, color: "1A1A1A", valign: "top" }, text: "" } },
] });

let sec = "";
function slide(title, caption) {
  const s = pres.addSlide({ masterName: "CONTENT", sectionTitle: sec });
  s.addText(title, { placeholder: "title" });
  if (caption) s.addText(caption, { x: 0.5, y: 6.55, w: 11.7, h: 0.85, fontSize: 14, color: "555555", isTextBox: true, valign: "top" });
  return s;
}
function crop(f, c) {   // c = { t, b } fractions trimmed
  const d = sizeOf(f), h = Math.round(d.height * (1 - c.t - c.b));
  const out = path.join(os.tmpdir(), "progress_crops", `${path.basename(f, ".png")}_${c.t}_${c.b}.png`);
  fs.mkdirSync(path.dirname(out), { recursive: true });
  cp.execFileSync("magick", [f, "-crop", `${d.width}x${h}+0+${Math.round(d.height * c.t)}`, "+repage", out]);
  return out;
}
function mg(name, args) {   // magick into the crop cache
  const out = path.join(os.tmpdir(), "progress_crops", name);
  fs.mkdirSync(path.dirname(out), { recursive: true });
  cp.execFileSync("magick", [...args, out]); return out;
}
function fitTop(f) {   // slope + intercept rows, with the legend from the bottom
  const d = sizeOf(f), b = path.basename(f, ".png");
  return mg(`${b}_top.png`, ["(", f, "-crop", `${d.width}x${Math.round(d.height * 0.448)}+0+0`, "+repage", ")",
    "(", f, "-crop", `${d.width}x${Math.round(d.height * 0.065)}+0+${Math.round(d.height * 0.935)}`, "+repage", ")", "-append"]);
}
function gridBlock(f, which) {   // 7-matrix pairs grid (1996 px wide): the raw 3x3 or the normalised 3x3, with axis labels and legend
  const k = sizeOf(f).width / 1996, P = (v) => Math.round(v * k), b = path.basename(f, ".png"), C = (w, h, x, y) => ["-crop", `${P(w)}x${P(h)}+${P(x)}+${P(y)}`, "+repage"];
  const leg = ["(", f, ...C(140, 200, 1856, 0), ")"];
  if (which === "raw")
    return mg(`${b}_raw.png`, ["(", "(", f, ...C(935, 800, 0, 130), ")", "(", f, ...C(935, 50, 0, 1742), ")", "-append", ")", ...leg, "-background", "white", "-gravity", "north", "+append"]);
  return mg(`${b}_norm.png`, ["(", "(", f, ...C(84, 860, 0, 932), "-fill", "white", "-draw", `rectangle 0,0 ${P(84)},${P(266)}`, ")", "(", f, ...C(866, 860, 929, 932), ")", "+append", ")", ...leg, "-background", "white", "-gravity", "north", "+append"]);
}
function place(s, f, x, y, w, h, c) {   // fit inside the box, keep aspect
  if (c) f = crop(f, c);
  const d = sizeOf(f), k = Math.min(w / d.width, h / d.height), iw = d.width * k, ih = d.height * k;
  s.addImage({ path: f, x: x + (w - iw) / 2, y: y + (h - ih) / 2, w: iw, h: ih, altText: path.basename(f) });
}
const F = (m) => path.join(DIR, m.file);
const pick = (re) => M.filter((m) => re.test(m.file));
const pairs = (a) => a.reduce((o, m, i) => (i % 2 ? o[o.length - 1].push(m) : o.push([m]), o), []);
const Y0 = 1.0, H = 5.5;

const t = pres.addSlide({ masterName: "TITLE" });
t.addText("Relatedness and phenotypic covariance across AoU populations", { placeholder: "title" });
t.addText("Progress, 19 Nov – 7 Dec 2026", { placeholder: "body" });

const SEC = (title, pts, head) => {
  sec = title; pres.addSection({ title });
  if (!pts) return;
  const s = pres.addSlide({ masterName: "CONTENT", sectionTitle: sec });
  s.addText(head || `What we did: ${title}`, { placeholder: "title" });
  s.addText(pts.map((t, i) => ({ text: t, options: { bullet: true, breakLine: i < pts.length - 1 } })),
    { x: 0.8, y: 1.4, w: 11.7, h: 5.3, fontSize: 24, color: "333333", valign: "top", paraSpaceAfter: 14, isTextBox: true });
};

SEC("Sample sets", ["8 AoU sample sets: 5 single-ancestry (chb_chs, stu_itu_beb, pjl, yri, lwk) and 3 mixed-ancestry 10K samples (asw_10k, even_10k, uniform_10k)", "Relatives kept in every set", "Traits: height, BMI, systolic BP, HDL, LDL, platelets, hemoglobin"]);
for (const m of pick(/kept_by_population/)) place(slide("Sample sets by N", m.caption), F(m), 0.5, Y0, 12.3, H);

SEC("iLASH relatives", ["Called IBD segments between every pair with iLASH", "IBD relatedness = total shared cM / (2 × genome cM); segments ≥ 2.9 cM"], "iLASH relatives");
for (const m of pick(/relatives_by_group/)) {   // middle panel only
  const d = sizeOf(F(m)), l = Math.round(d.width * 0.3276), w = Math.round(d.width * (1 - 0.3276 - 0.34035));
  place(slide("Relatives by group"), mg(`${path.basename(m.file, ".png")}_mid.png`, [F(m), "-crop", `${w}x${d.height}+${l}+0`, "+repage"]), 0.5, Y0, 12.3, H);
}
for (const m of pick(/ibd_partners/)) place(slide("IBD partners per person", m.caption), F(m), 0.5, Y0, 12.3, H);

SEC("IBD vs other relatedness", ["Three genotype-based relatedness matrices: GRM, PC-Relate, Weir-Goudet", "Compared each against IBD"]);
for (const m of pick(/binned_by_ibd/)) place(slide(`IBD vs GRM, PC-Relate, Weir-Goudet: ${m.group}`, m.caption), F(m), 0.4, Y0, 12.5, H);

if (fs.existsSync(path.join(DIR, "ibd_scale.png")))
  place(slide("IBD vs PC-Relate scale on close relatives", "Mean IBD and PC-Relate relatedness of 3rd-, 2nd-, 1st-degree pairs (degree by PC-Relate, 21+ pairs); dotted: equal scale; dashed: chb_chs before the iLASH masking fix; yri, lwk: no degree with 21+ pairs"), path.join(DIR, "ibd_scale.png"), 0.4, Y0, 12.5, H);

for (const m of pick(/relatedness_hist/)) {
  const pf = path.join(DIR, "relatedness_hist_paired.png");   // columns re-ordered, raw beside norm
  place(slide("Pairs per unit relatedness, every matrix", "Pairs per bin ÷ bin width (bins differ in width); bins with 21+ pairs, max over traits; IBD: pairs with no segments not shown"), fs.existsSync(pf) ? pf : F(m), 0.4, Y0, 12.5, H);
}

SEC("Phenotypic covariance on IBD", ["For each pair: product of their trait values (adjusted for covariates and PCs)", "Averaged within IBD bins → phenotypic covariance against relatedness", "Bins with 20 or fewer pairs hidden (AoU rule)"], "Phenotypic covariance on IBD");
for (const m of pick(/ibd_binned_covariance\.png$/)) {
  place(slide(`Phenotypic covariance on IBD: ${m.group}`, m.caption), F(m), 0.4, Y0, 12.5, H);
  const z = M.find((q) => q.group === m.group && /ibd_binned_covariance_bulk/.test(q.file));
  if (z) place(slide(`Phenotypic covariance on IBD, IBD < 0.02: ${m.group}`, z.caption), F(z), 0.4, Y0, 12.5, H);
}

SEC("Phenotypic covariance on GRM, PC-Relate, Weir-Goudet", ["Same pairwise covariance, binned by each genotype matrix", "Raw and normalised: a_ij / √(a_ii · a_jj), so every person’s self-relatedness is 1", "Normalising removes inflation of the diagonal (inbreeding, ancestry structure)"]);
if (fs.existsSync(path.join(DIR, "diagonals.png")))
  place(slide("Relatedness-matrix diagonals", "Mean (dot) and min–max (line) of a_ii per matrix; none ≤ 0. GRM and Weir-Goudet run high in even_10k and uniform_10k (ancestry structure), PC-Relate stays at ~1; normalising by √(a_ii·a_jj) should matter only there"), path.join(DIR, "diagonals.png"), 0.4, Y0, 12.5, H);
{
  const s = slide("Normalising a relatedness matrix by its diagonal");
  s.addText([{ text: "ã", options: { italic: true } }, { text: "ij  =  " }, { text: "a", options: { italic: true } }, { text: "ij  /  √( " }, { text: "a", options: { italic: true } }, { text: "ii · " }, { text: "a", options: { italic: true } }, { text: "jj )" }],
    { x: 0.8, y: 1.6, w: 11.7, h: 1.4, fontSize: 40, align: "center", color: "1A1A1A", isTextBox: true });
  s.addText(["a_ii: person i’s relatedness with themself (1 for a non-inbred person under the model)", "Afterwards every diagonal is exactly 1, like a correlation matrix",
    "Takes out per-person inflation (inbreeding, ancestry structure) from the off-diagonal pairs", "Changes little where diagonals sit at ~1 (single-ancestry sets, PC-Relate)"].map((t, i, a) => ({ text: t, options: { bullet: true, breakLine: i < a.length - 1 } })),
    { x: 0.8, y: 3.4, w: 11.7, h: 3.3, fontSize: 22, color: "333333", valign: "top", paraSpaceAfter: 12, isTextBox: true });
}
for (const m of pick(/binned_covariance_(bulk|full)/).filter((m) => !/ibd_binned/.test(m.file)))
  place(slide(`Phenotypic covariance on relatedness${/bulk/.test(m.file) ? ", bulk" : ""}: ${m.group}`, m.caption), F(m), 0.4, Y0, 12.5, H);

SEC("Slope coefficients", ["Regressed pair trait products on relatedness", "Slope ≈ heritability, intercept ≈ shared baseline", "All pairs vs unrelated pairs only (GRM < 0.05), every matrix, raw and normalised"]);
for (const m of pick(/fit_coefficients/)) place(slide(`Slope and intercept: ${m.group}`), fitTop(F(m)), 0.4, Y0, 12.5, 6.2);

SEC("GREML h2", ["GREML (GCTA): likelihood fit of h2 to the whole relatedness matrix", "Uses the diagonal and all pairs at once", "Run per population, per trait, per matrix"]);
for (const m of pick(/h2_by_trait/)) place(slide("GREML h2 by trait and population", m.caption), F(m), 0.4, Y0, 12.5, H);

SEC("HE h2 vs cross-product slope", ["Haseman–Elston (HE-CP): regress pair products on relatedness, off-diagonal only", "Same regression as our slope, but on different people, pairs and scaling (next slides)"]);
for (const m of pick(/he_vs_crossproduct_slope/)) place(slide("Haseman-Elston h2 vs cross-product slope", m.caption), F(m), 0.4, Y0, 12.5, H);
{
  const s = slide("Cross-product slope vs HE-CP (GCTA): what differs");
  const H_ = (t) => ({ text: t, options: { bold: true, fill: { color: "E8EEF4" } } });
  const rows = [
    [H_(""), H_("Cross-product slope (kin_pheno_cov)"), H_("HE-CP (greml → GCTA --HEreg)")],
    ["Model", "y_i y_j = intercept + slope · a_ij, least squares", "same regression, off-diagonal pairs (HE-CP); h2 = V(G)/Vp"],
    ["People", "everyone in the set", "unrelated subset: greedy drop until no pair has GRM ≥ 0.05"],
    ["Pairs", "all pairs, or pairs with GRM < 0.05 (people with relatives keep their other pairs)", "all pairs among the kept people"],
    ["Phenotype", "covariate-residualised Y, used as is (slope = h2 · Var(y) if Var(y) ≠ 1)", "same Y file; GCTA scales to Vp (our built-in HE-CP standardises Y)"],
    ["Matrix", "as built, plus normalised a_ij / √(a_ii a_jj)", "subset of the raw matrix, re-written as a GCTA .grm (raw only)"],
    ["Uncertainty", "delete-block jackknife over random blocks of people", "GCTA's reported SE"],
  ];
  s.addTable(rows, { x: 0.5, y: 1.1, w: 12.3, colW: [1.7, 5.3, 5.3], fontSize: 14, color: "333333", border: { type: "solid", pt: 0.5, color: "BBBBBB" }, valign: "middle" });
  s.addText("Same people + same pairs + unit-variance y → identical. In the data: HE-CP vs slope (GRM < 0.05) r² 0.93 for GRM and Weir-Goudet; vs all pairs 0.57–0.61, relatives pull the slope up.",
    { x: 0.5, y: 6.4, w: 12.3, h: 0.9, fontSize: 14, color: "555555", isTextBox: true, valign: "top" });
}

SEC("Estimators and relatedness matrices", ["Compared estimators: GREML vs HE", "Compared matrices against each other for each estimator", "Asks: does the choice of matrix or of method change h2?"]);
for (const m of pick(/greml_vs_he/)) place(slide("GREML vs Haseman-Elston, per relatedness matrix", m.caption), F(m), 0.4, Y0, 12.5, H);
for (const m of pick(/matrix_vs_grm_slope/)) {
  const lab = /grm___0_05/.test(m.file) ? "slope, GRM < 0.05" : "slope, all pairs";
  place(slide(`Raw matrices against each other: ${lab}`, "one point per run × trait; line: y = x; upper: r²"), gridBlock(F(m), "raw"), 0.4, Y0, 12.5, H);
  place(slide(`Normalised matrices against each other: ${lab}`, "a_ij / √(a_ii · a_jj); one point per run × trait; line: y = x; upper: r²"), gridBlock(F(m), "norm"), 0.4, Y0, 12.5, H);
}
for (const [f, t] of [["r2_dots.png", "r² between h2 estimates: dot plot"], ["r2_heat.png", "r² between h2 estimates: heatmap"]])
  if (fs.existsSync(path.join(DIR, f))) place(slide(t, "r² across run × trait (n = 50–56), read from the report’s pairs grids and comparison plots"), path.join(DIR, f), 0.4, Y0, 12.5, H);
for (const m of pick(/matrix_vs_grm(\.|_he)/)) place(slide(`Relatedness matrices against each other: ${/_he_cp/.test(m.file) ? "HE-CP" : /_slope/.test(m.file) ? "slope" : "GREML"}`, m.caption), F(m), 0.4, Y0, 12.5, H);

pres.writeFile({ fileName: OUT }).then(() => console.log("wrote", OUT));
