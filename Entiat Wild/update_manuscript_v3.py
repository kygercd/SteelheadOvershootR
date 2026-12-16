"""Build v3 of the Entiat manuscript (tracked and clean) from the v2 Word file.
Changes: Model 2 rerun with corrected spill (refit_model2_corrected_spill.R) and the
description of the priors. v2 is not changed.
Usage: python update_manuscript_v3.py <model2_summary.csv> <output folder>   (needs lxml, defusedxml)
CSV columns: term,mean,lo,hi,p_pos,n,years for spring, fall, harvest."""
import copy, csv, math, re, shutil, subprocess, sys, tempfile
from pathlib import Path
HERE = Path(__file__).resolve().parent
SC = HERE.parent / "WDFW_response/manuscript_revision/scripts"
sys.path.insert(0, str(SC))
from lxml import etree  # noqa: E402
from redline import Doc, W  # noqa: E402

r = {x["term"]: x for x in csv.DictReader(open(sys.argv[1]))}
out = Path(sys.argv[2]).resolve(); V2 = HERE / "Entiat_Wild_Steelhead_Wells_Overshoot_Manuscript_v2.docx"
tmp = Path(tempfile.mkdtemp()); u = tmp / "d"
subprocess.run(["unzip", "-qo", str(V2), "-d", str(u)], check=True)
sg = lambda x, k=3: f"{float(x):+.{k}f}".replace("-", "−")
OR = lambda t, k="mean": f"{math.exp(float(r[t][k])):.2f}"
pp = lambda t: f"{float(r[t]['p_pos']):.3f}"
ci = lambda t: f"{sg(r[t]['lo'])}, {sg(r[t]['hi'])}"
n, ny = r["fall"]["n"], r["fall"]["years"]
for t in ("fall", "spring"):   # the wording below holds only under these conditions
    assert float(r[t]["mean"]) > 0 and float(r[t]["lo"]) < 0 < float(r[t]["hi"]), t
assert float(r["fall"]["p_pos"]) < 0.938 and n == "170"

d = Doc(u, date="2026-12-15T00:00:00Z")
def R(old, new, c=None):
    """Tracked replace; matches regular spaces in `old` to non-breaking spaces in the document."""
    hits = [(p, "".join(x for _, x in d._runs(p))) for p in d.paras()]
    hits = [(p, s) for p, s in hits if old in s.replace("\u00a0", " ")]
    assert len(hits) == 1, (len(hits), old[:70])
    p, s = hits[0]; i = s.replace("\u00a0", " ").index(old)
    return d.replace(p, s[i:i + len(old)], new, comment=c)

# Abstract
R("Fall spill hours at Wells Dam showed a suggestive positive association with Group B Entiat return probability "
  "(OR = 1.33; 95% CI: 0.93–1.97; P(β > 0) = 0.938), though the credible interval spans zero.",
  "Neither fall nor spring spill hours at Wells Dam had a credible association with Group B Entiat return probability "
  f"(fall OR = {OR('fall')}; 95% CI: {OR('fall','lo')}–{OR('fall','hi')}; P(β > 0) = {pp('fall')}).",
  "Model 2 was rerun after two errors were found in the spill data. (1) Hourly records with shifted columns had total "
  "river flow in the spill field; this affected 8 fish (return years 2019 and 2021) and had little effect on results. "
  "(2) 17 fish (1 from 2010, 5 from 2024, 11 from 2025) were given the spill of the wrong year. The 2025 fish need spill from "
  "January–March 2026, which is not in our files, so they are left out of Model 2 only. No other model uses spill.")
# Methods
R("were obtained from Columbia River DART and supplemented with 2024–2025 data provided by Douglas County PUD.",
  "were obtained from the U.S. Army Corps of Engineers (USACE) water quality database (stations WELW through 2024 and WEL for 2025; USACE 2026).",
  "Source correction. The v2 text cited DART and Douglas County PUD. Both spill files are USACE data: spill and flow match the USACE "
  "files exactly in every month checked (2004–2025).")
R("(August 1–November 30, assigned to the following return year) and spring holding window (January 1–March 31) for each return year. "
  "All 181 Group B fish had complete spill data.",
  "(August 1–November 30 of the return year) and the following spring holding window (January 1–March 31). "
  "In 210 hourly records from May 2019 to February 2023, the data columns in the USACE files were shifted and total river flow appeared in "
  "the spill field. Correct spill values for these hours could not be confirmed, so the records were omitted (treated as missing, not as "
  "zero spill). In the 64 omitted records within the spill windows, the value that appears to be spill was zero, so omitting them is not "
  "expected to affect the spill metrics. Spill data were available for "
  f"{n} of the 181 Group B fish. The 11 fish from return year 2025 were excluded from Model 2 because January–March 2026 spill "
  "data were not available.")
R("Weakly informative priors were used: Normal(0, 1.5) on all fixed effects; Exponential(1) on year SD (Gelman et al. 2008).",
  "Weakly informative priors were used (Gelman et al. 2008). For Models 1, 1c, and 2, priors were Normal(0, 2) on the intercept, "
  "Normal(0, 1) on all other fixed effects, and Half-Normal(0, 1) on the year SD. For the strict and sensitivity outcome models "
  "(S1/S2, S1r/S2r, and S1s/S2s), priors were Normal(0, 1.5) on the intercept and all other fixed effects and Exponential(1) on the year SD.",
  "Correction. The v2 text gave the priors of the strict and sensitivity models for all models. These are the priors stored in "
  "the fitted model objects. No model was rerun for this.")
R("(Group B only, n = 181): EntiatDetected", f"(Group B only, n = {n}): EntiatDetected")
# Results
R("Among all 181 Group B fish, fall spill hours showed a suggestive positive association with Entiat return probability that did "
  "not reach full credibility (Table 3; Figure 5):",
  f"Among the {n} Group B fish with complete spill data ({ny} return years), neither fall nor spring spill hours had a credible association with Entiat "
  "return probability (Table 3; Figure 5):")
for name, t, old in (("Fall Spill Hours (std)", "fall", "β = +0.285 (95% CI: −0.077, +0.677); OR = 1.33; P(β > 0) = 0.938"),
                     ("Spring Spill Hours (std)", "spring", "β = +0.219 (95% CI: −0.199, +0.667); OR = 1.24; P(β > 0) = 0.843")):
    R(old, f"β = {sg(r[t]['mean'])} (95% CI: {ci(t)}); OR = {OR(t)}; P(β > 0) = {pp(t)}")
R("β = +0.172 (95% CI: −0.765, +1.100); OR = 1.19", f"β = {sg(r['harvest']['mean'])} (95% CI: {ci('harvest')}); OR = {OR('harvest')}")
R(" The fall spill effect (P(β > 0) = 0.938) is the strongest signal in the model and warrants continued monitoring as more return years accumulate.", "")
R("[Figure 5. Model 2 results (Group B fish, n = 181).", f"Figure 5. Model 2 results (Group B fish with complete spill data, n = {n}).",
  "The v2 file had only this caption in brackets, with no image. The image is now added, from the corrected Model 2 "
  "(generate_figures.R).")
R("colored by harvest status.]", "colored by harvest status.")
# insert the Figure 5 image before its caption, built from the Figure 6 picture already in the document
pic = copy.deepcopy(next(x for x in d.body.iter(W + "drawing") if "rId6" in etree.tostring(x, encoding="unicode")))
xml = etree.tostring(pic, encoding="unicode")
assert xml.count('cy="2667000"') == 2 and xml.count('"rId6"') == 1
xml = (xml.replace('cy="2667000"', 'cy="2182091"').replace('"rId6"', '"rIdFig5"').replace("Figure 6. Outcome comparison.", "Figure 5. Model 2 results."))
xml = re.sub(r'(<wp:docPr id=")\d+(" name=")[^"]*', r"\g<1>90001\g<2>Figure 5", xml)
cap = d.find("Figure 5. Model 2 results (Group B fish with")
fig = d.new_para(cap.getprevious(), "x", ppr_from=d.find("Both spill metrics show positive point estimates"))
run = next(fig.iter(W + "r")); run.remove(run.find(W + "t")); run.append(etree.fromstring(xml))
rel = u / "word/_rels/document.xml.rels"
rel.write_text(rel.read_text(encoding="utf-8").replace("</Relationships>", '<Relationship Id="rIdFig5" Type="http://schemas.openxmlformats.org/'
    'officeDocument/2006/relationships/image" Target="media/figure5.png"/></Relationships>'), encoding="utf-8")
# References
rs = d.find("Richins, S. M., and J. R. Skalski. 2018. Steelhead overshoot and fallback rates")
d.new_para(rs, "USACE (U.S. Army Corps of Engineers). 2026. Total dissolved gas monitoring data, Wells Dam (stations WEL and WELW). Northwestern Division. https://public.crohms.org/ftppub/water_quality/tdg/", ppr_from=rs)
# Table 3
for t in ("spring", "fall"):
    for tr in d.body.iter(W + "tr"):
        cells = [c.find(W + "p") for c in tr.findall(W + "tc")]
        if d.text(cells[0]).startswith(f"M2 {t} spill"):
            vals = [f"M2 {t} spill (n = {n})", None, sg(r[t]["mean"]), OR(t), f"[{ci(t)}]", f"{1 - float(r[t]['p_pos']):.3f}"]
            for p, v in zip(cells, vals):
                if v and v != d.text(p): d.replace(p, d.text(p), v, whole=True)
            break
    else: raise SystemExit(t)
# Discussion
R("Spill at Wells Dam: Suggestive but Inconclusive", "Spill at Wells Dam: Inconclusive")
R("When the spill analysis was expanded to include all 181 Group B fish (adding 21 fish that were either re-assigned to Group B "
  "after reanalysis or from return years 2024–2025 not available in prior spill compilations), both fall and spring spill showed "
  f"positive point estimates. The fall spill effect (OR = 1.33; P(β > 0) = 0.938) is the strongest signal, suggesting that years with more fall "
  "spill at Wells Dam may be associated with higher Entiat return rates among Group B fish. However, the 95% credible interval "
  "spans zero (β: −0.077, +0.677), and this should be interpreted cautiously.",
  f"In the spill analysis ({n} Group B fish with complete spill data), both fall and spring spill showed positive point estimates, "
  f"but neither was credible (fall OR = {OR('fall')}; P(β > 0) = {pp('fall')}; spring OR = {OR('spring')}; P(β > 0) = {pp('spring')}). "
  f"The 95% credible interval for fall spill spans zero (β: {ci('fall')}), and spill varied among only {ny} return years, so these data do "
  "not show whether more spill at Wells Dam is associated with higher Entiat return rates among Group B fish.")
R("However, the effect is not yet conclusive from these data, and it is inconsistent with the companion analysis",
  "However, these data do not demonstrate an effect, and a positive effect would be inconsistent with the companion analysis")
R("whether the observed positive trend represents a real biological relationship", "whether spill affects Entiat return")
# Conclusions
R("Fall spill hours at Wells Dam showed a suggestive positive association with Group B return rates (OR = 1.33; P(β > 0) = 0.938) but "
  "the credible interval spans zero; this trend warrants continued monitoring.",
  "Neither fall nor spring spill hours at Wells Dam had a credible association with Group B return rates "
  f"(fall OR = {OR('fall')}; P(β > 0) = {pp('fall')}).")
d.save()
shutil.copy(HERE / "fig5_model2_spill.png", u / "word/media/figure5.png")
def pack(f):
    f.unlink(missing_ok=True)
    subprocess.run(["zip", "-qX", str(f), "[Content_Types].xml"], cwd=u, check=True)
    subprocess.run(["zip", "-qrXD", str(f), ".", "-x", "[Content_Types].xml"], cwd=u, check=True)
pack(out / "Entiat_Wild_Steelhead_Wells_Overshoot_Manuscript_v3_TRACKED.docx")
subprocess.run([sys.executable, str(SC / "accept.py"), str(u)], check=True)
pack(out / "Entiat_Wild_Steelhead_Wells_Overshoot_Manuscript_v3_CLEAN.docx")
shutil.rmtree(tmp); print("built; comments:", d.n_comments)
