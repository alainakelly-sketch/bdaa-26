"""Build the editable 48 × 36 in GSE33000 scientific poster."""

from pathlib import Path
from tempfile import TemporaryDirectory
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR
from pptx.util import Inches, Pt

FINAL = Path("reports/final")
MODELS = Path("reports/modeling")
NAVY = "153048"
TEAL = "146F78"
INK = "243C50"
MUTED = "465D71"
WHITE = "FFFFFF"
W = 14.65


def rgb(code):
    return RGBColor.from_string(code)


def box(slide, x, y, w, h, fill):
    shape = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(x), Inches(y), Inches(w), Inches(h)
    )
    shape.fill.solid()
    shape.fill.fore_color.rgb = rgb(fill)
    shape.line.fill.background()


def text(slide, x, y, w, h, content, size=28, color=INK, bold=False):
    frame = slide.shapes.add_textbox(
        Inches(x), Inches(y), Inches(w), Inches(h)
    ).text_frame
    frame.margin_left = frame.margin_right = frame.margin_top = frame.margin_bottom = 0
    frame.word_wrap = True
    frame.vertical_anchor = MSO_ANCHOR.TOP
    for i, line in enumerate(content.splitlines()):
        paragraph = frame.paragraphs[0] if i == 0 else frame.add_paragraph()
        paragraph.text = line
        paragraph.font.name = "Liberation Sans"
        paragraph.font.size = Pt(size)
        paragraph.font.bold = bold
        paragraph.font.color.rgb = rgb(color)
        paragraph.space_after = Pt(10)


def heading(slide, x, y, title):
    box(slide, x, y + 0.75, W, 0.033, "C3D9DF")
    text(slide, x, y, W, 0.68, title, 36, TEAL, True)


def image(slide, x, y, w, h, path):
    with Image.open(path) as photo:
        ratio = photo.width / photo.height
    width = min(w, h * ratio)
    height = width / ratio
    slide.shapes.add_picture(str(path), Inches(x + (w - width) / 2),
                             Inches(y + (h - height) / 2),
                             width=Inches(width), height=Inches(height))


def poster_figures(directory):
    ranked = pd.read_csv(FINAL / "shap/held_out_overall.csv").head(10)
    fig, ax = plt.subplots(figsize=(5.5, 5.6), layout="constrained")
    ax.barh(ranked.gene, ranked.mean_abs_shap, color="#146F78")
    ax.invert_yaxis()
    ax.set(title="Top held-out SHAP genes", xlabel="Mean |SHAP| (logit units)")
    ax.tick_params(labelsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(directory / "shap.png", dpi=250)
    plt.close(fig)
    data = Path("data/processed")
    meta = pd.read_parquet(data / "sample_metadata.parquet").sort_values("diagnosis")
    genes = pd.read_parquet(data / "expression_samples_x_genes.parquet",
                            columns=ranked.gene.tolist()).loc[meta.index]
    z = (genes - genes.mean()) / genes.std()
    sizes = meta.diagnosis.value_counts().sort_index()
    bounds = np.r_[0, sizes.cumsum()]
    fig, ax = plt.subplots(figsize=(6.8, 5.6), layout="constrained")
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#bcbcbc")
    heatmap = ax.imshow(z.T, aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5)
    ax.set(title="Expression of leading genes", yticks=np.arange(len(ranked)),
           yticklabels=ranked.gene, xticks=(bounds[:-1] + bounds[1:]) / 2,
           xticklabels=["AD", "HD", "Control"])
    for boundary in bounds[1:-1]:
        ax.axvline(boundary - 0.5, color="black", linewidth=0.75)
    fig.colorbar(heatmap, ax=ax, label="Expression z-score")
    fig.savefig(directory / "heatmap.png", dpi=250)
    plt.close(fig)
    terms = pd.read_csv(FINAL / "enrichment/terms_Control.csv")
    terms = terms[terms.overlap.gt(0)].groupby("library", sort=False).head(1)
    fig, ax = plt.subplots(figsize=(10.3, 3.8), layout="constrained")
    index = np.arange(len(terms))
    points = ax.scatter(terms.fold_enrichment, index, s=40 + 30 * terms.overlap,
                        c=terms.q_value, vmin=0, vmax=1, cmap="viridis_r")
    names = [f"{row.library} · {textwrap.shorten(row.term, 47)}" for row in terms.itertuples()]
    ax.set(yticks=index, yticklabels=names, xlabel="Observed / expected overlap",
           title="Top terms in the control gene list")
    ax.invert_yaxis()
    ax.margins(x=0.17, y=0.22)
    for i, row in enumerate(terms.itertuples()):
        ax.annotate(f"{row.overlap}", (row.fold_enrichment, i), xytext=(10, 0),
                    textcoords="offset points", va="center")
    fig.colorbar(points, ax=ax, label="BH-adjusted p")
    fig.savefig(directory / "enrichment.png", dpi=250)
    plt.close(fig)


def main(directory):
    poster_figures(directory)
    presentation = Presentation()
    presentation.slide_width = Inches(48)
    presentation.slide_height = Inches(36)
    slide = presentation.slides.add_slide(presentation.slide_layouts[6])
    box(slide, 0, 0, 48, 36, "F3F7F8")
    box(slide, 0, 0, 48, 4.35, NAVY)
    box(slide, 0, 4.35, 48, 0.15, TEAL)
    text(slide, 1.05, 0.45, 46, 2.55,
         "Machine Learning Classification of Alzheimer’s and Huntington’s Disease\n"
         "Using Prefrontal Cortex Gene Expression", 74, WHITE, True)
    text(slide, 1.10, 3.20, 46, 0.65,
         "BDAA Machine Learning Cohort  •  The Ohio State University  •  GEO GSE33000", 32, "C9E8EA")
    for x in (0.65, 16.33, 32.01):
        box(slide, x, 5.0, 15.32, 29.65, WHITE)

    x = 0.98
    heading(slide, x, 5.48, "Research question")
    text(slide, x, 6.55, W, 3.4,
         "Can expression in the dorsolateral prefrontal cortex distinguish Alzheimer’s disease "
         "(AD), Huntington’s disease (HD), and non-demented controls? We expected the "
         "expression models to outperform demographic and majority-class baselines. "
         "AD and HD both involve neurodegeneration but differ in genetics and clinical course.")
    heading(slide, x, 10.05, "Cohort and quality control")
    text(slide, x, 11.05, W, 2.2,
         "GSE33000 contains 624 postmortem BA9 samples profiled on the GPL4372 two-color array. "
         "AD contributed 310 samples, HD and controls 157 each. Expression is a log₂ sample-to-pool ratio.")
    image(slide, x, 13.45, W, 10.1, FINAL / "qc/cohort_qc.png")
    text(slide, x, 23.62, W, 2.5,
         "Age at death averaged 80.6 years (AD), 55.9 (HD), and 63.5 (controls). "
         "Women made up 56.5%, 47.1%, and 21.7%, respectively.", 25, MUTED)
    heading(slide, x, 26.10, "From probes to genes")
    text(slide, x, 27.13, W, 5.3,
         "Retained 19,031 genes from 39,280 probes after filtering missing or ambiguous probes "
         "and selecting one probe per Entrez ID. The processed matrix has 1.23% missing values. "
         "Nine sex-discordance flags and one unscored sample were retained. "
         "Expression rows, diagnosis labels, and all retained gene identifiers were verified.")

    x = 16.66
    heading(slide, x, 5.48, "Nested five-fold validation")
    for offset, width, label in [(0.0, 4.45, "Split by diagnosis"),
                                 (5.07, 4.55, "Tune in inner CV"),
                                 (10.22, 4.43, "Score outer holdout")]:
        box(slide, x + offset, 6.55, width, 0.8, "DDEFF0")
        text(slide, x + offset + 0.13, 6.71, width - 0.25, 0.48, label, 24, TEAL, True)
    for offset in [4.58, 9.72]:
        text(slide, x + offset, 6.7, 0.45, 0.45, "→", 26, TEAL)
    text(slide, x, 7.69, W, 2.3,
         "Each inner search tunes macro F1 on outer-training data. Median imputation, ANOVA "
         "selection, and scaling are fitted within training splits. Each sample contributes "
         "one held-out prediction. Sample IDs are excluded as predictors.", 27)
    heading(slide, x, 10.32, "Performance across model families")
    comparison = pd.read_csv(MODELS / "model_comparison.csv", index_col="model")
    table = slide.shapes.add_table(7, 4, Inches(x), Inches(11.34),
                                   Inches(W), Inches(6.05)).table
    for column, width in zip(table.columns, [6.0, 2.85, 2.82, 2.98]):
        column.width = Inches(width)
    rows = [("Model", "Accuracy", "Macro F1", "Macro AUC")]
    for name, title in [
        ("expression_logistic", "Logistic regression"), ("expression_rbf_svm", "RBF SVM"),
        ("expression_gradient_boosting", "Gradient boosting"),
        ("expression_random_forest", "Random forest"),
        ("age_sex", "Age + sex baseline"), ("majority", "Majority baseline"),
    ]:
        row = comparison.loc[name]
        rows.append((title, f"{row.accuracy_mean:.2%}", f"{row.macro_f1_mean:.3f}",
                     f"{row.macro_ovr_auc_mean:.3f}"))
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            cell = table.cell(i, j)
            cell.text = value
            cell.fill.solid()
            cell.fill.fore_color.rgb = rgb(NAVY if i == 0 else "DDEFF0" if i == 1 else "F3F7F8")
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            paragraph = cell.text_frame.paragraphs[0]
            paragraph.font.name = "Liberation Sans"
            paragraph.font.size = Pt(27)
            paragraph.font.bold = i <= 1
            paragraph.font.color.rgb = rgb(WHITE if i == 0 else INK)
    text(slide, x, 17.68, W, 1.7,
         "Logistic regression accuracy was 92.95% ± 2.97 percentage points "
         "across the five outer folds. Its final fitted pipeline selected 500 genes.", 26, TEAL, True)
    heading(slide, x, 19.76, "Held-out logistic predictions")
    image(slide, x, 20.83, 7.1, 6.7, MODELS / "confusion_expression_logistic.png")
    image(slide, x + 7.4, 20.83, 7.25, 6.7, MODELS / "roc_expression_logistic.png")
    text(slide, x, 27.86, W, 2.45,
         "Pooled recall was 93.5% for AD, 93.6% for HD, and 91.1% for controls. "
         "ROC curves pool held-out probabilities and compare each diagnosis with the other two.", 26)
    heading(slide, x, 30.48, "Interpretation")
    text(slide, x, 31.49, W, 2.3,
         "Gene expression distinguished the three groups in this cohort. "
         "The demographic baseline also performed well, so confounding remains plausible.", 27)

    x = 32.34
    heading(slide, x, 5.48, "What drove the predictions?")
    text(slide, x, 6.54, W, 1.65,
         "Linear SHAP explained held-out class scores. Leading genes were SWAP70 (AD), "
         "OTP (HD), and RANBP1 (control).", 26)
    image(slide, x, 8.05, 6.55, 7.25, directory / "shap.png")
    image(slide, x + 6.65, 8.05, 8.0, 7.25, directory / "heatmap.png")
    text(slide, x, 15.43, W, 2.05,
         "SWAP70 is linked to actin regulation and immune-cell biology; OTP to developmental "
         "gene regulation; BOLA3 to mitochondrial iron–sulfur cluster maturation. "
         "These functions motivate hypotheses about the predictive signal.", 25)
    heading(slide, x, 18.00, "Gene Ontology and KEGG")
    text(slide, x, 19.01, W, 1.72,
         "No GO or KEGG terms met BH q < 0.05. The closest control terms "
         "involved complement binding and apoptotic cell clearance (q = 0.073).", 26, TEAL, True)
    image(slide, x, 20.64, W, 5.65, directory / "enrichment.png")
    heading(slide, x, 26.58, "Limitations and conclusion")
    text(slide, x, 27.60, W, 3.62,
         "Age, sex, sample flags, and possible processing-order effects may contribute to "
         "performance. The shared pool and cohort-wide probe filtering constrain interpretation. "
         "The high-dimensional postmortem data lack external validation. "
         "Predictive importance supports follow-up hypotheses about association, with no causal or diagnostic validation.", 25)
    heading(slide, x, 31.42, "References")
    text(slide, x, 32.39, W, 1.66,
         "Narayanan et al., Mol Syst Biol 2014 (PMID 25080494) · NCBI GEO GSE33000\n"
         "Lundberg & Lee, NeurIPS 2017 · NCBI Gene and gene2go · KEGG REST", 21, MUTED)
    box(slide, 0, 35.10, 48, 0.90, NAVY)
    text(slide, 0.98, 35.28, 46, 0.48,
         "GSE33000  •  AD = Alzheimer’s disease  •  HD = Huntington’s disease  •  "
         "SHAP = SHapley Additive exPlanations", 22, WHITE)
    (FINAL / "poster").mkdir(parents=True, exist_ok=True)
    presentation.save(FINAL / "poster/BDAA_GSE33000.pptx")


if __name__ == "__main__":
    with TemporaryDirectory() as temporary:
        main(Path(temporary))
