from __future__ import annotations

import re
import csv
from datetime import date
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt, RGBColor
from PIL import Image


ROOT = Path(__file__).resolve().parents[1]
FIG_MAIN = ROOT / "figures" / "main"
FIG_SUPP = ROOT / "figures" / "supplementary"
LEGENDS_MD = ROOT / "docs" / "figure_legends.md"
OUT_DIR = ROOT / "docs" / "word"
TABLE_DIR = ROOT / "tables"


def parse_legends(path: Path) -> dict[str, tuple[str, str]]:
    text = path.read_text(encoding="utf-8")
    pattern = re.compile(r"\*\*((?:Figure|Supplementary Figure) [^*]+)\*\*\n(.+?)(?=\n\n\*\*|\n\n##|\Z)", re.S)
    out: dict[str, tuple[str, str]] = {}
    for title, legend in pattern.findall(text):
        key = title.split(".", 1)[0]
        out[key] = (title.strip(), " ".join(legend.split()))
    return out


def set_section(section, orientation: str) -> None:
    section.top_margin = Inches(0.55)
    section.bottom_margin = Inches(0.55)
    section.left_margin = Inches(0.55)
    section.right_margin = Inches(0.55)
    if orientation == "landscape":
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Inches(11)
        section.page_height = Inches(8.5)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Inches(8.5)
        section.page_height = Inches(11)


def usable_size(orientation: str) -> tuple[float, float]:
    if orientation == "landscape":
        return 9.9, 7.4
    return 7.4, 9.9


def image_size(path: Path, orientation: str, legend_len: int) -> tuple[float, float]:
    width_px, height_px = Image.open(path).size
    aspect = width_px / height_px
    page_w, page_h = usable_size(orientation)
    legend_reserve = 1.20 if legend_len < 430 else 1.45
    title_reserve = 0.45
    max_w = page_w
    max_h = page_h - legend_reserve - title_reserve
    width = max_w
    height = width / aspect
    if height > max_h:
        height = max_h
        width = height * aspect
    return width, height


def set_base_styles(doc: Document) -> None:
    styles = doc.styles
    normal = styles["Normal"]
    normal.font.name = "Calibri"
    normal.font.size = Pt(10)

    for name, size, color in [
        ("Heading 1", 16, "2E74B5"),
        ("Heading 2", 12, "2E74B5"),
    ]:
        style = styles[name]
        style.font.name = "Calibri"
        style.font.size = Pt(size)
        style.font.bold = True
        style.font.color.rgb = RGBColor.from_string(color)


def add_figure_page(doc: Document, item: dict, first: bool = False) -> None:
    if first:
        section = doc.sections[0]
    else:
        section = doc.add_section(WD_SECTION.NEW_PAGE)
    set_section(section, item["orientation"])

    heading = doc.add_paragraph()
    heading.style = doc.styles["Heading 1"]
    heading.alignment = WD_ALIGN_PARAGRAPH.LEFT
    run = heading.add_run(item["display_title"])
    run.bold = True

    img_w, img_h = image_size(item["path"], item["orientation"], len(item["legend"]))
    img_par = doc.add_paragraph()
    img_par.alignment = WD_ALIGN_PARAGRAPH.CENTER
    img_run = img_par.add_run()
    img_run.add_picture(str(item["path"]), width=Inches(img_w), height=Inches(img_h))
    img_par.paragraph_format.space_after = Pt(5)

    cap = doc.add_paragraph()
    cap.paragraph_format.space_before = Pt(2)
    cap.paragraph_format.space_after = Pt(0)
    cap.paragraph_format.line_spacing = 1.03
    label_run = cap.add_run(item["display_title"] + " ")
    label_run.bold = True
    label_run.font.size = Pt(8.6)
    legend_run = cap.add_run(item["legend"])
    legend_run.font.size = Pt(8.6)


def add_csv_table_page(doc: Document, spec: dict) -> None:
    section = doc.add_section(WD_SECTION.NEW_PAGE)
    set_section(section, spec.get("orientation", "landscape"))

    heading = doc.add_paragraph()
    heading.style = doc.styles["Heading 1"]
    heading.alignment = WD_ALIGN_PARAGRAPH.LEFT
    heading.add_run(spec["title"]).bold = True

    note = spec.get("note")
    if note:
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(4)
        run = p.add_run(note)
        run.font.size = Pt(8)
        run.italic = True

    with spec["path"].open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle))
    max_rows = spec.get("max_rows")
    if max_rows is not None:
        rows = rows[: max_rows + 1]

    if not rows:
        return

    table = doc.add_table(rows=1, cols=len(rows[0]))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.style = "Table Grid"
    font_size = Pt(spec.get("font_size", 6.8))

    for idx, value in enumerate(rows[0]):
        cell = table.rows[0].cells[idx]
        cell.text = value
        cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.TOP
        for paragraph in cell.paragraphs:
            paragraph.paragraph_format.space_after = Pt(0)
            for run in paragraph.runs:
                run.bold = True
                run.font.size = font_size

    for row_values in rows[1:]:
        row = table.add_row()
        for idx, value in enumerate(row_values):
            cell = row.cells[idx]
            cell.text = value
            cell.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.TOP
            for paragraph in cell.paragraphs:
                paragraph.paragraph_format.space_after = Pt(0)
                for run in paragraph.runs:
                    run.font.size = font_size


def build_docx(title: str, items: list[dict], out_path: Path, extra_tables: list[dict] | None = None) -> None:
    doc = Document()
    set_base_styles(doc)
    doc.core_properties.title = title
    doc.core_properties.subject = "MARCS figure set"
    doc.core_properties.keywords = "MARCS; figures"

    first_section = doc.sections[0]
    set_section(first_section, items[0]["orientation"])

    header = first_section.header.paragraphs[0]
    header.text = f"{title} | {date.today().isoformat()}"
    header.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    for run in header.runs:
        run.font.size = Pt(8)
        run.font.color.rgb = RGBColor.from_string("666666")

    for i, item in enumerate(items):
        add_figure_page(doc, item, first=i == 0)

    for table_spec in extra_tables or []:
        add_csv_table_page(doc, table_spec)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(out_path)


def with_title(legends: dict[str, tuple[str, str]], key: str, title_override: str | None = None,
               legend_suffix: str | None = None) -> tuple[str, str]:
    title, legend = legends[key]
    if title_override is not None:
        title = title_override
    if legend_suffix:
        legend = f"{legend} {legend_suffix}"
    return title, legend


def main() -> None:
    legends = parse_legends(LEGENDS_MD)

    main_specs = [
        ("Figure 1", FIG_MAIN / "Fig1_networks_genetics_sampled.png", "portrait"),
        ("Figure 2", FIG_MAIN / "Fig2_sankey_risk_diagnoses.png", "portrait"),
        ("Figure 3", FIG_MAIN / "Fig3_KM_OS_PFS.png", "landscape"),
        ("Figure 4", FIG_MAIN / "Fig4_KM_risk_groups_risk_table.png", "landscape"),
        ("Figure 5", FIG_MAIN / "Fig5_MDSAML_KM_risk_table.png", "landscape"),
        ("Figure 6", FIG_MAIN / "Fig6_Treatment_OS_PFS_byCluster_risk_table.png", "landscape"),
    ]
    main_items = []
    for key, path, orientation in main_specs:
        title, legend = with_title(legends, key)
        main_items.append({
            "display_title": title,
            "legend": legend,
            "path": path,
            "orientation": orientation,
        })

    supplementary_specs = [
        ("Supplementary Figure S1", FIG_SUPP / "SuppS1_BIC_k_selection.png", "landscape", "Supplementary Figure 1. BIC-based selection of MARCS class number.", None),
        ("Supplementary Figure S5", FIG_SUPP / "SuppS4_Blasts_Mutations.png", "landscape", "Supplementary Figure 2. Bone marrow blasts and mutation patterns across MARCS classes.", None),
        ("Supplementary Figure S9", FIG_SUPP / "SuppS8_ELN2022_ELN2024_IPSSM_by_cluster.png", "portrait", "Supplementary Figure 3. MARCS classes across ELN2022, ELN2024, and IPSS-M risk strata.", None),
        ("Supplementary Figure S7", FIG_SUPP / "SuppS6_GeneBarplots_IPSSM_ELN.png", "portrait", "Supplementary Figure 4. Genetic composition across ELN and IPSS-M risk groups.", None),
        ("Supplementary Figure S8A", FIG_SUPP / "SuppS6b_GeneBarplots_ELN2024.png", "portrait", "Supplementary Figure 5. ELN2024 genetic composition in the full cohort.", None),
        ("Supplementary Figure S4", FIG_SUPP / "Supp_OS_PFS_MDS_AML_clusters.png", "landscape", "Supplementary Figure 6. Survival by disease category and MARCS class.", None),
        ("Supplementary Figure S16", FIG_SUPP / "SuppS15_OS_by_disease_type.png", "portrait", "Supplementary Figure 7. OS by disease type within MARCS class.", None),
        ("Supplementary Figure S12A", FIG_SUPP / "Supp_ELN2022_ELN2024_IPSSM_OS_by_cluster.png", "portrait", "Supplementary Figure 8. OS within ELN2022, ELN2024, and IPSS-M strata.", None),
        ("Supplementary Figure S12B", FIG_SUPP / "Supp_ELN2022_ELN2024_IPSSM_PFS_by_cluster.png", "portrait", "Supplementary Figure 9. PFS within IPSS-M strata.", None),
        ("Supplementary Figure S19", FIG_SUPP / "SuppS18_MARCS_added_value_training_validation.png", "landscape", "Supplementary Figure 10. Added prognostic value of MARCS beyond established risk scores.", None),
        ("Supplementary Figure S6", FIG_SUPP / "Supp_Borderline_OS_KM.png", "portrait", "Supplementary Figure 11. Borderline MDS/AML survival.", None),
        ("Supplementary Figure S13A", FIG_SUPP / "Supp_MDSAML_OS_by_cluster.png", "portrait", "Supplementary Figure 12. OS within ICC-defined MDS/AML categories.", None),
        ("Supplementary Figure S13B", FIG_SUPP / "Supp_MDSAML_PFS_by_cluster.png", "portrait", "Supplementary Figure 13. PFS within ICC-defined MDS/AML categories.", None),
        ("Supplementary Figure S15A", FIG_SUPP / "Supp_Treatment_OS_withinCluster_3x3.png", "portrait", "Supplementary Figure 14. Treatment effects within each MARCS class for OS.", None),
        ("Supplementary Figure S15B", FIG_SUPP / "Supp_Treatment_PFS_withinCluster_3x3.png", "portrait", "Supplementary Figure 15. Treatment effects within each MARCS class for PFS.", None),
        ("Supplementary Figure S18", FIG_SUPP / "SuppS17_Validation_OS_panel.png", "landscape", "Supplementary Figure 16. External validation of MARCS survival associations.", None),
        ("Supplementary Figure S17", FIG_SUPP / "SuppS16_OS_by_blast_quartiles.png", "portrait", "Supplementary Figure 17. OS by bone marrow blast quartile within MARCS class.", None),
    ]

    supplementary_items = []
    for key, path, orientation, title_override, suffix in supplementary_specs:
        title, legend = with_title(legends, key, title_override, suffix)
        supplementary_items.append({
            "display_title": title,
            "legend": legend,
            "path": path,
            "orientation": orientation,
        })

    supplementary_tables = [
        {
            "title": "Supplementary Table 1. Comparison of MARCS classes with the Bernard et al molecular taxonomy.",
            "path": TABLE_DIR / "Table2_molecular_taxonomy_comparison.csv",
            "orientation": "landscape",
            "font_size": 6.5,
            "note": "This table provides a conceptual mapping between MARCS and the molecular taxonomy of myelodysplastic syndromes reported by Bernard et al. The comparison is intended to clarify biological overlap, not to force one-to-one equivalence between frameworks.",
        }
    ]

    missing = [str(item["path"]) for item in main_items + supplementary_items if not item["path"].exists()]
    missing.extend(str(item["path"]) for item in supplementary_tables if not item["path"].exists())
    if missing:
        raise FileNotFoundError("\n".join(missing))

    build_docx("MARCS Main Figures", main_items, OUT_DIR / "MARCS_main_figures.docx")
    build_docx("MARCS Supplementary Figures", supplementary_items, OUT_DIR / "MARCS_supplementary_figures.docx")
    build_docx(
        "MARCS Supplementary Figures and Table",
        supplementary_items,
        OUT_DIR / "MARCS_supplementary_figures_tables.docx",
        supplementary_tables,
    )


if __name__ == "__main__":
    main()
