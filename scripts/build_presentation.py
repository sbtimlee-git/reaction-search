"""
Generate a 10-slide visual presentation (PPTX) explaining the Reaction Condition & Result Search platform.
Generates high-DPI visual diagrams, real RDKit 2D reaction schematics, and real data charts,
then assembles them into `docs/Reaction_Search_Overview.pptx`.

Usage:
    python3 scripts/build_presentation.py
"""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib import font_manager
import numpy as np

from rdkit.Chem import AllChem
from rdkit.Chem.Draw import rdMolDraw2D

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

BASE_DIR = Path(__file__).resolve().parent.parent
DOCS_DIR = BASE_DIR / "docs"
ASSETS_DIR = DOCS_DIR / "slide_assets"
ASSETS_DIR.mkdir(parents=True, exist_ok=True)
OUTPUT_PPTX = DOCS_DIR / "Reaction_Search_Overview.pptx"

# Configure Korean font for matplotlib
_KR_FONT_PATH = "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"
if Path(_KR_FONT_PATH).exists():
    font_manager.fontManager.addfont(_KR_FONT_PATH)
    _KR_FONT_NAME = font_manager.FontProperties(fname=_KR_FONT_PATH).get_name()
    plt.rcParams["font.family"] = _KR_FONT_NAME
plt.rcParams["axes.unicode_minus"] = False

# Color Palette
NAVY = RGBColor(0x0F, 0x17, 0x2A)
SLATE_700 = RGBColor(0x33, 0x41, 0x55)
SLATE_500 = RGBColor(0x64, 0x74, 0x8B)
BG_LIGHT = RGBColor(0xF8, 0xFA, 0xFC)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
BORDER = RGBColor(0xCB, 0xD5, 0xE1)
BLUE = RGBColor(0x25, 0x63, 0xEB)
BLUE_LIGHT = RGBColor(0xEF, 0xF6, 0xFF)
TEAL = RGBColor(0x0D, 0x94, 0x88)
TEAL_LIGHT = RGBColor(0xF0, 0xFD, 0xFA)
AMBER = RGBColor(0xD9, 0x77, 0x06)
INDIGO = RGBColor(0x63, 0x66, 0xF1)
EMERALD = RGBColor(0x05, 0x96, 0x69)

FONT_KR = "Noto Sans CJK KR"


# ---------------------------------------------------------------------------
# 1. Visual Asset Generators (Matplotlib + RDKit)
# ---------------------------------------------------------------------------

def gen_architecture_diagram(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(10.5, 4.8), dpi=240)
    ax.set_xlim(0, 10.5)
    ax.set_ylim(0, 4.8)
    ax.axis("off")
    fig.patch.set_facecolor("#F8FAFC")

    def box(x, y, w, h, title, lines, fc, ec, title_c="#0F172A"):
        rect = patches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.08,rounding_size=0.14",
            facecolor=fc, edgecolor=ec, linewidth=1.8
        )
        ax.add_patch(rect)
        ax.text(x + w / 2, y + h - 0.34, title, ha="center", va="top",
                fontsize=10.5, fontweight="bold", color=title_c)
        body = "\n".join(lines)
        ax.text(x + w / 2, y + h - 0.72, body, ha="center", va="top",
                fontsize=8.4, color="#334155", linespacing=1.42)

    # Left: Frontend
    box(0.25, 0.55, 2.65, 3.7, "Frontend Web UI",
        ["• ChemSketch 2D 편집기", "  (iframe 임베드)", "• 양방향 postMessage", "  (ready/change/export/load)", "• 단일 캔버스 화살표(→)", "  자동 분리 & 검색", "• 조건별 요약 / CSV·JSON"],
        "#EFF6FF", "#2563EB", "#1D4ED8")

    # Middle: Backend
    box(3.65, 0.55, 3.2, 3.7, "FastAPI + RDKit Core",
        ["• 다중 포맷 입력 어댑터", "  (SMILES/Mol/SDF/JSON)", "• RDKit 표준화 & 염 제거", "• 4단계 계층 검색 엔진", "  Exact→Sub→Core→Sim", "• 인메모리 ReactionIndex", "  (Warm 검색 ~283 ms)"],
        "#F0FDFA", "#0D9488", "#0F766E")

    # Right Top: Local DB
    box(7.6, 2.55, 2.65, 1.7, "Local Reaction DB",
        ["• SQLite (10,248+ 반응)", "• ORD / USPTO 6종 적재", "• PostgreSQL 이관 지원"],
        "#FFFFFF", "#475569", "#0F172A")

    # Right Bottom: External Literature
    box(7.6, 0.55, 2.65, 1.65, "실시간 문헌 보완",
        ["• PubChem PUG REST", "• Europe PMC REST API", "• 초록 조건 힌트 추출"],
        "#EEF2FF", "#6366F1", "#4338CA")

    # Arrows
    arrow_kw = dict(arrowstyle="<->,head_width=0.25,head_length=0.25", lw=2.0, color="#2563EB")
    ax.annotate("", xy=(3.6, 2.4), xytext=(2.95, 2.4), arrowprops=arrow_kw)
    ax.text(3.28, 2.68, "REST API\n(JSON/SVG)", ha="center", va="bottom", fontsize=7.6, color="#1D4ED8", fontweight="bold")

    arrow_kw2 = dict(arrowstyle="<->,head_width=0.22,head_length=0.22", lw=1.8, color="#0D9488")
    ax.annotate("", xy=(7.55, 3.4), xytext=(6.9, 3.1), arrowprops=arrow_kw2)
    ax.annotate("", xy=(7.55, 1.35), xytext=(6.9, 1.7), arrowprops=dict(arrowstyle="<->,head_width=0.22,head_length=0.22", lw=1.8, color="#6366F1"))

    plt.tight_layout(pad=0.2)
    plt.savefig(out, dpi=240, facecolor=fig.get_facecolor())
    plt.close(fig)


def gen_arrow_split_diagram(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=240)
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 6.2)
    ax.axis("off")
    fig.patch.set_facecolor("#FFFFFF")

    # Canvas border
    canvas = patches.FancyBboxPatch((0.2, 0.3), 9.6, 5.6, boxstyle="round,pad=0.05,rounding_size=0.2",
                                    facecolor="#F8FAFC", edgecolor="#CBD5E1", linewidth=1.6)
    ax.add_patch(canvas)
    ax.text(0.5, 5.55, "ChemSketch 단일 캔버스 (MoleculeGraph + Annotations)", fontsize=9.2, fontweight="bold", color="#334155")

    # Divider line perpendicular to arrow midpoint M(5.0, 3.0)
    ax.plot([5.0, 5.0], [0.65, 5.2], linestyle="--", color="#94A3B8", linewidth=1.6)
    ax.text(5.0, 5.28, "중점 기준 수직 분리선 (proj = 0)", ha="center", va="bottom", fontsize=7.8, color="#64748B")

    # Left shaded zone (Reactants)
    ax.add_patch(patches.Rectangle((0.35, 0.65), 4.55, 4.5, facecolor="#ECFDF5", alpha=0.55, edgecolor="none"))
    ax.text(2.6, 0.9, "proj < 0  →  Starting Material (SM)", ha="center", fontsize=8.8, fontweight="bold", color="#047857")

    # Right shaded zone (Products)
    ax.add_patch(patches.Rectangle((5.1, 0.65), 4.55, 4.5, facecolor="#F5F3FF", alpha=0.55, edgecolor="none"))
    ax.text(7.35, 0.9, "proj ≥ 0  →  Product", ha="center", fontsize=8.8, fontweight="bold", color="#6D28D9")

    # Reactant 1 & 2 blobs
    for (cx, cy, lbl) in [(1.6, 3.7, "SM 1\n(Ar-Br)"), (2.3, 2.0, "SM 2\n(Ar'-B(OH)2)")]:
        c = patches.FancyBboxPatch((cx - 0.85, cy - 0.45), 1.7, 0.9, boxstyle="round,pad=0.05,rounding_size=0.15",
                                   facecolor="#FFFFFF", edgecolor="#059669", linewidth=1.6)
        ax.add_patch(c)
        ax.text(cx, cy, lbl, ha="center", va="center", fontsize=8.2, fontweight="bold", color="#065F46")

    # Product blob
    p = patches.FancyBboxPatch((6.6, 2.55), 2.1, 1.0, boxstyle="round,pad=0.05,rounding_size=0.15",
                               facecolor="#FFFFFF", edgecolor="#7C3AED", linewidth=1.6)
    ax.add_patch(p)
    ax.text(7.65, 3.05, "Product\n(Ar - Ar')", ha="center", va="center", fontsize=8.6, fontweight="bold", color="#5B21B6")

    # Reaction arrow
    ax.annotate("", xy=(6.2, 3.05), xytext=(3.8, 3.05),
                arrowprops=dict(arrowstyle="->,head_width=0.35,head_length=0.35", lw=2.6, color="#0F172A"))
    ax.scatter([5.0], [3.05], color="#2563EB", s=45, zorder=5)
    ax.text(5.0, 3.45, "화살표 벡터 D = (x2-x1, y2-y1)", ha="center", fontsize=7.8, color="#1D4ED8", fontweight="bold")
    ax.text(5.0, 2.55, "중점 M", ha="center", fontsize=7.6, color="#1D4ED8")

    plt.tight_layout(pad=0.15)
    plt.savefig(out, dpi=240, facecolor=fig.get_facecolor())
    plt.close(fig)


def gen_dataset_chart(out: Path) -> None:
    labels = [
        "USPTO Grants 1986\n(일반 유기 특허)",
        "Suzuki-Miyaura HTE\n(Perera, Science 2018)",
        "Buchwald-Hartwig HTE\n(Ahneman, Science 2018)",
        "AstraZeneca ELN\n(Buchwald-Hartwig)",
        "3-Component\nImidazopyridines",
        "Reizman Suzuki\nOptimization",
        "Curated Literature\nStarter",
    ][::-1]
    counts = [5000, 2000, 2000, 750, 384, 96, 18][::-1]
    colors = ["#64748B", "#0D9488", "#0284C7", "#6366F1", "#7C3AED", "#0D9488", "#2563EB"]

    fig, ax = plt.subplots(figsize=(6.8, 4.3), dpi=240)
    y = np.arange(len(labels))
    bars = ax.barh(y, counts, color=colors, height=0.62, edgecolor="none")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4, color="#1E293B")
    ax.set_xlabel("적재 반응 수 (건)", fontsize=9, fontweight="bold", color="#334155")
    ax.set_title("로컬 SQLite DB 공개 데이터셋 적재 현황 (총 10,248건)", fontsize=10.5, fontweight="bold", color="#0F172A", pad=10)
    ax.set_xlim(0, 5900)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)

    for bar, cnt in zip(bars, counts):
        ax.text(bar.get_width() + 80, bar.get_y() + bar.get_height() / 2,
                f"{cnt:,}건", va="center", ha="left", fontsize=8.5, fontweight="bold", color="#0F172A")

    fig.patch.set_facecolor("#FFFFFF")
    plt.tight_layout(pad=0.4)
    plt.savefig(out, dpi=240, facecolor="#FFFFFF")
    plt.close(fig)


def gen_grouping_chart(out: Path) -> None:
    groups = [
        "Pd2(dba)3 / RuPhos\n| Toluene (1건)",
        "BINAP, Pd(OAc)2\n| Toluene (11건)",
        "BINAP, Pd2(dba)3\n| 1,4-Dioxane (1건)",
        "DavePhos, Pd2(dba)3\n| Toluene (2건)",
        "Pd(OAc)2, XantPhos\n| 1,4-Dioxane (5건)",
    ][::-1]
    max_y = [94.0, 91.6, 74.7, 63.7, 37.7][::-1]
    avg_y = [94.0, 56.7, 74.7, 38.4, 13.1][::-1]

    fig, ax = plt.subplots(figsize=(6.6, 4.1), dpi=240)
    y = np.arange(len(groups))
    h = 0.34
    b1 = ax.barh(y + h / 2, max_y, height=h, label="최고 수율 (Max %)", color="#059669")
    b2 = ax.barh(y - h / 2, avg_y, height=h, label="평균 수율 (Avg %)", color="#93C5FD")

    ax.set_yticks(y)
    ax.set_yticklabels(groups, fontsize=8.3, color="#1E293B")
    ax.set_xlim(0, 112)
    ax.set_xlabel("보고 수율 (%)", fontsize=9, fontweight="bold", color="#334155")
    ax.set_title("조건별 그룹화 결과 예시 (Buchwald-Hartwig: 50건 → 28그룹)", fontsize=10, fontweight="bold", color="#0F172A", pad=10)
    ax.legend(loc="lower right", fontsize=8.2, frameon=True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)

    for bar in b1:
        ax.text(bar.get_width() + 1.5, bar.get_y() + bar.get_height() / 2,
                f"{bar.get_width():.1f}%", va="center", fontsize=8, fontweight="bold", color="#065F46")
    for bar in b2:
        ax.text(bar.get_width() + 1.5, bar.get_y() + bar.get_height() / 2,
                f"{bar.get_width():.1f}%", va="center", fontsize=7.6, color="#1D4ED8")

    fig.patch.set_facecolor("#FFFFFF")
    plt.tight_layout(pad=0.4)
    plt.savefig(out, dpi=240, facecolor="#FFFFFF")
    plt.close(fig)


def gen_rdkit_novel_suzuki(out: Path) -> None:
    rxn = AllChem.ReactionFromSmarts(
        "Brc1ccc2ncccc2c1.OB(O)c1cccnc1>>c1cncc(-c2ccc3ncccc3c2)c1",
        useSmiles=True,
    )
    drawer = rdMolDraw2D.MolDraw2DCairo(880, 220)
    drawer.drawOptions().clearBackground = True
    drawer.DrawReaction(rxn)
    drawer.FinishDrawing()
    out.write_bytes(drawer.GetDrawingText())


def gen_tier_funnel(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(5.8, 4.3), dpi=240)
    ax.set_xlim(0, 6)
    ax.set_ylim(0, 4.8)
    ax.axis("off")
    fig.patch.set_facecolor("#FFFFFF")

    tiers = [
        ("Tier 1: Exact Match", "InChIKey / InChIKey-14 정확 일치 (Score 1.00)", "#059669", "#ECFDF5", 5.4),
        ("Tier 2: Substructure", "RDKit 부분구조 매칭 (고유 분자 중복 제거)", "#D97706", "#FFFBEB", 4.9),
        ("Tier 2.5: Reaction Core", "12대 SMARTS 변환 분류 + Reaction Diff FP", "#0D9488", "#F0FDFA", 4.4),
        ("Tier 3: Similarity", "Morgan FP (ECFP4) C++ BulkTanimoto", "#6366F1", "#EEF2FF", 3.9),
    ]
    y_positions = [3.7, 2.6, 1.5, 0.4]
    for (title, desc, ec, fc, w), y in zip(tiers, y_positions):
        x = (6.0 - w) / 2
        box = patches.FancyBboxPatch(
            (x, y), w, 0.85, boxstyle="round,pad=0.05,rounding_size=0.14",
            facecolor=fc, edgecolor=ec, linewidth=2.0
        )
        ax.add_patch(box)
        ax.text(3.0, y + 0.56, title, ha="center", va="center", fontsize=9.8, fontweight="bold", color=ec)
        ax.text(3.0, y + 0.24, desc, ha="center", va="center", fontsize=8.0, color="#334155")

    for y_top in [3.68, 2.58, 1.48]:
        ax.annotate("", xy=(3.0, y_top - 0.22), xytext=(3.0, y_top),
                    arrowprops=dict(arrowstyle="->,head_width=0.22,head_length=0.18", lw=1.6, color="#94A3B8"))

    plt.tight_layout(pad=0.1)
    plt.savefig(out, dpi=240, facecolor="#FFFFFF")
    plt.close(fig)


# ---------------------------------------------------------------------------
# 2. PowerPoint Slide Helpers
# ---------------------------------------------------------------------------

def set_bg(slide, color: RGBColor) -> None:
    fill = slide.background.fill
    fill.solid()
    fill.fore_color.rgb = color


def add_header(slide, title: str, subtitle: str, page_num: int, total_pages: int = 10) -> None:
    set_bg(slide, BG_LIGHT)
    # Top accent bar
    bar = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(13.333), Inches(0.1))
    bar.fill.solid()
    bar.fill.fore_color.rgb = BLUE
    bar.line.fill.background()

    # Title
    tb = slide.shapes.add_textbox(Inches(0.6), Inches(0.28), Inches(11.5), Inches(0.55))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = title
    p.font.name = FONT_KR
    p.font.size = Pt(24)
    p.font.bold = True
    p.font.color.rgb = NAVY

    # Subtitle
    sb = slide.shapes.add_textbox(Inches(0.6), Inches(0.84), Inches(11.8), Inches(0.36))
    stf = sb.text_frame
    stf.word_wrap = True
    sp = stf.paragraphs[0]
    sp.text = subtitle
    sp.font.name = FONT_KR
    sp.font.size = Pt(12.5)
    sp.font.color.rgb = SLATE_500

    # Footer
    ft = slide.shapes.add_textbox(Inches(0.6), Inches(7.12), Inches(12.1), Inches(0.28))
    ftf = ft.text_frame
    fp = ftf.paragraphs[0]
    fp.text = f"Reaction Condition & Result Search  |  sbtimlee-git/reaction-search          {page_num} / {total_pages}"
    fp.alignment = PP_ALIGN.RIGHT
    fp.font.name = FONT_KR
    fp.font.size = Pt(9.5)
    fp.font.color.rgb = SLATE_500


def add_card(
    slide, left: float, top: float, width: float, height: float,
    title: str, bullets: list[str],
    accent: RGBColor = BLUE, fill_color: RGBColor = WHITE,
    title_size: int = 14, body_size: float = 11.5
) -> None:
    card = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height)
    )
    card.adjustments[0] = 0.04
    card.fill.solid()
    card.fill.fore_color.rgb = fill_color
    card.line.color.rgb = BORDER
    card.line.width = Pt(1.0)

    # Top accent stripe inside card
    stripe = slide.shapes.add_shape(
        MSO_SHAPE.RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(0.07)
    )
    stripe.fill.solid()
    stripe.fill.fore_color.rgb = accent
    stripe.line.fill.background()

    tb = slide.shapes.add_textbox(Inches(left + 0.2), Inches(top + 0.16), Inches(width - 0.4), Inches(height - 0.25))
    tf = tb.text_frame
    tf.word_wrap = True

    p0 = tf.paragraphs[0]
    p0.text = title
    p0.font.name = FONT_KR
    p0.font.size = Pt(title_size)
    p0.font.bold = True
    p0.font.color.rgb = accent
    p0.space_after = Pt(6)

    for b in bullets:
        p = tf.add_paragraph()
        p.text = f"•  {b}"
        p.font.name = FONT_KR
        p.font.size = Pt(body_size)
        p.font.color.rgb = SLATE_700
        p.space_after = Pt(4.5)


def add_kpi_box(slide, left: float, top: float, width: float, height: float, value: str, label: str, color: RGBColor) -> None:
    box = slide.shapes.add_shape(
        MSO_SHAPE.ROUNDED_RECTANGLE, Inches(left), Inches(top), Inches(width), Inches(height)
    )
    box.adjustments[0] = 0.08
    box.fill.solid()
    box.fill.fore_color.rgb = WHITE
    box.line.color.rgb = color
    box.line.width = Pt(1.6)

    tb = slide.shapes.add_textbox(Inches(left + 0.1), Inches(top + 0.12), Inches(width - 0.2), Inches(height - 0.2))
    tf = tb.text_frame
    tf.word_wrap = True
    p1 = tf.paragraphs[0]
    p1.text = value
    p1.alignment = PP_ALIGN.CENTER
    p1.font.name = FONT_KR
    p1.font.size = Pt(22)
    p1.font.bold = True
    p1.font.color.rgb = color

    p2 = tf.add_paragraph()
    p2.text = label
    p2.alignment = PP_ALIGN.CENTER
    p2.font.name = FONT_KR
    p2.font.size = Pt(10.5)
    p2.font.color.rgb = SLATE_500


# ---------------------------------------------------------------------------
# 3. Assemble 10-Slide Deck
# ---------------------------------------------------------------------------

def build_pptx() -> None:
    # Step 1: Generate all visual assets
    arch_png = ASSETS_DIR / "arch_diagram.png"
    arrow_png = ASSETS_DIR / "arrow_split_diagram.png"
    dataset_png = ASSETS_DIR / "dataset_chart.png"
    grouping_png = ASSETS_DIR / "grouping_chart.png"
    suzuki_png = ASSETS_DIR / "novel_suzuki_rxn.png"
    funnel_png = ASSETS_DIR / "tier_funnel.png"

    gen_architecture_diagram(arch_png)
    gen_arrow_split_diagram(arrow_png)
    gen_dataset_chart(dataset_png)
    gen_grouping_chart(grouping_png)
    gen_rdkit_novel_suzuki(suzuki_png)
    gen_tier_funnel(funnel_png)

    prs = Presentation()
    prs.slide_width = Inches(13.333)
    prs.slide_height = Inches(7.5)
    blank = prs.slide_layouts[6]

    # --- SLIDE 1: Title Slide ---
    s1 = prs.slides.add_slide(blank)
    set_bg(s1, NAVY)
    # Decorative right accent bar
    acc = s1.shapes.add_shape(MSO_SHAPE.RECTANGLE, Inches(0), Inches(0), Inches(0.28), Inches(7.5))
    acc.fill.solid()
    acc.fill.fore_color.rgb = TEAL
    acc.line.fill.background()

    tb = s1.shapes.add_textbox(Inches(0.95), Inches(1.55), Inches(11.4), Inches(2.2))
    tf = tb.text_frame
    tf.word_wrap = True
    p = tf.paragraphs[0]
    p.text = "Reaction Condition & Result Search"
    p.font.name = FONT_KR
    p.font.size = Pt(42)
    p.font.bold = True
    p.font.color.rgb = WHITE

    p2 = tf.add_paragraph()
    p2.text = "Starting Material · Product 기반 유기반응 조건 및 결과 검색 웹 플랫폼"
    p2.font.name = FONT_KR
    p2.font.size = Pt(20)
    p2.font.color.rgb = RGBColor(0x99, 0xF6, 0xE4)
    p2.space_before = Pt(14)

    p3 = tf.add_paragraph()
    p3.text = "ChemSketch 2D 편집기 연동  ·  ORD / USPTO 10,248건 공개 DB  ·  4단계 계층 검색  ·  실시간 문헌 보완"
    p3.font.name = FONT_KR
    p3.font.size = Pt(13.5)
    p3.font.color.rgb = RGBColor(0xCB, 0xD5, 0xE1)
    p3.space_before = Pt(22)

    # Bottom KPI badges on title slide
    kpis = [
        ("10,248+", "공개 ORD/USPTO 반응"),
        ("4-Tier", "Exact→Sub→Core→Sim"),
        ("~283 ms", "1만 건 Warm 검색 속도"),
        ("10 / 10", "자동화 API 테스트 통과"),
    ]
    for i, (val, lbl) in enumerate(kpis):
        x = 0.95 + i * 2.9
        card = s1.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(x), Inches(4.85), Inches(2.65), Inches(1.2))
        card.adjustments[0] = 0.1
        card.fill.solid()
        card.fill.fore_color.rgb = RGBColor(0x1E, 0x29, 0x3B)
        card.line.color.rgb = TEAL
        card.line.width = Pt(1.2)
        ktb = s1.shapes.add_textbox(Inches(x + 0.1), Inches(4.98), Inches(2.45), Inches(0.95))
        ktf = ktb.text_frame
        kp1 = ktf.paragraphs[0]
        kp1.text = val
        kp1.alignment = PP_ALIGN.CENTER
        kp1.font.name = FONT_KR
        kp1.font.size = Pt(22)
        kp1.font.bold = True
        kp1.font.color.rgb = WHITE
        kp2 = ktf.add_paragraph()
        kp2.text = lbl
        kp2.alignment = PP_ALIGN.CENTER
        kp2.font.name = FONT_KR
        kp2.font.size = Pt(10.5)
        kp2.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)

    ft1 = s1.shapes.add_textbox(Inches(0.95), Inches(6.65), Inches(11.4), Inches(0.4))
    fp1 = ft1.text_frame.paragraphs[0]
    fp1.text = "GitHub: https://github.com/sbtimlee-git/reaction-search   |   Editor: sbtimlee-git/chemsketch"
    fp1.font.name = FONT_KR
    fp1.font.size = Pt(11)
    fp1.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)

    # --- SLIDE 2: Problem & Solution ---
    s2 = prs.slides.add_slide(blank)
    add_header(s2, "1. 개발 배경 및 핵심 목표", "유기합성 조건 탐색의 병목을 해결하고, 자체 구조 편집기(ChemSketch)와 공개 데이터를 결합", 2)

    add_card(s2, 0.6, 1.45, 5.85, 5.3, "기존 반응 조건 검색의 한계", [
        "상용 DB(Reaxys, SciFinder)의 높은 라이선스 비용과 접근 제약",
        "SMILES 표기 방식·염(Salt)·입체화학 차이로 인한 단순 문자열 검색 실패",
        "DB에 없는 신규 의약화학 골격(Heterocycle 등)을 그리면 조건을 찾기 어려움",
        "수십~수백 건의 특허/HTE 결과가 나열되어 최적 촉매·용매 조합 비교가 번거로움",
        "구조 그리기 도구와 검색 엔진이 분리되어 반복 복사·붙여넣기 발생",
    ], accent=AMBER, fill_color=WHITE)

    add_card(s2, 6.85, 1.45, 5.88, 5.3, "본 프로젝트의 해결 전략", [
        "공개 반응 DB(ORD / USPTO) 10,248+건을 로컬 SQLite에 고속 색인",
        "RDKit 자동 표준화(염 제거, Canonical SMILES, InChIKey-14) 및 4종 입력 포맷 지원",
        "4단계 계층 검색: Exact → Substructure → Reaction Core(변환 중심) → Similarity",
        "동일 촉매·용매 조합을 자동 그룹화해 보고 건수·최고/평균 수율·온도를 한눈에 비교",
        "자체 제작 ChemSketch 2D 편집기 직접 임베드 + 단일 캔버스 화살표(→) 자동 분리",
    ], accent=TEAL, fill_color=WHITE)

    # --- SLIDE 3: System Architecture ---
    s3 = prs.slides.add_slide(blank)
    add_header(s3, "2. 전체 시스템 아키텍처", "프론트엔드(ChemSketch + 웹 UI), FastAPI + RDKit 검색 엔진, 로컬 DB 및 실시간 문헌 API의 느슨한 결합", 3)
    s3.shapes.add_picture(str(arch_png), Inches(0.6), Inches(1.4), width=Inches(12.1))

    add_card(s3, 0.6, 6.08, 12.1, 0.92, "기술 스택 요약", [
        "Backend: Python 3.12, FastAPI, RDKit, ord-schema, PyArrow, SQLite(WAL) / PostgreSQL   |   Frontend: ChemSketch (React+Vite), Vanilla HTML/JS, SVG Rendering",
    ], accent=BLUE, fill_color=BLUE_LIGHT, title_size=11.5, body_size=10.5)

    # --- SLIDE 4: Feature 1 — Input Normalization ---
    s4 = prs.slides.add_slide(blank)
    add_header(s4, "3. 핵심 기능 ① — 다중 입력 포맷 어댑터 & RDKit 표준화", "ChemSketch 및 외부 도구에서 내보내는 4종 포맷을 자동 감지해 일관된 화학 식별자로 변환", 4)

    add_card(s4, 0.6, 1.45, 3.85, 5.35, "지원 입력 포맷 (format='auto')", [
        "SMILES (단일·다중 라인 및 혼합물)",
        "Molfile V2000 / V3000 (2D 좌표·Wedge/Dash 입체 보존)",
        "SDF (다중 레코드 일괄 파싱)",
        "자체 Graph JSON & ChemSketch ExportPayload ({molfile, smiles, atoms/bonds})",
        "POST /api/v1/normalize로 실시간 유효성 검증 및 2D SVG 미리보기 제공",
    ], accent=BLUE)

    add_card(s4, 4.72, 1.45, 3.88, 5.35, "RDKit 전처리 & 표준화 파이프라인", [
        "Cleanup → LargestFragmentChooser → Uncharger 순차 적용",
        "단순 무기염·카운터이온(Na+, K+, Cl-, Br-) 자동 제거",
        "다중 유기 반응물 스마트 분리(_split_multi_organic_fragments): 한 캔버스에 2개 이상 유기물을 그리면 개별 반응물로 자동 분리",
        "원자 매핑 번호(Atom Map) 초기화로 특허 데이터와 정확한 매칭 보장",
    ], accent=TEAL)

    add_card(s4, 8.88, 1.45, 3.85, 5.35, "생성되는 표준 화학 식별자", [
        "Canonical SMILES (입체 포함 / 제외)",
        "InChIKey (27자리 정확 일치용)",
        "InChIKey-14 (입체화학 무시 검색용)",
        "분자식(Formula) & 분자량(MW)",
        "Morgan Fingerprint (ECFP4, radius=2, 2048-bit) 바이너리 직렬화 저장",
    ], accent=INDIGO)

    # --- SLIDE 5: Feature 2 — ChemSketch Integration & Arrow Split ---
    s5 = prs.slides.add_slide(blank)
    add_header(s5, "4. 핵심 기능 ② — ChemSketch 양방향 연동 & 화살표(→) 자동 분리", "자체 제작 2D 편집기(sbtimlee-git/chemsketch)를 임베드하고 단일 캔버스 반응식을 자동 해석", 5)

    s5.shapes.add_picture(str(arrow_png), Inches(0.6), Inches(1.45), width=Inches(6.45))

    add_card(s5, 7.25, 1.45, 5.48, 2.55, "양방향 postMessage 브릿지", [
        "chemsketch:ready / change — 캔버스 드로잉 실시간 동기화 (분자식·MW·SMILES 표시)",
        "chemsketch:export — 적용 버튼 클릭 시 SM/Product 트레이로 즉시 전달",
        "chemsketch:load — 트레이의 분자 카드 '편집' 클릭 시 편집기로 다시 불러오기",
    ], accent=BLUE, body_size=10.8)

    add_card(s5, 7.25, 4.18, 5.48, 2.65, "단일 캔버스 화살표(→) 자동 분리 원리", [
        "POST /api/v1/parse-reaction-canvas 엔드포인트 제공",
        "화살표 중점 M과 방향 벡터 D에 대한 각 분자 중심점의 내적(dot product) 계산",
        "좌→우, 우→좌, 상→하, 대각선 화살표 모두 꼬리(SM) / 머리(Product) 정확 분리",
        "Superatom 확장 및 2D Wedge/Dash 입체화학 보존 (Molfile 좌표계 동기화)",
    ], accent=TEAL, body_size=10.8)

    # --- SLIDE 6: Feature 3 — 4-Tier Search Engine & Reaction Core ---
    s6 = prs.slides.add_slide(blank)
    add_header(s6, "5. 핵심 기능 ③ — 4단계 계층 검색 & Reaction Core 매칭", "정확 일치부터 신규 골격의 작용기 변환 패턴(Reaction Core)까지 누락 없이 조건 탐색", 6)

    s6.shapes.add_picture(str(funnel_png), Inches(0.6), Inches(1.45), width=Inches(5.6))

    add_card(s6, 6.45, 1.45, 6.28, 2.75, "신규 헤테로고리 골격 실전 검증 (Reaction Core)", [
        "DB에 없는 신규 기질(6-Bromoquinoline + Pyridin-3-ylboronic acid) 입력",
        "SMARTS 12대 변환 규칙으로 'Suzuki-Miyaura Cross-Coupling' 자동 감지",
        "RDKit CreateDifferenceFingerprintForReaction으로 반응 중심 유사도 점수화",
        "10,248건 DB에서 283.5 ms 만에 최적 Suzuki 조건 30건(최고 수율 97.9%) 추천",
    ], accent=TEAL, body_size=10.8)

    # Real RDKit 2D image of the novel Suzuki reaction
    rxn_frame = s6.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(6.45), Inches(4.4), Inches(6.28), Inches(2.4))
    rxn_frame.adjustments[0] = 0.04
    rxn_frame.fill.solid()
    rxn_frame.fill.fore_color.rgb = WHITE
    rxn_frame.line.color.rgb = BORDER
    rxn_title = s6.shapes.add_textbox(Inches(6.6), Inches(4.48), Inches(5.9), Inches(0.32))
    rp = rxn_title.text_frame.paragraphs[0]
    rp.text = "RDKit 실시간 렌더링 예시 — 신규 골격 Suzuki-Miyaura 자동 감지"
    rp.font.name = FONT_KR
    rp.font.size = Pt(10.5)
    rp.font.bold = True
    rp.font.color.rgb = NAVY
    s6.shapes.add_picture(str(suzuki_png), Inches(6.58), Inches(4.85), width=Inches(6.0))

    # --- SLIDE 7: Feature 4 — Public Database & Performance ---
    s7 = prs.slides.add_slide(blank)
    add_header(s7, "6. 핵심 기능 ④ — 공개 반응 DB 구축 및 검색 고속화", "Open Reaction Database(ORD) Parquet 포맷 자동 ETL과 인메모리 중복 제거 인덱스", 7)

    s7.shapes.add_picture(str(dataset_png), Inches(0.55), Inches(1.45), width=Inches(7.0))

    add_kpi_box(s7, 7.8, 1.45, 2.35, 1.15, "10,248", "적재 완료 반응 수", BLUE)
    add_kpi_box(s7, 10.35, 1.45, 2.38, 1.15, "37,831", "표준화 참여 분자 수", TEAL)

    add_card(s7, 7.8, 2.8, 4.93, 4.0, "고속 검색 & 대용량 확장 설계", [
        "고유 분자 중복 제거 캐시(ReactionIndex): C++ BulkTanimotoSimilarity로 1만 건 Warm 검색 ~283 ms",
        "ETL 표준화 캐시로 1만 건 Parquet 파싱·적재를 1분 이내 완료",
        "DB 변경 시 파일 mtime/size 감지로 인메모리 인덱스 자동 갱신",
        "--discover N 옵션으로 추가 ORD/USPTO 샤드 자동 탐색 배치 적재",
        "10만 건 이상 확장용 PostgreSQL JSONB/GIN 스키마 및 이관 스크립트 완비",
    ], accent=NAVY, body_size=10.5)

    # --- SLIDE 8: Feature 5 — Condition Grouping & Export ---
    s8 = prs.slides.add_slide(blank)
    add_header(s8, "7. 핵심 기능 ⑤ — 조건별 그룹화 요약 & 실무 내보내기", "수십 건의 개별 결과를 촉매·용매 조합별로 압축 요약해 최적 실험 조건을 빠르게 선정", 8)

    s8.shapes.add_picture(str(grouping_png), Inches(0.55), Inches(1.45), width=Inches(6.85))

    add_card(s8, 7.65, 1.45, 5.08, 2.65, "조건 그룹화 & 화학명 정규화", [
        "그룹화 모드: 촉매+용매(기본) / 촉매 기준 / 용매 기준 / 해제",
        "그룹별 보고 건수, 최고·평균·최저 수율, 평균 온도·시간 자동 집계",
        "ORD 원시 SMILES(예: CC1=CC=CC=C1, C1COCCO1)를 Toluene, 1,4-Dioxane, Pd(OAc)2, BINAP 등 실무 명칭으로 자동 정규화",
    ], accent=EMERALD, body_size=10.8)

    add_card(s8, 7.65, 4.3, 5.08, 2.5, "필터링 & 연구실 데이터 내보내기", [
        "다중 필터: 최소 수율(%), 최대 온도(°C), 용매, 촉매, 데이터셋",
        "결과 상단 '감지된 반응 유형 + 1순위 추천 조건' 배너 표시",
        "Excel/ELN 호환 CSV (UTF-8 BOM) 및 구조화된 JSON 원클릭 다운로드",
        "그룹 카드 내 개별 반응 펼치기 테이블 + DOI / 특허 원문 링크",
    ], accent=BLUE, body_size=10.8)

    # --- SLIDE 9: Feature 6 — Literature Fallback ---
    s9 = prs.slides.add_slide(blank)
    add_header(s9, "8. 핵심 기능 ⑥ — 실시간 문헌 보완 검색 (Europe PMC + PubChem)", "로컬 DB에 결과가 적거나 최신 논문을 함께 확인하고 싶을 때 원클릭 실시간 문헌 탐색", 9)

    steps = [
        ("STEP 1", "PubChem 이름 해석", "입력 SMILES를 PubChem PUG REST로 전송해 IUPAC/관용명 자동 조회", BLUE),
        ("STEP 2", "스마트 쿼리 조합", "감지된 반응 유형 + 화합물명으로 Europe PMC 검색 (0건 시 자동 쿼리 완화)", TEAL),
        ("STEP 3", "조건 힌트 자동 추출", "논문 초록에서 수율(%), 온도(°C), 시간(h), 촉매·용매 키워드 정규식 추출", INDIGO),
        ("STEP 4", "원문 링크 & UI 표시", "저자·저널·연도·초록 스니펫·조건 배지 및 DOI / Europe PMC 원문 바로가기", EMERALD),
    ]
    for i, (num, title, desc, col) in enumerate(steps):
        x = 0.6 + i * 3.08
        add_card(s9, x, 1.55, 2.88, 2.75, f"{num}. {title}", [desc], accent=col, body_size=11)

    add_card(s9, 0.6, 4.65, 12.13, 2.15, "API 및 UI 연동 예시", [
        "전용 엔드포인트: POST /api/v1/literature-search  (또는 /api/v1/search 요청 시 include_literature: true 옵션)",
        "초록 추출 예시: '...using Pd(OAc)2 and XPhos in toluene at 90 °C for 6 h afforded the biaryl in 94% yield.'",
        "  → 자동 추출 배지: [Yield: up to 94%]  [Temp: 90 °C]  [Time: 6 h]  [Catalyst/Reagent: Pd(OAc)2, XPhos]  [Solvent: toluene]",
    ], accent=NAVY, fill_color=BLUE_LIGHT, body_size=11)

    # --- SLIDE 10: Ubuntu Deployment & Roadmap ---
    s10 = prs.slides.add_slide(blank)
    add_header(s10, "9. Ubuntu 실행 가이드 & 향후 발전 로드맵", "각자 Ubuntu 환경에 손쉽게 설치·실행 가능하며, 추후 팀 공유 서버·ELN 확장까지 준비 완료", 10)

    add_card(s10, 0.6, 1.45, 5.85, 3.25, "Ubuntu 원클릭 설치 및 실행", [
        "Python 네이티브 실행: git clone 후 ./scripts/run_ubuntu.sh 한 줄로 가상환경·패키지·1만 건 ORD DB·웹 서버 자동 실행",
        "Docker 실행: docker compose up --build -d (환경 오염 없이 8000번 포트 기동)",
        "접속 주소: 본인 PC http://localhost:8000  |  공유 시 http://<Ubuntu-IP>:8000",
        "자동화 검증: pytest 10/10 통과 (다중 포맷, 화살표 분리, Reaction Core, 문헌 검색)",
    ], accent=BLUE, body_size=10.8)

    add_card(s10, 6.85, 1.45, 5.88, 3.25, "향후 고도화 로드맵 (Phase 4)", [
        "내 실험 데이터(ELN) 등록 & 즐겨찾기: 연구실 자체 실험 결과를 CSV/UI로 축적·통합 검색",
        "용매 친환경/안전 등급(Green Solvent Guide) 배지 & 상온/무금속 원클릭 필터",
        "다단계 합성 탐색(Multi-step Chaining): 검색된 생성물을 다음 반응 SM으로 연결",
        "팀 공유 서버 / 클라우드 Ubuntu + PostgreSQL 전환 (10만~200만 건 확장)",
    ], accent=TEAL, body_size=10.8)

    # Bottom summary banner
    banner = s10.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, Inches(0.6), Inches(5.05), Inches(12.13), Inches(1.7))
    banner.adjustments[0] = 0.08
    banner.fill.solid()
    banner.fill.fore_color.rgb = NAVY
    banner.line.fill.background()
    btb = s10.shapes.add_textbox(Inches(0.9), Inches(5.22), Inches(11.5), Inches(1.35))
    btf = btb.text_frame
    btf.word_wrap = True
    bp1 = btf.paragraphs[0]
    bp1.text = "지금 바로 사용해 보세요"
    bp1.font.name = FONT_KR
    bp1.font.size = Pt(16)
    bp1.font.bold = True
    bp1.font.color.rgb = RGBColor(0x99, 0xF6, 0xE4)
    bp2 = btf.add_paragraph()
    bp2.text = "git clone https://github.com/sbtimlee-git/reaction-search.git && cd reaction-search && ./scripts/run_ubuntu.sh"
    bp2.font.name = "DejaVu Sans Mono"
    bp2.font.size = Pt(12.5)
    bp2.font.color.rgb = WHITE
    bp2.space_before = Pt(10)
    bp3 = btf.add_paragraph()
    bp3.text = "Repository: https://github.com/sbtimlee-git/reaction-search   |   Structure Editor: https://github.com/sbtimlee-git/chemsketch"
    bp3.font.name = FONT_KR
    bp3.font.size = Pt(10.5)
    bp3.font.color.rgb = RGBColor(0x94, 0xA3, 0xB8)
    bp3.space_before = Pt(8)

    prs.save(str(OUTPUT_PPTX))
    print(f"Presentation saved to: {OUTPUT_PPTX}")


if __name__ == "__main__":
    build_pptx()
