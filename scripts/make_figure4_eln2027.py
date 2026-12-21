"""Figure 4 with ELN2027: MARCS versus disease-specific taxonomies and versus ELN2022/ELN2027 risk categories.

Inputs (this repository):
  data/figure_inputs/Figure4_taxonomy_source.csv                  taxonomy comparisons (upper section)
  analyses/eln2027_comparison/results/E27_8_paired_differences.csv   MARCS vs ELN2022 / ELN2027 (lower section)
Levels: L2 = age + sex (blue); L4 = + marrow blasts, haemoglobin, log platelets, log WBC (orange).
Outputs: Figure4_ELN2027.pdf / .png (600 dpi) / .tiff and Figure4_ELN2027_numbers.csv in results/figure_builds/figures/main/ (submitted file: figures/main/Figure4.png).
"""
import csv, pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parents[1] / 'results' / 'figure_builds' / 'figures' / 'main'
HERE.mkdir(parents=True, exist_ok=True)
REPO = pathlib.Path(__file__).resolve().parents[1]
TAX = REPO / 'data/figure_inputs/Figure4_taxonomy_source.csv'
ELN = REPO / 'analyses/eln2027_comparison/results/E27_8_paired_differences.csv'
BLUE, ORANGE, GREY = '#0072B2', '#D55E00', '#444444'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'pdf.fonttype': 42, 'svg.fonttype': 'none'})

# ---------------- data ----------------
tax = list(csv.DictReader(open(TAX)))
def taxrow(src_row):
    out = {}
    for r in tax:
        if r['row'] != src_row: continue
        full = ('IPSS-M' in r['model_A']) or ('ELN2022' in r['model_A'])
        out[(r['metric'], 'full' if full else 'base')] = (float(r['estimate']), float(r['lo']), float(r['hi']))
    assert len(out) == 4, src_row
    return out
eln = list(csv.DictReader(open(ELN)))
def elnrow(pop, comp):
    out = {}
    for r in eln:
        if r['pop_id'] == pop and r['A'] == 'MARCS' and r['B'] == comp and r['metric'] in ('C', 'Brier'):
            out[(r['metric'], 'full' if r['level'] == 'L4' else 'base')] = (float(r['diff_corrected']), float(r['ci_lo']), float(r['ci_hi']))
    assert len(out) == 4, (pop, comp)
    return out

UPPER = [('h', 'IWG-PM taxonomy', '(16 + 2 groups)', False),
         ('r', 'MDS, IWG-PM cohort (n=2,239)', taxrow('MDS, IWG-PM cohort; n=2,239')),
         ('h', 'Tazi et al.', 'taxonomy (16 classes)', False),
         ('r', 'All AML (n=3,096)', taxrow('All ELN2022-scored AML; n=3,096')),
         ('r', 'All AML, WHO genetic entities kept (n=3,096)', taxrow('MARCS + WHO genetic labels; n=3,096')),
         ('r', 'Blast-defined AML (n=1,556)', taxrow('Blast-defined AML; n=1,556')),
         ('r', 'AML, myelodysplasia-related (n=844)', taxrow('AML, myelodysplasia-related; n=844')),
         ('h', 'Kewan et al.', 'clusters (14)', False),
         ('r', 'WHO 2022 MDS, Kewan cohort (n=1,104)', taxrow('WHO 2022 MDS; n=1,104'))]
POPS = [('E1', 'All AML (n=3,096)'), ('E2', 'Blast-defined AML (n=1,556)'), ('E3', 'AML, myelodysplasia-related (n=844)'),
        ('E5', 'Age ≥60 years (n=838)'), ('E4', 'Genetically defined AML (n=1,540)')]
LOWER = [('h', 'ELN2022', '(3 risk categories)', False)] + [('r', lab, elnrow(p, 'ELN2022')) for p, lab in POPS] + \
        [('h', 'ELN2027', '(3 risk categories)', False)] + [('r', lab, elnrow(p, 'ELN2027')) for p, lab in POPS]

# ---------------- drawing ----------------
ROW = 0.255  # inches per row
def section(fig, top, rows, title, xlimC, xticksC, xlimB, xticksB, panel_titles):
    n = len(rows); h = n * ROW + 0.15
    left_lab, wA, wB, gap = 0.012, 0.245, 0.245, 0.0
    W, H = fig.get_size_inches()
    y0 = top - h / H
    axA = fig.add_axes([0.435, y0, wA, h / H]); axB = fig.add_axes([0.435 + wA + 0.055, y0, wB, h / H])
    fig.text(left_lab, top + (0.36 if panel_titles else 0.08) / H, title, fontsize=9, fontweight='bold', va='bottom')
    if panel_titles:
        axA.set_title('A  Concordance difference', fontsize=8.5, fontweight='bold', pad=6)
        axB.set_title('B  Five-year Brier difference', fontsize=8.5, fontweight='bold', pad=6)
    for ax, metric, xl, xt in ((axA, 'C', xlimC, xticksC), (axB, 'Brier', xlimB, xticksB)):
        ax.set_xlim(*xl); ax.set_ylim(n - 0.4, -0.6)
        for x in xt: ax.axvline(x, color='#E3E3E3', lw=0.7, zorder=0)
        ax.axvline(0, color=GREY, lw=1.1, zorder=1)
        ax.set_xticks(xt); ax.set_xticklabels([('0' if x == 0 else f'{x:+.2f}'.replace('-', '−')) for x in xt])
        ax.set_yticks([]); [s.set_visible(False) for s in ax.spines.values()]
        ax.tick_params(axis='x', length=0, pad=2)
        for i, r in enumerate(rows):
            if r[0] != 'r': continue
            for k, (lvl, col) in enumerate((('base', BLUE), ('full', ORANGE))):
                est, lo, hi = r[2][(metric, lvl)]
                y = i - 0.15 + 0.3 * k
                ax.plot([lo, hi], [y, y], color=col, lw=1.6, solid_capstyle='butt', zorder=2)
                ax.plot([est], [y], 'o', color=col, ms=5, zorder=3)
    axA.set_xlabel('ΔC (MARCS − comparator)\nfavors MARCS →', fontsize=8, labelpad=3)
    axB.set_xlabel('ΔBrier (MARCS − comparator)\n← favors MARCS', fontsize=8, labelpad=3)
    # row labels
    for i, r in enumerate(rows):
        yfig = y0 + (h / H) * ((n - 0.4 - i) / (n - 0.4 + 0.6))
        if r[0] == 'h':
            t = fig.text(left_lab, yfig, r[1], fontsize=8.5, fontweight='bold', fontstyle='italic' if r[3] else 'normal', va='center')
            fig.canvas.draw(); bb = t.get_window_extent(); x2 = fig.transFigure.inverted().transform((bb.x1, 0))[0]
            fig.text(x2 + 0.008, yfig, r[2], fontsize=8.5, va='center')
        else:
            fig.text(left_lab + 0.02, yfig, r[1], fontsize=8, va='center')
    return y0

fig = plt.figure(figsize=(6.3, 8.3))  # 16 cm, two-column width
H = 8.3
y = section(fig, 1 - 0.55 / H, UPPER, 'MARCS versus disease-specific molecular taxonomies',
            (-0.03, 0.045), [-0.02, 0, 0.02, 0.04], (-0.012, 0.017), [-0.01, 0, 0.01], True)
section(fig, y - 0.95 / H, LOWER, 'MARCS versus ELN risk categories (intensively treated AML)',
        (-0.06, 0.105), [-0.05, 0, 0.05, 0.10], (-0.03, 0.015), [-0.03, -0.02, -0.01, 0, 0.01], False)
from matplotlib.lines import Line2D
h1 = Line2D([], [], color=BLUE, marker='o', lw=1.6, ms=5); h2 = Line2D([], [], color=ORANGE, marker='o', lw=1.6, ms=5)
fig.legend([h1, h2], ['Adjusted for age and sex',
                      'Further adjusted: + IPSS-M (MDS) or ELN2022 (AML) versus taxonomies;\n+ marrow blasts and blood counts versus ELN'],
           loc='lower center', ncol=1, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0), handlelength=1.8)

for ext, kw in (('pdf', {}), ('png', {'dpi': 600}), ('tiff', {'dpi': 600, 'pil_kwargs': {'compression': 'tiff_lzw'}})):
    fig.savefig(HERE / f'Figure4_ELN2027.{ext}', **kw)

with open(HERE / 'Figure4_ELN2027_numbers.csv', 'w', newline='') as f:
    w = csv.writer(f); w.writerow(['section', 'row', 'metric', 'adjustment', 'estimate', 'lo', 'hi'])
    sec = None
    for r in UPPER + LOWER:
        if r[0] == 'h': sec = r[1]; continue
        for (m, l), (e, lo, hi) in sorted(r[2].items()):
            w.writerow([sec, r[1], m, 'age+sex' if l == 'base' else 'full', f'{e:.4f}', f'{lo:.4f}', f'{hi:.4f}'])
print('done')
