#!/usr/bin/env python3
"""Rebuild all manuscript figures as vector PDFs and assemble an editable PPTX.

Sources:
- Figure 1 / Graphical Abstract: graphviz .gv (edit-as-text vector sources)
- Figure 2 / Figure 3: rebuilt from supplementary source tables T04 / T05
- Figure 4: rebuilt from archived GSE60542 DE / coverage / enrichment CSVs
- S1: rebuilt from supplementary table T01 counts
- S2: original PyMOL-style renderings (raster; embedded in PPTX)
- S3: archived script 15_make_replication_figure.py output (PNG + PDF)
"""
import shutil, subprocess
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path('/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output')
REV = ROOT / '20261113_28_CCHTS_revision'
FS = REV / '03_figure_source_files'
PDFS = FS / 'vector_pdfs'
SRCDATA = FS / 'source_data'
for d in (PDFS, SRCDATA): d.mkdir(parents=True, exist_ok=True)

XLSX = ROOT / '20261027_26_latest_submission/05_Supplementary_Tables.xlsx'
VAL = ROOT / '20261024_25_transcriptome_validation'
LATEST = ROOT / '20261027_26_latest_submission'
COLORS = {'ZBM': '#E69F00', 'XKC': '#009E73', 'XYT': '#7A5195'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})

# ---- Figure 1 + Graphical Abstract: graphviz vector exports ----
gv1 = LATEST / '10_editable_sources/Figure_1_workflow.gv'
gva = LATEST / '10_editable_sources/Graphical_Abstract.gv'
subprocess.run(['dot', '-Tpdf', str(gv1), '-o', str(PDFS/'Figure_1_workflow.pdf')], check=True)
subprocess.run(['dot', '-Tsvg', str(gv1), '-o', str(PDFS/'Figure_1_workflow.svg')], check=True)
subprocess.run(['dot', '-Tpdf', str(gva), '-o', str(PDFS/'Graphical_Abstract.pdf')], check=True)
subprocess.run(['dot', '-Tsvg', str(gva), '-o', str(PDFS/'Graphical_Abstract.svg')], check=True)

# ---- Figure 2: GO bar panels from T04 ----
t04 = pd.read_excel(XLSX, sheet_name='T04_figure2_source')
t04.to_csv(SRCDATA/'Figure2_source_T04.csv', index=False)
fig, axes = plt.subplots(3, 1, figsize=(8.0, 9.2))
for ax, ont in zip(axes, ['BP', 'MF', 'CC']):
    sub = t04[t04.ONTOLOGY == ont]
    terms = sub.groupby('Description')['p.adjust'].min().sort_values().index.tolist()
    n_terms = len(terms)
    y = np.arange(n_terms)
    h = 0.26
    for k, grp in enumerate(['ZBM', 'XKC', 'XYT']):
        g = sub[sub.group == grp].set_index('Description')
        vals = [g.loc[t, 'ratio_numeric'] if t in g.index else 0 for t in terms]
        ax.barh(y + (1 - k) * h, vals, height=h, color=COLORS[grp], label=grp)
    ax.set_yticks(y)
    ax.set_yticklabels(terms, fontsize=8)
    ax.invert_yaxis()
    ax.set_title(ont, fontsize=11)
    ax.set_xlabel('GeneRatio')
    ax.grid(axis='x', alpha=0.25)
    if ont == 'CC':
        ax.legend(loc='lower right', fontsize=8, frameon=True)
fig.tight_layout()
fig.savefig(PDFS/'Figure_2_GO.pdf', bbox_inches='tight')
fig.savefig(REV/'01_revised_manuscript/figures/Figure_2_GO.png', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---- Figure 3: KEGG single panel from T05 ----
t05 = pd.read_excel(XLSX, sheet_name='T05_figure3_source')
t05.to_csv(SRCDATA/'Figure3_source_T05.csv', index=False)
sub = t05.copy()
rank = sub.groupby('ID')['p.adjust'].min().sort_values()
order = rank.index.tolist()
if 'hsa05216' in order:
    order.remove('hsa05216'); order.append('hsa05216')  # thyroid cancer last, as in the original
desc = sub.drop_duplicates('ID').set_index('ID')['Description']
terms = [desc[i] for i in order]
n_terms = len(terms)
y = np.arange(n_terms)
h = 0.26
fig, ax = plt.subplots(figsize=(8.6, 6.2))
for k, grp in enumerate(['ZBM', 'XKC', 'XYT']):
    g = sub[sub.group == grp].set_index('ID')
    vals = [g.loc[i, 'ratio_numeric'] if i in g.index else 0 for i in order]
    ax.barh(y + (1 - k) * h, vals, height=h, color=COLORS[grp], label=grp)
ax.set_yticks(y); ax.set_yticklabels(terms, fontsize=8)
ax.invert_yaxis()
ax.set_xlabel('GeneRatio')
ax.grid(axis='x', alpha=0.25)
ax.legend(loc='lower right', fontsize=9, frameon=True)
fig.tight_layout()
fig.savefig(PDFS/'Figure_3_KEGG.pdf', bbox_inches='tight')
fig.savefig(REV/'01_revised_manuscript/figures/Figure_3_KEGG.png', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---- Figure 4: volcano + forest, adapted from 20261025_make_figure5.py ----
de = pd.read_csv(VAL / '20261024_03_all_measured_gene_DE.csv')
cov = pd.read_csv(VAL / '20261024_05_candidate_coverage.csv')
enr = pd.read_csv(VAL / '20261024_04_candidate_set_enrichment.csv')
ci = pd.read_csv(VAL / '20261025_figure5_fisher_ci.csv')
sets_ = {r['set']: set(r['measured_genes'].split(';')) for _, r in cov.iterrows()}
for _, r in ci.iterrows():
    ref = enr[(enr['set'] == r['set']) & (enr['background'] == r['bg'])].iloc[0]
    assert abs(r['or'] - ref['odds_ratio']) < 1e-6, (r['set'], r['bg'])
fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.2), gridspec_kw={'width_ratios': [1.15, 1]})
ax = axes[0]
x = de['logFC'].to_numpy(); yv = -np.log10(de['adj.P.Val'].to_numpy()); genes = de['gene'].to_numpy()
ax.scatter(x, yv, s=2, c='#BBBBBB', alpha=0.35, linewidths=0, rasterized=True)
for s in ['XYT', 'XKC', 'ZBM']:
    m = np.isin(genes, list(sets_[s]))
    ax.scatter(x[m], yv[m], s=4, c=COLORS[s], alpha=0.75, linewidths=0,
               label=f'{s} (n={len(sets_[s])})', rasterized=True)
ax.axvline(1, ls='--', lw=0.8, c='k'); ax.axvline(-1, ls='--', lw=0.8, c='k')
ax.axhline(-np.log10(0.05), ls='--', lw=0.8, c='k')
ax.set_xlabel('log2 fold change (primary PTC vs paired normal thyroid)')
ax.set_ylabel('−log10(FDR)')
ax.legend(loc='upper left', fontsize=8, frameon=False, markerscale=2.5)
ax.set_title('A', loc='left', fontsize=13, fontweight='bold')
ax = axes[1]
rows = []
for s in ['XYT', 'XKC', 'ZBM']:
    for bg_name, bg_lab in [('all_measured', 'all measured genes'), ('disease_measured', 'disease-measured genes')]:
        r = ci[(ci['set'] == s) & (ci['bg'] == bg_name)].iloc[0]
        e = enr[(enr['set'] == s) & (enr['background'] == bg_name)].iloc[0]
        rows.append((s, bg_lab, r['or'], r['lo'], r['hi'], e['FDR_6tests']))
ys = np.arange(len(rows))[::-1]
for y0, (s, bg_lab, orv, lo, hi, padj) in zip(ys, rows):
    ax.plot([lo, hi], [y0, y0], color=COLORS[s], lw=1.4)
    ax.plot(orv, y0, 'o', color=COLORS[s], ms=5)
    ax.text(hi * 1.15, y0, f'q={padj:.2g}', va='center', fontsize=7.5)
ax.axvline(1, ls='--', lw=0.8, c='k')
ax.set_yticks(ys, [f'{s} / {b}' for s, b, *_ in rows], fontsize=8)
ax.set_xscale('log')
ax.set_xlim(0.2, 30)
ax.set_xlabel('Conditional odds ratio (exact 95% CI, log scale)')
ax.set_title('B', loc='left', fontsize=13, fontweight='bold')
fig.tight_layout()
fig.savefig(PDFS/'Figure_4_GSE60542.pdf', bbox_inches='tight')
fig.savefig(REV/'01_revised_manuscript/figures/Figure_4_GSE60542.png', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---- Supplementary Figure S1: overlap circles from T01 ----
t01 = pd.read_excel(XLSX, sheet_name='T01_target_counts')
t01.to_csv(SRCDATA/'FigureS1_source_T01.csv', index=False)
fig, axes = plt.subplots(1, 3, figsize=(12, 4.2))
for ax, (_, r) in zip(axes, t01.iterrows()):
    grp = r['group']
    c1, c2 = (0, 0), (1.05, 0)
    circ1 = plt.Circle(c1, 0.75, color='#d9dfe8', alpha=0.9)
    circ2 = plt.Circle(c2, 0.75, color=COLORS[grp], alpha=0.45)
    ax.add_patch(circ1); ax.add_patch(circ2)
    ax.text(-0.75, 0, f"{int(r['disease_only']):,}", ha='center', va='center', fontsize=13)
    ax.text(0.53, 0, f"{int(r['overlap']):,}", ha='center', va='center', fontsize=13, fontweight='bold')
    ax.text(1.8, 0, f"{int(r['ingredient_only'])}", ha='center', va='center', fontsize=13)
    ax.text(-0.75, -1.0, 'Disease only', ha='center', fontsize=11)
    ax.text(1.8, -1.0, 'Ingredient only', ha='center', fontsize=11)
    ax.set_title(grp, fontsize=15)
    ax.set_xlim(-1.6, 2.6); ax.set_ylim(-1.4, 1.0); ax.set_aspect('equal'); ax.axis('off')
fig.text(0.5, 0.02, 'Disease gene set: 12,987 genes. Circle areas are not proportional to set sizes. '
                    'XYT: formula-derived core-herb set.', ha='center', fontsize=10)
fig.tight_layout(rect=[0, 0.05, 1, 1])
fig.savefig(PDFS/'Supplementary_Figure_S1_gene_overlap.pdf', bbox_inches='tight')
fig.savefig(REV/'01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png', dpi=300, bbox_inches='tight')
plt.close(fig)

# ---- Supplementary Figure S2 (raster renderings) + S3 (script + exports) ----
shutil.copy2(LATEST / '09_figures/Supplementary_Figure_S2_docking.png',
             REV / '01_revised_manuscript/figures/Supplementary_Figure_S2_docking.png')
shutil.copy2(LATEST / '09_figures/Supplementary_Figure_S2_docking.png', PDFS / 'Supplementary_Figure_S2_docking.png')
s3_src = ROOT / '20261025_25_independent_cohort'
shutil.copy2(s3_src / '15_make_replication_figure.py', FS / 'scripts/15_make_replication_figure.py')
shutil.copy2(s3_src / '16_Supplementary_Figure_S3.pdf', PDFS / 'Supplementary_Figure_S3_GSE33630.pdf')
shutil.copy2(s3_src / '16_Supplementary_Figure_S3.png',
             REV / '01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png')
shutil.copy2(gv1, FS / 'scripts/Figure_1_workflow.gv')
shutil.copy2(gva, FS / 'scripts/Graphical_Abstract.gv')
shutil.copy2(VAL / '20261025_make_figure5.py', FS / 'scripts/20261025_make_figure5.py')
shutil.copy2(ROOT / '20261027_26_latest_submission/10_editable_sources/Graphical_Abstract.gv',
             FS / 'scripts/Graphical_Abstract.gv')
print('figure PDF/SVG/PNG rebuild complete')

# ---- Assemble editable PPTX ----
from pptx import Presentation
from pptx.util import Inches, Pt

prs = Presentation()
prs.slide_width = Inches(13.333); prs.slide_height = Inches(7.5)
blank = prs.slide_layouts[6]

FIGS = [
    ('Figure 1', LATEST / '09_figures/Figure_1_workflow.png',
     'Technical route of the study (graphviz source: Figure_1_workflow.gv; vector PDF/SVG provided).'),
    ('Figure 2', REV / '01_revised_manuscript/figures/Figure_2_GO.png',
     'Selected GO annotations (rebuilt from supplementary source table T04; editable script and vector PDF provided).'),
    ('Figure 3', REV / '01_revised_manuscript/figures/Figure_3_KEGG.png',
     'Selected KEGG pathways (rebuilt from supplementary source table T05; editable script and vector PDF provided).'),
    ('Figure 4', REV / '01_revised_manuscript/figures/Figure_4_GSE60542.png',
     'Paired PTC transcriptome analysis in GSE60542 (rebuilt from archived DE/enrichment CSVs; vector PDF provided).'),
    ('Supplementary Figure S1', REV / '01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png',
     'Gene-set overlaps (rebuilt from supplementary table T01; vector PDF provided).'),
    ('Supplementary Figure S2', LATEST / '09_figures/Supplementary_Figure_S2_docking.png',
     'Exploratory docking poses (original molecular-render images; high-resolution PNG embedded. Docking parameters in supplementary table T06).'),
    ('Supplementary Figure S3', REV / '01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png',
     'GSE33630 replication analysis (source script 15_make_replication_figure.py and vector PDF provided).'),
    ('Graphical Abstract', LATEST / '09_figures/Graphical_Abstract.png',
     'Graphical abstract (graphviz source: Graphical_Abstract.gv; vector PDF/SVG provided).'),
]
for title, img, cap in FIGS:
    slide = prs.slides.add_slide(blank)
    tb = slide.shapes.add_textbox(Inches(0.4), Inches(0.15), Inches(12.5), Inches(0.5))
    tb.text_frame.text = title
    tb.text_frame.paragraphs[0].runs[0].font.size = Pt(20)
    tb.text_frame.paragraphs[0].runs[0].font.bold = True
    from PIL import Image
    w, h = Image.open(img).size
    max_w, max_h = Inches(12.5), Inches(5.6)
    scale = min(max_w / w, max_h / h)
    pic = slide.shapes.add_picture(str(img), Inches(0.4), Inches(0.7),
                                   width=int(w * scale), height=int(h * scale))
    cb = slide.shapes.add_textbox(Inches(0.4), Inches(6.5), Inches(12.5), Inches(0.9))
    cb.text_frame.text = cap
    cb.text_frame.paragraphs[0].runs[0].font.size = Pt(11)
prs.save(FS / 'Figures_editable_sources.pptx')
print('PPTX assembled:', FS / 'Figures_editable_sources.pptx')
