#!/usr/bin/env python3
"""Build clean and red-highlighted revised manuscript DOCX for CCHTS resubmission."""
import subprocess, sys
from pathlib import Path
from docx import Document
from docx.shared import RGBColor

here = Path(__file__).parent
md = here / '01_Manuscript_EN_revised.md'
pandoc = '/home/zhiyu/miniconda3/envs/test/bin/pandoc'
subprocess.run([pandoc, md.name, '--from', 'markdown+superscript', '-o',
                '01_Manuscript_EN_revised.docx', '--standalone'], check=True, cwd=here)

# Paragraph-level red highlighting of every paragraph touched by this revision.
MARKERS = [
    'ORCID iDs: Tao Li',
    'Additional author contact details: Tao Li',    'The findings indicate that the database-derived gene sets',   # abstract Discussion
    'retained gene associations came from the three target resources above',  # T10-T11
    'stage-wise compound counts',                                   # T02 in herb inventory para
    'fRMA-normalised [12]',                                         # expression para
    'Both cohorts are fixed public datasets, so the number of patients',  # limma para + power
    'Benjamini–Hochberg correction [15]',                           # clusterProfiler para
    'retrieved from the RCSB Protein Data Bank (entries 6UNI',      # docking para
    'Supplementary Figure S1; Supplementary Tables T01',            # results para 1
    'Supplementary Tables T03–T04)',                                # GO para
    'Supplementary Tables T03, T05)',                               # KEGG para
    'Supplementary Tables T14–T17, T20)',                           # GSE60542 para
    'Supplementary Tables T23–T27, T32–T33)',                       # GSE33630 para
    'Supplementary Figure S2; Supplementary Table T06)',            # docking results para
    'redox regulation in thyroid cancer [21]',                      # discussion renumber
    'inflammatory thyrocyte models of Hashimoto',           # Cao citation removal
    'relevant to thyroid cancer biology [25, 26]',                  # Wnt/Nrf2 renumber
    'phytoconstituents with putative targets',                    # introduction polish
    'thyroid differentiation score described in the Cancer Genome Atlas',  # TCGA renumber
    'fixed by dataset availability rather than by prospective power',        # limitations addition
    'The tables are cited in the text as follows:',                 # supplementary enumeration
    'Benjamini Y, Hochberg Y. Controlling the false discovery rate',        # new ref 25
    'McCall MN, Bolstad BM, Irizarry RA. Frozen robust',            # new ref 26
    'R Core Team. R: A language and environment',                   # new ref 27
]

doc = Document(here / '01_Manuscript_EN_revised.docx')

# Force every section heading to black bold (pandoc's default heading style is coloured).
for para in doc.paragraphs:
    if para.style.name.startswith(('Heading', 'Title')):
        for run in para.runs:
            run.font.bold = True
            run.font.color.rgb = RGBColor(0, 0, 0)
doc.save(here / '01_Manuscript_EN_revised.docx')

n = 0
for para in doc.paragraphs:
    if any(m in para.text for m in MARKERS):
        for run in para.runs:
            run.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
        n += 1
doc.save(here / '02_Manuscript_EN_revised_highlighted.docx')
print(f'highlighted paragraphs: {n}')
assert n >= 21, n  # 23 markers; two pairs share a paragraph (Discussion para 56, Supplementary para 82)
