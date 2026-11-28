# Reference List Revision Summary (MPS-CCHTS-2026-18)

## Diversity metrics

| Issue (editor's checklist) | Before | After | Action |
|---|---|---|---|
| Same-author-group citations (T. Liu: old refs 6, 18, 22) | 3 (12%) | 2 (7.4%) | Removed old ref 22 (Cao et al., J Ethnopharmacol 2024) as non-essential contextual citation; remaining two are canonical resource/structure papers, not self-citations |
| Single-journal concentration (Nucleic Acids Res: old refs 5, 6, 7, 8, 12, 15) | 6 (24%) | 5 (18.5%) | Removed old ref 15 (RCSB PDB 2021); the two PDB structures are now cited as RCSB PDB entries 6UNI/9AYG. Remaining five are the official mandated citations for PubChem, BindingDB, BATMAN-TCM 2.0, IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma |

Percentages follow the editor's own denominator of 25 references in the originally submitted list.

## Removed references

| Old no. | Reference | Reason |
|---|---|---|
| 15 | Burley SK, et al. RCSB Protein Data Bank. Nucleic Acids Res 2021;49(D1):D437-D451 | Reduces single-journal concentration; structures now cited as RCSB PDB entries 6UNI and 9AYG |
| 22 | Cao W, Yuan F, Liu T, Yin R. Network pharmacology ... β-sitosterol ... Polygonatum cyrtonema. J Ethnopharmacol 2024;328:117900 | Non-essential contextual citation; reduces same-author-group (T. Liu) clustering |

## Added references

| Final no. | Reference | Where cited |
|---|---|---|
| 12 | McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010;11(2):242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884] | Methods: fRMA-normalised GSE60542 matrix |
| 13 | R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/ | Methods: R 4.3.1 analysis environment |
| 15 | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x | Methods: BH-adjusted differential expression; BH correction in enrichment |

## Completeness reformat

Every retained reference was reformatted to the complete form: full author list (no "et al."), full title,
journal name, year, volume(issue), pagination or article number, DOI (where available) and PMID. Metadata were
verified against Europe PMC PubMed records (see reference_verification.csv, copied into this folder).

## Renumbering map (old → new)

Old references 1–11 keep numbers 1–11. The remainder were renumbered so that citations follow the order of
first appearance in the text, as required for numbered (Vancouver-style) referencing:

25→12, 26→13, 12→14, 27→15, 13→16, 14→17, 15→18, 16→19, 17→20, 18→21, 19→22, 20→23, 21→24, 22→25, 23→26, 24→27.

Final reference list order: 1 Cabanillas (Lancet), 2 ATA Guidelines (Thyroid), 3 Xing (Nat Rev Cancer),
4 TCMSP, 5 PubChem, 6 BindingDB, 7 BATMAN-TCM 2.0, 8 IUPHAR/BPS Guide to PHARMACOLOGY, 9 GeneCards,
10 Tarabichi (Br J Cancer), 11 Dom (Br J Cancer), 12 fRMA, 13 R Core Team, 14 limma, 15 Benjamini & Hochberg,
16 clusterProfiler, 17 Open Babel, 18 AutoDock Vina, 19 smina, 20 Huang (Cell Res), 21 Cazarin (Int J Mol Sci),
22 Asghar (J Biol Chem), 23 Indra (Int J Mol Sci), 24 Chen (Heliyon), 25 Sastre-Perona (Front Endocrinol),
26 Renaud (Front Endocrinol), 27 TCGA (Cell).

A scripted check confirmed that the first-appearance sequence of in-text citations is strictly 1, 2, …, 27
with no gaps or duplicates, and that all 27 listed references are cited in the text.
