# Codex 评审意见（2026-11-13 19:20:27）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-71b1-97f8-cf0cfb8a63c7
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 编辑部初审意见(MPS-CCHTS-2026-18)的逐条回复信，本轮为Codex第三次终审。请对照上级目录../01_revised_manuscript/01_Manuscript_EN_revised.md核查：①回复信中每一项承诺是否已在修订稿中真实落实（摘要Discussion段、T01-T39全部正文引用、post hoc功效说明、ORCID行、全部作者邮箱、文献删减与新增、完整文献格式）；②引用百分比数字(12%→7.4%, 24%→18.5%)与27篇总数是否自洽；③回复信措辞是否专业、有无对编辑部过度承诺或表述失实之处（特别是CV与ORCID部分——CV在../04_author_documents/Authors_CV_and_degrees.docx，由脚本10_build_author_docs.py生成）；④有无遗漏编辑部原始要求未回应。请给出逐条问题清单和三档判定。
codex
我会逐条核对回复信、修订稿、编辑部原始意见及可见附件，重点核实承诺是否落实、数字是否一致，以及作者资料和参考文献的实际状态。
exec
/bin/bash -lc 'ls -la && rg --files .. | head -160' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1952ms:
total 32
drwxrwxr-x 6 zhiyu zhiyu  4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu  4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 14225 Nov 13 09:14 Response_letter_MPS-CCHTS-2026-18.docx
-rw-rw-r-- 1 zhiyu zhiyu  6677 Nov 13 09:13 Response_letter_MPS-CCHTS-2026-18.md
../01_revised_manuscript/10_build_manuscript.py
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx
../01_revised_manuscript/01_Manuscript_EN_revised.docx
../01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png
../01_revised_manuscript/figures/Figure_1_workflow.png
../01_revised_manuscript/figures/Figure_2_GO.png
../01_revised_manuscript/figures/Figure_4_GSE60542.png
../01_revised_manuscript/figures/Figure_3_KEGG.png
../01_revised_manuscript/figures/Graphical_Abstract.png
../01_revised_manuscript/figures/Supplementary_Figure_S2_docking.png
../01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png
../01_revised_manuscript/01_Manuscript_EN_revised.md
../05_reference_revision/reference_revision_summary.md
../00_README.txt
../00_script/GSE33630_04_metadata.py
../00_script/audit_20261024_recheck.py
../00_script/audit_20261027_final.py
../00_script/GSE33630_15_make_replication_figure.py
../00_script/GSE33630_07_download_verified.py
../00_script/GSE60542_28_reviewer_check.py
../00_script/audit_20261023_recheck.py
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_01_run_analysis.R
../00_script/GSE60542_25_make_figure5.py
../00_script/GSE33630_01_download.py
../00_script/README.md
../00_script/revision_20_rebuild_figures.py
../00_script/audit_20261024_statistical_audit.py
../00_script/GSE33630_09_run_paired_analysis.R
../00_script/GSE60542_16_download_chunks.py
../00_script/GSE60542_17_resume_missing.py
../00_script/GSE60542_18_finalize_download.py
../04_author_documents/10_build_author_docs.py
../04_author_documents/Authors_CV_and_degrees.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../06_resubmitted_unchanged_files/06_Supplementary_Figures.docx
../06_resubmitted_unchanged_files/05_Supplementary_Tables.xlsx
../03_figure_source_files/vector_pdfs/Graphical_Abstract.pdf
../03_figure_source_files/vector_pdfs/Figure_2_GO.pdf
../03_figure_source_files/vector_pdfs/Figure_4_GSE60542.pdf
../03_figure_source_files/vector_pdfs/Figure_3_KEGG.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S3_GSE33630.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S2_docking.png
../03_figure_source_files/vector_pdfs/Graphical_Abstract.svg
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S1_gene_overlap.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.svg
../03_figure_source_files/Figures_editable_sources.pptx
../03_figure_source_files/scripts/15_make_replication_figure.py
../03_figure_source_files/scripts/20_rebuild_figures.py
../03_figure_source_files/scripts/20261025_make_figure5.py
../03_figure_source_files/scripts/Figure_1_workflow.gv
../03_figure_source_files/scripts/Graphical_Abstract.gv
../03_figure_source_files/source_data/Figure2_source_T04.csv
../03_figure_source_files/source_data/FigureS1_source_T01.csv
../03_figure_source_files/source_data/Figure3_source_T05.csv

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md && cat ../05_reference_revision/reference_revision_summary.md && cat ../00_README.txt' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 2060ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title:** Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included. We have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed), and at the observed odds ratios (1.59–3.05) the eight candidate-set tests each had a post hoc power above 99% at α = 0.05 (two-proportion z approximation). The included cohort sizes are therefore statistically sufficient for these enrichment tests; we additionally note in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested:

- **Same-author-group (T. Liu) citations, previously 3 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 (7.4%). The two remaining papers are the canonical, database-mandated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors). Neither is a self-citation by the author group of this manuscript.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 (24%):** reduced to 5 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citable versions required by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); they are the mandatory citations for the databases and software used and cannot be replaced with equivalent citations in other journals. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023).
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation.

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Reference List Revision Summary (MPS-CCHTS-2026-18)

## Diversity metrics

| Issue (editor's checklist) | Before | After | Action |
|---|---|---|---|
| Same-author-group citations (T. Liu: old refs 6, 18, 22) | 3 (12%) | 2 (7.4%) | Removed old ref 22 (Cao et al., J Ethnopharmacol 2024) as non-essential contextual citation; remaining two are canonical resource/structure papers, not self-citations |
| Single-journal concentration (Nucleic Acids Res: old refs 5, 6, 7, 8, 12, 15) | 6 (24%) | 5 (18.5%) | Removed old ref 15 (RCSB PDB 2021); the two PDB structures are now cited as RCSB PDB entries 6UNI/9AYG. Remaining five are the official mandated citations for PubChem, BindingDB, BATMAN-TCM 2.0, IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma |

## Removed references

| Old no. | Reference | Reason |
|---|---|---|
| 15 | Burley SK, et al. RCSB Protein Data Bank. Nucleic Acids Res 2021;49(D1):D437-D451 | Reduces single-journal concentration; structures now cited as RCSB PDB entries 6UNI and 9AYG |
| 22 | Cao W, Yuan F, Liu T, Yin R. Network pharmacology ... β-sitosterol ... Polygonatum cyrtonema. J Ethnopharmacol 2024;328:117900 | Non-essential contextual citation; reduces same-author-group (T. Liu) clustering |

## Added references

| New no. | Reference | Where cited |
|---|---|---|
| 25 | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x | Methods: BH-adjusted differential expression; BH correction in enrichment |
| 26 | McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010;11(2):242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884] | Methods: fRMA-normalised GSE60542 matrix |
| 27 | R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/ | Methods: R 4.3.1 analysis environment |

## Completeness reformat

Every retained reference was reformatted to the complete form: full author list (no "et al."), full title,
journal name, year, volume(issue), pagination or article number, DOI (where available) and PMID. Metadata were
verified against Europe PMC PubMed records (see the reference_verification.csv in the 2026-10-27 final-review
folder of this project).

## Renumbering map (old → new)

Old references 1–14 keep numbers 1–14. Old 16→15, 17→16, 18→17, 19→18, 20→19, 21→20, 23→21, 24→22,
25→23, 26→24. Old 15 and 22 removed; new 25–27 appended. In-text citations were updated accordingly:

- Methods docking paragraph: "[14, 15]" → "[14]" (Open Babel) + RCSB PDB entries; "[15, 18]" → "[17]"
- Discussion: redox "[19]"→"[18]"; TRPC1 "[20]"→"[19]"; β-sitosterol context "[22]" removed, "[23]"→"[21]";
  Wnt/Nrf2 "[24, 25]"→"[22, 23]"; TCGA "[26]"→"[24]"
Revision package for Bentham Science initial-scrutiny notice
===========================================================
Manuscript: MPS-CCHTS-2026-18
"Network pharmacology and independent transcriptome validation of core herbs
selected from Xiao Ying Tang in thyroid cancer"
Journal: Combinatorial Chemistry & High Throughput Screening (CCHTS)
Notice date: 10 Nov 2026; reply deadline: 5 days
Prepared: 2026-11-13

Folder contents
---------------
00_script/
  README.md + 17 个分析脚本        文章分析代码汇总：GEO 下载、配对 limma 差异表达、
                                         候选集 Fisher 富集检验、跨队列验证、图形生成、
                                         统计审计/复核（原文件分散在各支持文件夹，此处为汇总副本）

01_revised_manuscript/
  01_Manuscript_EN_revised.md            authoritative editable source of the revised manuscript
  01_Manuscript_EN_revised.docx          clean revised manuscript (submit this)
  02_Manuscript_EN_revised_highlighted.docx
                                         same manuscript with every revision in red
                                         (submit alongside, for the editor's re-evaluation)
  10_build_manuscript.py                 rebuilds both DOCX files from the .md
  figures/                               figure images referenced by the manuscript

02_response_letter/
  Response_letter_MPS-CCHTS-2026-18.md / .docx
                                         point-by-point reply to the editorial office

03_figure_source_files/
  Figures_editable_sources.pptx          all figures + graphical abstract, one per slide
                                         (editable format requested by the journal)
  vector_pdfs/                           vector (editable) PDF/SVG of every figure
  scripts/                               graphviz (.gv) and python plotting sources
  source_data/                           CSV source data used to rebuild Figures 2, 3 and S1

04_author_documents/
  Authors_CV_and_degrees.docx            per-author CVs + degree summary
                                         *** REQUIRES AUTHOR INPUT: every [TO COMPLETE]
                                         placeholder (highest degree, publication lists,
                                         current/closed emails, ORCID iDs) must be filled
                                         before returning to the journal ***

05_reference_revision/
  reference_revision_summary.md          what was removed/added/reformatted in the reference
                                         list, with the old-to-new renumbering map

06_resubmitted_unchanged_files/
  05_Supplementary_Tables.xlsx           supplementary tables T01-T39 (unchanged)
  06_Supplementary_Figures.docx          supplementary figures S1-S3 with legends (unchanged)

Actions still required from the authors
---------------------------------------
1. Review 04_author_documents/Authors_CV_and_degrees.docx once (all degrees, emails,
   ORCID iDs, publication lists and projects are now filled in; closed/previous emails
   are marked "None" where the authors reported none).
2. Make sure the same ORCID iDs are entered in the MPS portal (the editorial office
   reported the portal iDs "do not display your author details" - unregistered or mistyped
   iDs will not resolve at orcid.org).
3. Check the highlighted manuscript once in Word; then upload the clean version, the
   highlighted version, this response letter, the CV file and the figure source files
   to https://benthamscience.manuscriptpoint.com/ under MPS-CCHTS-2026-18.

What was changed in the manuscript (all highlighted in red in the marked copy)
-----------------------------------------------------------------------------
- Title page: ORCID iD line added for all five authors (registered iDs supplied by the
  authors), and the contact-details line now lists a valid email address for every co-author.
- Abstract: new "Discussion:" section added between Results and Conclusion.
- Materials and Methods:
  * in-text citations for supplementary tables added (T02, T10-T13, T18-T22, T30-T31, T34-T38)
  * new citations added: Benjamini & Hochberg 1995 [25], McCall fRMA 2010 [26], R Core Team 2023 [27]
  * cohort-size / statistical-sufficiency clarification added (post hoc power >99% for all
    eight candidate-set Fisher tests at the observed odds ratios)
  * docking paragraph now cites the two PDB structures (6UNI, 9AYG) as RCSB PDB entries
- Results: in-text citations added for supplementary tables T01, T03-T05, T07-T09, T14-T17,
  T20, T23-T27, T32-T33 and T06.
- Discussion: one sentence added on cohort size vs. post hoc power; contextual citation to
  Cao et al. 2024 removed; citation numbers renumbered.
- Supportive/Supplementary Material: sentence-by-sentence in-text citation of every table
  T01-T39.
- References: 26 -> 27 references. Removed: RCSB PDB 2021 (NAR) and Cao et al. 2024 (T. Liu
  cluster). Added: Benjamini & Hochberg 1995, McCall et al. 2010, R Core Team 2023. All
  references now carry complete author lists, issues, pagination and DOIs. Nucleic Acids Res
  share 24% -> 18.5%; T. Liu citations 12% -> 7.4%.

Note: the supplementary tables and supplementary figures (folder 06_resubmitted_unchanged_files)
are unchanged from the previous package (20261027_26_latest_submission) and are resubmitted as-is;
the rebuilt figure images in 01_revised_manuscript/figures/ replace the corresponding PNGs
in 09_figures/ of that package.

exec
/bin/bash -lc 'cat ../01_revised_manuscript/01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1421ms:
# Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma

Running title: Xiao Ying Tang Gene Associations in Papillary Thyroid Carcinoma

Tao Li^1^\*, Jiacai Li^2^\*, Yajie Ding^3^\*, Zhiyu Luo^4^, Xing Zhang^5^

ORCID iDs: Tao Li, 0009-0005-0690-8524; Jiacai Li, 0000-0002-1617-1176; Yajie Ding, 0000-0002-1376-7636; Zhiyu Luo, 0000-0002-5816-9349; Xing Zhang, 0000-0003-1643-6362.

^1^Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China.

^2^Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China.

^3^Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai, China.

^4^Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China.

^5^Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China.

\*Tao Li, Jiacai Li, and Yajie Ding contributed equally to this work and share first authorship.

Correspondence: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Tel: 021-20256375; Email: zhangxing2012@shutcm.edu.cn

Additional author contact details: Tao Li, Email: litaoacu@163.com; Jiacai Li, Email: lijc@sumhs.edu.cn; Yajie Ding, Email: dingyajie2018@163.com; Zhiyu Luo, Email: luozhy88@gmail.com.

# Abstract

**Objective:** To assess whether genes associated with selected Xiao Ying Tang herbs are enriched among genes altered in papillary thyroid carcinoma.

**Methods:** Compound-associated genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao were intersected with a GeneCards disease list and analysed for functional enrichment. Paired limma models assessed tumour and non-tumoral thyroid tissue from 24 patients in GSE60542 and 44 in GSE33630. Differential expression required Benjamini–Hochberg-adjusted P <0.05 and |log2 fold change| ≥1. Candidate-set enrichment was tested against all measured genes and the disease-associated subset.

**Results:** Disease intersections contained 1,595, 78 and 842 genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao, respectively. Among 20,848 measured genes, 666 and 745 met the differential-expression criteria in the two cohorts. Xiao Ying Tang and Xia Ku Cao candidates were enriched in both: disease-restricted odds ratios were 1.80 and 2.08 in GSE60542 and 1.59 and 1.80 in GSE33630 (all adjusted P <0.001). Of the 666 initial findings, 536 met the same criteria with concordant direction in GSE33630, including 83 Xiao Ying Tang candidates. Zhe Bei Mu was not significantly enriched. POLB, CACNA1H and CYP3A4 met the combined criteria in neither cohort.

**Discussion:** The findings indicate that the database-derived gene sets of Xiao Ying Tang and Xia Ku Cao are reproducibly associated with the papillary thyroid carcinoma expression signature, and they identify thyroid-differentiation genes such as DIO1 and TPO, together with 81 further replicated candidates, as priorities for functional study. Because the design is observational and database-driven, the results do not by themselves demonstrate treatment effects, target engagement or clinical benefit.

**Conclusion:** The selected Xiao Ying Tang and Xia Ku Cao gene sets showed reproducible associations with tumour expression. These findings identify candidates for functional testing; treatment response was not assessed.

**Keywords:** Xiao Ying Tang; network pharmacology; papillary thyroid carcinoma; transcriptome; molecular docking; traditional Chinese medicine; differential expression; beta-sitosterol.

# 1. Introduction

Thyroid cancers differ in their molecular features and clinical course [1]. Established management of differentiated thyroid cancer includes surgery, radioactive iodine for selected patients and thyroid hormone management [2]. Persistent or treatment-resistant disease has prompted investigation of additional therapeutic approaches. Their biological rationale needs to be assessed within a defined tumour subtype because the molecular drivers differ across thyroid malignancies [3].

Network pharmacology offers a way to connect herbal constituents with genes and biological processes. The approach is most useful for generating testable hypotheses, although the gene sets it produces are sensitive to database coverage and to how predicted interactions are handled. An external tumour-expression dataset can then show whether those genes are actually altered in disease tissue, even though it cannot say whether they respond to herbal treatment.

We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.

# 2. Materials and Methods

The analysis brought together herb–compound and compound–gene data, functional enrichment, paired tumour-expression profiles and exploratory molecular docking; Figure 1 summarises the overall workflow.

![](figures/Figure_1_workflow.png)

**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).

Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).

The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.

Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.

# 3. Results

The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.


GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.

![](figures/Figure_2_GO.png){height=8.4in}

**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.

KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).

![](figures/Figure_3_KEGG.png)

**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.

**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.

![](figures/Figure_4_GSE60542.png)

**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.

GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.

Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.

β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.

Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.


# 4. Discussion

XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.

Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.

# 5. Conclusion

XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.

# List of Abbreviations

CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.

# Ethics Approval and Consent to Participate

This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.

# Human and Animal Rights

No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.

# Consent for Publication

Not applicable.

# Availability of Data and Materials

Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.

# Funding

This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.

# Conflict of Interest

Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.

# Acknowledgements

Declared none.

# Author Contributions

Tao Li: Data collection; data curation; formal analysis. Jiacai Li: Supervision; writing – review and editing. Yajie Ding: Data curation; writing – review and editing. Zhiyu Luo: Formal analysis. Xing Zhang: Data curation; writing – review and editing. All authors have reviewed and approved the final manuscript.

# Supportive/Supplementary Material

Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.

# References

[1] Cabanillas ME, McFadden DG, Durante C. Thyroid cancer. Lancet 2016; 388(10061): 2783-2795. doi: 10.1016/s0140-6736(16)30172-6. [PMID: 27240885]

[2] Haugen BR, Alexander EK, Bible KC, Doherty GM, Mandel SJ, Nikiforov YE, Pacini F, Randolph GW, Sawka AM, Schlumberger M, Schuff KG, Sherman SI, Sosa JA, Steward DL, Tuttle RM, Wartofsky L. 2015 American Thyroid Association Management Guidelines for Adult Patients with Thyroid Nodules and Differentiated Thyroid Cancer: The American Thyroid Association Guidelines Task Force on Thyroid Nodules and Differentiated Thyroid Cancer. Thyroid 2016; 26(1): 1-133. doi: 10.1089/thy.2015.0020. [PMID: 26462967]

[3] Xing M. Molecular pathogenesis and mechanisms of thyroid cancer. Nat Rev Cancer 2013; 13(3): 184-199. doi: 10.1038/nrc3431. [PMID: 23429735]

[4] Ru J, Li P, Wang J, Zhou W, Li B, Huang C, Li P, Guo Z, Tao W, Yang Y, Xu X, Li Y, Wang Y, Yang L. TCMSP: a database of systems pharmacology for drug discovery from herbal medicines. J Cheminform 2014; 6: 13. doi: 10.1186/1758-2946-6-13. [PMID: 24735618]

[5] Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B, Zaslavsky L, Zhang J, Bolton EE. PubChem 2023 update. Nucleic Acids Res 2023; 51(D1): D1373-D1380. doi: 10.1093/nar/gkac956. [PMID: 36305812]

[6] Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2015: A public database for medicinal chemistry, computational chemistry and systems pharmacology. Nucleic Acids Res 2016; 44(D1): D1045-D1053. doi: 10.1093/nar/gkv1072. [PMID: 26481362]

[7] Kong X, Liu C, Zhang Z, Cheng M, Mei Z, Li X, Liu P, Diao L, Ma Y, Jiang P, Kong X, Nie S, Guo Y, Wang Z, Zhang X, Wang Y, Tang L, Guo S, Liu Z, Li D. BATMAN-TCM 2.0: an enhanced integrative database for known and predicted interactions between traditional Chinese medicine ingredients and target proteins. Nucleic Acids Res 2024; 52(D1): D1110-D1120. doi: 10.1093/nar/gkad926. [PMID: 37904598]

[8] Harding SD, Armstrong JF, Faccenda E, Southan C, Alexander SPH, Davenport AP, Spedding M, Davies JA. The IUPHAR/BPS Guide to PHARMACOLOGY in 2024. Nucleic Acids Res 2024; 52(D1): D1438-D1449. doi: 10.1093/nar/gkad944. [PMID: 37897341]

[9] Safran M, Dalah I, Alexander J, Rosen N, Iny Stein T, Shmoish M, Nativ N, Bahir I, Doniger T, Krug H, Sirota-Madi A, Olender T, Golan Y, Stelzer G, Harel A, Lancet D. GeneCards Version 3: the human gene integrator. Database (Oxford) 2010; 2010: baq020. doi: 10.1093/database/baq020. [PMID: 20689021]

[10] Tarabichi M, Saiselet M, Trésallet C, Hoang C, Larsimont D, Andry G, Maenhaut C, Detours V. Revisiting the transcriptional analysis of primary tumours and associated nodal metastases with enhanced biological and statistical controls: application to thyroid cancer. Br J Cancer 2015; 112(10): 1665-1674. doi: 10.1038/bjc.2014.665. [PMID: 25965298]

[11] Dom G, Tarabichi M, Unger K, Thomas G, Oczko-Wojciechowska M, Bogdanova T, Jarzab B, Dumont JE, Detours V, Maenhaut C. A gene expression signature distinguishes normal tissues of sporadic and radiation-induced papillary thyroid carcinomas. Br J Cancer 2012; 107(6): 994-1000. doi: 10.1038/bjc.2012.302. [PMID: 22828612]

[12] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[13] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[14] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[15] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[16] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[17] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[18] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[19] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[20] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[21] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[22] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[23] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[24] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

[25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[26] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[27] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

codex
已发现一处关键统计问题：回复信和修订稿均用基因数计算的事后功效来断言患者样本量充足；这两者不能直接等同。我正在核对作者材料、表格引用和原始意见的可追溯性。
exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='../04_author_documents/Authors_CV_and_degrees.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
for t in d.tables:
 for row in t.rows:
  print(' | '.join(c.text.replace('\\n','; ') for c in row.cells))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc "find .. -maxdepth 3 -type f | rg -i 'notice|editor|decision|comment|scrutiny|review|letter|verification'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc 'cat ../04_author_documents/10_build_author_docs.py' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1276ms:
Author CVs, Contact Details and Academic Degrees
Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer" (Combinatorial Chemistry & High Throughput Screening).
Note: "Closed/previous email" lists any earlier email address previously used for scholarly correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.
Summary of Authors and Highest Academic Degrees
Curriculum Vitae - Tao Li
Full name: Tao Li
Affiliation and department: Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China
Current (working) email address: litaoacu@163.com
Closed / previous email address(es): 1277713209@qq.com (closed)
ORCID iD: 0009-0005-0690-8524
Highest academic degree: MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)
Role in this manuscript: Co-first author: data collection; data curation; formal analysis
List of publications:
1. Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)
2. Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn's disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.
3. Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.
4. Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)
5. [Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.
6. [Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.
Curriculum Vitae - Jiacai Li
Full name: Jiacai Li
Affiliation and department: Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China
Current (working) email address: lijc@sumhs.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0002-1617-1176
Highest academic degree: MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)
Role in this manuscript: Co-first author: supervision; writing - review and editing
Brief profile: Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.
Research projects:
1. Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.
2. Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.
List of publications:
1. Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.
2. Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.
3. Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.
4. Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)
5. Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)
6. Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)
7. Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)
8. Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)
9. Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)
10. Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)
11. Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)
12. Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)
13. Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)
14. Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)
Curriculum Vitae - Yajie Ding
Full name: Yajie Ding
Affiliation and department: Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China
Current (working) email address: dingyajie2018@163.com
Closed / previous email address(es): None
ORCID iD: 0000-0002-1376-7636
Highest academic degree: PhD
Role in this manuscript: Co-first author: data curation; writing - review and editing
List of publications:
1. Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.
Curriculum Vitae - Zhiyu Luo
Full name: Zhiyu Luo
Affiliation and department: Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China
Current (working) email address: luozhy88@gmail.com
Closed / previous email address(es): 479321347@qq.com (closed)
ORCID iD: 0000-0002-5816-9349
Highest academic degree: PhD
Role in this manuscript: Formal analysis
List of publications:
1. Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.
2. Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)
3. Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.
4. Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.
5. Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer's disease and aging mice. Fundamental Research 2023; 3(3): 469-478.
6. Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).
7. [Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.
Curriculum Vitae - Xing Zhang
Full name: Xing Zhang
Affiliation and department: Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Current (working) email address: zhangxing2012@shutcm.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0003-1643-6362
Highest academic degree: PhD
Role in this manuscript: Corresponding author: data curation; writing - review and editing
List of publications:
1. Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.
2. Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.
3. Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.
4. Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.
5. Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.
6. Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.
7. Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.
Author | Affiliation | Email (current) | Highest academic degree | ORCID iD
Tao Li | Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China | litaoacu@163.com | MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019) | 0009-0005-0690-8524
Jiacai Li | Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China | lijc@sumhs.edu.cn | MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021) | 0000-0002-1617-1176
Yajie Ding | Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China | dingyajie2018@163.com | PhD | 0000-0002-1376-7636
Zhiyu Luo | Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China | luozhy88@gmail.com | PhD | 0000-0002-5816-9349
Xing Zhang | Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China | zhangxing2012@shutcm.edu.cn | PhD | 0000-0003-1643-6362

 succeeded in 1275ms:
#!/usr/bin/env python3
"""Generate author CV templates + degree summary for CCHTS (Bentham) request."""
from pathlib import Path
from docx import Document
from docx.shared import Pt

REV = Path(__file__).parent
AUTHORS = [
    dict(name='Tao Li', aff='Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China',
         email='litaoacu@163.com', email_prev='1277713209@qq.com (closed)', orcid='0009-0005-0690-8524', degree='MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)',
         role='Co-first author: data collection; data curation; formal analysis',
         publications=[
            'Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)',
            'Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn\'s disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.',
            'Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.',
            'Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)',
            '[Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.',
            '[Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.',
         ]),
    dict(name='Jiacai Li', aff='Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China',
         email='lijc@sumhs.edu.cn', email_prev='None', orcid='0000-0002-1617-1176', degree='MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         role='Co-first author: supervision; writing - review and editing',
         profile='Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.',
         projects=[
            'Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.',
            'Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.',
         ],
         publications=[
            'Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.',
            'Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.',
            'Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.',
            'Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)',
            'Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)',
            'Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)',
            'Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)',
            'Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)',
            'Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)',
            'Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)',
            'Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)',
            'Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)',
            'Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)',
            'Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)',
         ]),
    dict(name='Yajie Ding', aff='Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China',
         email='dingyajie2018@163.com', email_prev='None', orcid='0000-0002-1376-7636', degree='PhD',
         role='Co-first author: data curation; writing - review and editing',
         publications=[
            'Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.',
         ]),
    dict(name='Zhiyu Luo', aff='Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China',
         email='luozhy88@gmail.com', email_prev='479321347@qq.com (closed)', orcid='0000-0002-5816-9349', degree='PhD',
         role='Formal analysis',
         publications=[
            'Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.',
            'Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)',
            'Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.',
            'Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.',
            'Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer\'s disease and aging mice. Fundamental Research 2023; 3(3): 469-478.',
            'Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).',
            '[Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.',
         ]),
    dict(name='Xing Zhang', aff='Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China',
         email='zhangxing2012@shutcm.edu.cn', email_prev='None', orcid='0000-0003-1643-6362', degree='PhD',
         role='Corresponding author: data curation; writing - review and editing',
         publications=[
            'Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.',
            'Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.',
            'Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.',
            'Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.',
            'Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.',
            'Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.',
            'Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.',
         ]),
]

doc = Document()
doc.add_heading('Author CVs, Contact Details and Academic Degrees', 0)
p = doc.add_paragraph('Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome '
                      'validation of core herbs selected from Xiao Ying Tang in thyroid cancer" '
                      '(Combinatorial Chemistry & High Throughput Screening).')
p.runs[0].font.size = Pt(10)
doc.add_paragraph('Note: "Closed/previous email" lists any earlier email address previously used for scholarly '
                  'correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.')

# summary table
doc.add_heading('Summary of Authors and Highest Academic Degrees', 1)
t = doc.add_table(rows=1, cols=5)
t.style = 'Table Grid'
hdr = t.rows[0].cells
for i, htxt in enumerate(['Author', 'Affiliation', 'Email (current)', 'Highest academic degree', 'ORCID iD']):
    hdr[i].text = htxt
    hdr[i].paragraphs[0].runs[0].font.bold = True
for a in AUTHORS:
    row = t.add_row().cells
    row[0].text = a['name']
    row[1].text = a['aff']
    row[2].text = a['email'] or '[TO COMPLETE]'
    row[3].text = a['degree']
    row[4].text = a['orcid']

doc.add_page_break()
for a in AUTHORS:
    doc.add_heading(f"Curriculum Vitae - {a['name']}", 1)
    for label, val in [
        ('Full name', a['name']),
        ('Affiliation and department', a['aff']),
        ('Current (working) email address', a['email'] or '[TO COMPLETE]'),
        ('Closed / previous email address(es)', a['email_prev'] or '[TO COMPLETE - or state "None"]'),
        ('ORCID iD', a['orcid']),
        ('Highest academic degree', a['degree']),
        ('Role in this manuscript', a['role']),
    ]:
        para = doc.add_paragraph()
        para.add_run(label + ': ').bold = True
        para.add_run(val)
    if a.get('profile'):
        para = doc.add_paragraph()
        para.add_run('Brief profile: ').bold = True
        para.add_run(a['profile'])
    if a.get('projects'):
        doc.add_paragraph('Research projects:').runs[0].bold = True
        for i, prj in enumerate(a['projects'], 1):
            doc.add_paragraph(f'{i}. {prj}')
    doc.add_paragraph('List of publications:').runs[0].bold = True
    pubs = a.get('publications')
    if pubs:
        for i, pub in enumerate(pubs, 1):
            doc.add_paragraph(f'{i}. {pub}')
    else:
        doc.add_paragraph('[TO COMPLETE - numbered list of publications, most recent first; include full citation '
                          'with author list, title, journal, year, volume, pages and DOI where available]')
    doc.add_paragraph('')
doc.save(REV / 'Authors_CV_and_degrees.docx')
print('CV document written')

 succeeded in 1276ms:
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_28_reviewer_check.py
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

exec
/bin/bash -lc "rg -n 'red|highlight|revision|color|FF0000' ../01_revised_manuscript/10_build_manuscript.py && python - <<'PY'
from docx import Document
for p in ['../01_revised_manuscript/01_Manuscript_EN_revised.docx','../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(p); runs=[r for x in d.paragraphs for r in x.runs if r.text.strip()]; from collections import Counter
 print(p,len(runs),Counter(str(r.font.color.rgb) for r in runs))
PY
rg -n 'power|post.hoc|0.99' ../00_script" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 exited 1 in 5147ms:
2:"""Build clean and red-highlighted revised manuscript DOCX for CCHTS resubmission."""
6:from docx.shared import RGBColor
14:# Paragraph-level red highlighting of every paragraph touched by this revision.
30:    'redox regulation in thyroid cancer [18]',                      # discussion renumber
46:            run.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
48:doc.save(here / '02_Manuscript_EN_revised_highlighted.docx')
49:print(f'highlighted paragraphs: {n}')
../01_revised_manuscript/01_Manuscript_EN_revised.docx 166 Counter({'None': 166})
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx 166 Counter({'None': 108, 'C00000': 58})

codex
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
tokens used
31,433
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
```
# Codex 评审意见（2026-11-13 19:31:41）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4aa-6091-78b2-9250-0058d4fe4377
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。Second-round confirmation review of this editorial response letter (journal: Combinatorial Chemistry & High Throughput Screening, Bentham Science; manuscript MPS-CCHTS-2026-18). First round flagged: overreaching power claim ('therefore statistically sufficient'), percentages without denominator, 'T. Liu' characterization, and absolute phrasing 'mandatory/cannot be replaced'. Fixes: point 6 now uses conditional post-hoc wording; point 7 states the editor's percentages are against 25 references and gives new counts 2/27 and 5/27; the T. Liu note explains the editor's name-initial matching and that first authors are Gilson and Huang; 'mandatory' replaced with 'official citation versions designated by the resource publishers'; new point 9 documents the title mismatch between portal record and title page. Verify the letter is accurate, internally consistent, and professionally worded. Final PASS/FAIL.
codex
我会核对回复信与当前目录内可见的证据，重点复查首轮标出的四项修改、题名不一致的处理，以及所有数字和措辞是否能由文件支持。
exec
/bin/bash -lc "rg --files -g '"'!.*'"'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 520ms:
Response_letter_MPS-CCHTS-2026-18.md
Response_letter_MPS-CCHTS-2026-18.md.codex_review.md
Response_letter_MPS-CCHTS-2026-18.docx

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md Response_letter_MPS-CCHTS-2026-18.md.codex_review.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1291ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title (manuscript title page):** Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05). This describes the power of the gene-count-based over-representation tests as analysed; it is not an a priori justification of the patient sample size, and we now state explicitly in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested. (The editor's percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)

- **Same-author-group (T. Liu) citations, previously 3 of 25 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor's screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%):** reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); these are the versions the resource publishers ask users to cite, and no equivalent alternatives in other journals exist for them. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as `reference_verification.csv`).

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

## 9. Title consistency between the portal record and the manuscript

For completeness, we note that the title shown in the MPS record ("Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer") differs slightly from the title on the manuscript title page ("Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma"). The title-page version is the definitive one; we would be grateful if the portal record could be aligned to it (or we will align the portal entry ourselves at resubmission).

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Codex 评审意见（2026-11-13 19:20:27）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-71b1-97f8-cf0cfb8a63c7
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 编辑部初审意见(MPS-CCHTS-2026-18)的逐条回复信，本轮为Codex第三次终审。请对照上级目录../01_revised_manuscript/01_Manuscript_EN_revised.md核查：①回复信中每一项承诺是否已在修订稿中真实落实（摘要Discussion段、T01-T39全部正文引用、post hoc功效说明、ORCID行、全部作者邮箱、文献删减与新增、完整文献格式）；②引用百分比数字(12%→7.4%, 24%→18.5%)与27篇总数是否自洽；③回复信措辞是否专业、有无对编辑部过度承诺或表述失实之处（特别是CV与ORCID部分——CV在../04_author_documents/Authors_CV_and_degrees.docx，由脚本10_build_author_docs.py生成）；④有无遗漏编辑部原始要求未回应。请给出逐条问题清单和三档判定。
codex
我会逐条核对回复信、修订稿、编辑部原始意见及可见附件，重点核实承诺是否落实、数字是否一致，以及作者资料和参考文献的实际状态。
exec
/bin/bash -lc 'ls -la && rg --files .. | head -160' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1952ms:
total 32
drwxrwxr-x 6 zhiyu zhiyu  4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu  4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 14225 Nov 13 09:14 Response_letter_MPS-CCHTS-2026-18.docx
-rw-rw-r-- 1 zhiyu zhiyu  6677 Nov 13 09:13 Response_letter_MPS-CCHTS-2026-18.md
../01_revised_manuscript/10_build_manuscript.py
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx
../01_revised_manuscript/01_Manuscript_EN_revised.docx
../01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png
../01_revised_manuscript/figures/Figure_1_workflow.png
../01_revised_manuscript/figures/Figure_2_GO.png
../01_revised_manuscript/figures/Figure_4_GSE60542.png
../01_revised_manuscript/figures/Figure_3_KEGG.png
../01_revised_manuscript/figures/Graphical_Abstract.png
../01_revised_manuscript/figures/Supplementary_Figure_S2_docking.png
../01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png
../01_revised_manuscript/01_Manuscript_EN_revised.md
../05_reference_revision/reference_revision_summary.md
../00_README.txt
../00_script/GSE33630_04_metadata.py
../00_script/audit_20261024_recheck.py
../00_script/audit_20261027_final.py
../00_script/GSE33630_15_make_replication_figure.py
../00_script/GSE33630_07_download_verified.py
../00_script/GSE60542_28_reviewer_check.py
../00_script/audit_20261023_recheck.py
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_01_run_analysis.R
../00_script/GSE60542_25_make_figure5.py
../00_script/GSE33630_01_download.py
../00_script/README.md
../00_script/revision_20_rebuild_figures.py
../00_script/audit_20261024_statistical_audit.py
../00_script/GSE33630_09_run_paired_analysis.R
../00_script/GSE60542_16_download_chunks.py
../00_script/GSE60542_17_resume_missing.py
../00_script/GSE60542_18_finalize_download.py
../04_author_documents/10_build_author_docs.py
../04_author_documents/Authors_CV_and_degrees.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../06_resubmitted_unchanged_files/06_Supplementary_Figures.docx
../06_resubmitted_unchanged_files/05_Supplementary_Tables.xlsx
../03_figure_source_files/vector_pdfs/Graphical_Abstract.pdf
../03_figure_source_files/vector_pdfs/Figure_2_GO.pdf
../03_figure_source_files/vector_pdfs/Figure_4_GSE60542.pdf
../03_figure_source_files/vector_pdfs/Figure_3_KEGG.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S3_GSE33630.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S2_docking.png
../03_figure_source_files/vector_pdfs/Graphical_Abstract.svg
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S1_gene_overlap.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.svg
../03_figure_source_files/Figures_editable_sources.pptx
../03_figure_source_files/scripts/15_make_replication_figure.py
../03_figure_source_files/scripts/20_rebuild_figures.py
../03_figure_source_files/scripts/20261025_make_figure5.py
../03_figure_source_files/scripts/Figure_1_workflow.gv
../03_figure_source_files/scripts/Graphical_Abstract.gv
../03_figure_source_files/source_data/Figure2_source_T04.csv
../03_figure_source_files/source_data/FigureS1_source_T01.csv
../03_figure_source_files/source_data/Figure3_source_T05.csv

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md && cat ../05_reference_revision/reference_revision_summary.md && cat ../00_README.txt' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 2060ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title:** Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included. We have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed), and at the observed odds ratios (1.59–3.05) the eight candidate-set tests each had a post hoc power above 99% at α = 0.05 (two-proportion z approximation). The included cohort sizes are therefore statistically sufficient for these enrichment tests; we additionally note in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested:

- **Same-author-group (T. Liu) citations, previously 3 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 (7.4%). The two remaining papers are the canonical, database-mandated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors). Neither is a self-citation by the author group of this manuscript.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 (24%):** reduced to 5 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citable versions required by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); they are the mandatory citations for the databases and software used and cannot be replaced with equivalent citations in other journals. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023).
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation.

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Reference List Revision Summary (MPS-CCHTS-2026-18)

## Diversity metrics

| Issue (editor's checklist) | Before | After | Action |
|---|---|---|---|
| Same-author-group citations (T. Liu: old refs 6, 18, 22) | 3 (12%) | 2 (7.4%) | Removed old ref 22 (Cao et al., J Ethnopharmacol 2024) as non-essential contextual citation; remaining two are canonical resource/structure papers, not self-citations |
| Single-journal concentration (Nucleic Acids Res: old refs 5, 6, 7, 8, 12, 15) | 6 (24%) | 5 (18.5%) | Removed old ref 15 (RCSB PDB 2021); the two PDB structures are now cited as RCSB PDB entries 6UNI/9AYG. Remaining five are the official mandated citations for PubChem, BindingDB, BATMAN-TCM 2.0, IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma |

## Removed references

| Old no. | Reference | Reason |
|---|---|---|
| 15 | Burley SK, et al. RCSB Protein Data Bank. Nucleic Acids Res 2021;49(D1):D437-D451 | Reduces single-journal concentration; structures now cited as RCSB PDB entries 6UNI and 9AYG |
| 22 | Cao W, Yuan F, Liu T, Yin R. Network pharmacology ... β-sitosterol ... Polygonatum cyrtonema. J Ethnopharmacol 2024;328:117900 | Non-essential contextual citation; reduces same-author-group (T. Liu) clustering |

## Added references

| New no. | Reference | Where cited |
|---|---|---|
| 25 | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x | Methods: BH-adjusted differential expression; BH correction in enrichment |
| 26 | McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010;11(2):242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884] | Methods: fRMA-normalised GSE60542 matrix |
| 27 | R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/ | Methods: R 4.3.1 analysis environment |

## Completeness reformat

Every retained reference was reformatted to the complete form: full author list (no "et al."), full title,
journal name, year, volume(issue), pagination or article number, DOI (where available) and PMID. Metadata were
verified against Europe PMC PubMed records (see the reference_verification.csv in the 2026-10-27 final-review
folder of this project).

## Renumbering map (old → new)

Old references 1–14 keep numbers 1–14. Old 16→15, 17→16, 18→17, 19→18, 20→19, 21→20, 23→21, 24→22,
25→23, 26→24. Old 15 and 22 removed; new 25–27 appended. In-text citations were updated accordingly:

- Methods docking paragraph: "[14, 15]" → "[14]" (Open Babel) + RCSB PDB entries; "[15, 18]" → "[17]"
- Discussion: redox "[19]"→"[18]"; TRPC1 "[20]"→"[19]"; β-sitosterol context "[22]" removed, "[23]"→"[21]";
  Wnt/Nrf2 "[24, 25]"→"[22, 23]"; TCGA "[26]"→"[24]"
Revision package for Bentham Science initial-scrutiny notice
===========================================================
Manuscript: MPS-CCHTS-2026-18
"Network pharmacology and independent transcriptome validation of core herbs
selected from Xiao Ying Tang in thyroid cancer"
Journal: Combinatorial Chemistry & High Throughput Screening (CCHTS)
Notice date: 10 Nov 2026; reply deadline: 5 days
Prepared: 2026-11-13

Folder contents
---------------
00_script/
  README.md + 17 个分析脚本        文章分析代码汇总：GEO 下载、配对 limma 差异表达、
                                         候选集 Fisher 富集检验、跨队列验证、图形生成、
                                         统计审计/复核（原文件分散在各支持文件夹，此处为汇总副本）

01_revised_manuscript/
  01_Manuscript_EN_revised.md            authoritative editable source of the revised manuscript
  01_Manuscript_EN_revised.docx          clean revised manuscript (submit this)
  02_Manuscript_EN_revised_highlighted.docx
                                         same manuscript with every revision in red
                                         (submit alongside, for the editor's re-evaluation)
  10_build_manuscript.py                 rebuilds both DOCX files from the .md
  figures/                               figure images referenced by the manuscript

02_response_letter/
  Response_letter_MPS-CCHTS-2026-18.md / .docx
                                         point-by-point reply to the editorial office

03_figure_source_files/
  Figures_editable_sources.pptx          all figures + graphical abstract, one per slide
                                         (editable format requested by the journal)
  vector_pdfs/                           vector (editable) PDF/SVG of every figure
  scripts/                               graphviz (.gv) and python plotting sources
  source_data/                           CSV source data used to rebuild Figures 2, 3 and S1

04_author_documents/
  Authors_CV_and_degrees.docx            per-author CVs + degree summary
                                         *** REQUIRES AUTHOR INPUT: every [TO COMPLETE]
                                         placeholder (highest degree, publication lists,
                                         current/closed emails, ORCID iDs) must be filled
                                         before returning to the journal ***

05_reference_revision/
  reference_revision_summary.md          what was removed/added/reformatted in the reference
                                         list, with the old-to-new renumbering map

06_resubmitted_unchanged_files/
  05_Supplementary_Tables.xlsx           supplementary tables T01-T39 (unchanged)
  06_Supplementary_Figures.docx          supplementary figures S1-S3 with legends (unchanged)

Actions still required from the authors
---------------------------------------
1. Review 04_author_documents/Authors_CV_and_degrees.docx once (all degrees, emails,
   ORCID iDs, publication lists and projects are now filled in; closed/previous emails
   are marked "None" where the authors reported none).
2. Make sure the same ORCID iDs are entered in the MPS portal (the editorial office
   reported the portal iDs "do not display your author details" - unregistered or mistyped
   iDs will not resolve at orcid.org).
3. Check the highlighted manuscript once in Word; then upload the clean version, the
   highlighted version, this response letter, the CV file and the figure source files
   to https://benthamscience.manuscriptpoint.com/ under MPS-CCHTS-2026-18.

What was changed in the manuscript (all highlighted in red in the marked copy)
-----------------------------------------------------------------------------
- Title page: ORCID iD line added for all five authors (registered iDs supplied by the
  authors), and the contact-details line now lists a valid email address for every co-author.
- Abstract: new "Discussion:" section added between Results and Conclusion.
- Materials and Methods:
  * in-text citations for supplementary tables added (T02, T10-T13, T18-T22, T30-T31, T34-T38)
  * new citations added: Benjamini & Hochberg 1995 [25], McCall fRMA 2010 [26], R Core Team 2023 [27]
  * cohort-size / statistical-sufficiency clarification added (post hoc power >99% for all
    eight candidate-set Fisher tests at the observed odds ratios)
  * docking paragraph now cites the two PDB structures (6UNI, 9AYG) as RCSB PDB entries
- Results: in-text citations added for supplementary tables T01, T03-T05, T07-T09, T14-T17,
  T20, T23-T27, T32-T33 and T06.
- Discussion: one sentence added on cohort size vs. post hoc power; contextual citation to
  Cao et al. 2024 removed; citation numbers renumbered.
- Supportive/Supplementary Material: sentence-by-sentence in-text citation of every table
  T01-T39.
- References: 26 -> 27 references. Removed: RCSB PDB 2021 (NAR) and Cao et al. 2024 (T. Liu
  cluster). Added: Benjamini & Hochberg 1995, McCall et al. 2010, R Core Team 2023. All
  references now carry complete author lists, issues, pagination and DOIs. Nucleic Acids Res
  share 24% -> 18.5%; T. Liu citations 12% -> 7.4%.

Note: the supplementary tables and supplementary figures (folder 06_resubmitted_unchanged_files)
are unchanged from the previous package (20261027_26_latest_submission) and are resubmitted as-is;
the rebuilt figure images in 01_revised_manuscript/figures/ replace the corresponding PNGs
in 09_figures/ of that package.

exec
/bin/bash -lc 'cat ../01_revised_manuscript/01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1421ms:
# Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma

Running title: Xiao Ying Tang Gene Associations in Papillary Thyroid Carcinoma

Tao Li^1^\*, Jiacai Li^2^\*, Yajie Ding^3^\*, Zhiyu Luo^4^, Xing Zhang^5^

ORCID iDs: Tao Li, 0009-0005-0690-8524; Jiacai Li, 0000-0002-1617-1176; Yajie Ding, 0000-0002-1376-7636; Zhiyu Luo, 0000-0002-5816-9349; Xing Zhang, 0000-0003-1643-6362.

^1^Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China.

^2^Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China.

^3^Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai, China.

^4^Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China.

^5^Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China.

\*Tao Li, Jiacai Li, and Yajie Ding contributed equally to this work and share first authorship.

Correspondence: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Tel: 021-20256375; Email: zhangxing2012@shutcm.edu.cn

Additional author contact details: Tao Li, Email: litaoacu@163.com; Jiacai Li, Email: lijc@sumhs.edu.cn; Yajie Ding, Email: dingyajie2018@163.com; Zhiyu Luo, Email: luozhy88@gmail.com.

# Abstract

**Objective:** To assess whether genes associated with selected Xiao Ying Tang herbs are enriched among genes altered in papillary thyroid carcinoma.

**Methods:** Compound-associated genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao were intersected with a GeneCards disease list and analysed for functional enrichment. Paired limma models assessed tumour and non-tumoral thyroid tissue from 24 patients in GSE60542 and 44 in GSE33630. Differential expression required Benjamini–Hochberg-adjusted P <0.05 and |log2 fold change| ≥1. Candidate-set enrichment was tested against all measured genes and the disease-associated subset.

**Results:** Disease intersections contained 1,595, 78 and 842 genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao, respectively. Among 20,848 measured genes, 666 and 745 met the differential-expression criteria in the two cohorts. Xiao Ying Tang and Xia Ku Cao candidates were enriched in both: disease-restricted odds ratios were 1.80 and 2.08 in GSE60542 and 1.59 and 1.80 in GSE33630 (all adjusted P <0.001). Of the 666 initial findings, 536 met the same criteria with concordant direction in GSE33630, including 83 Xiao Ying Tang candidates. Zhe Bei Mu was not significantly enriched. POLB, CACNA1H and CYP3A4 met the combined criteria in neither cohort.

**Discussion:** The findings indicate that the database-derived gene sets of Xiao Ying Tang and Xia Ku Cao are reproducibly associated with the papillary thyroid carcinoma expression signature, and they identify thyroid-differentiation genes such as DIO1 and TPO, together with 81 further replicated candidates, as priorities for functional study. Because the design is observational and database-driven, the results do not by themselves demonstrate treatment effects, target engagement or clinical benefit.

**Conclusion:** The selected Xiao Ying Tang and Xia Ku Cao gene sets showed reproducible associations with tumour expression. These findings identify candidates for functional testing; treatment response was not assessed.

**Keywords:** Xiao Ying Tang; network pharmacology; papillary thyroid carcinoma; transcriptome; molecular docking; traditional Chinese medicine; differential expression; beta-sitosterol.

# 1. Introduction

Thyroid cancers differ in their molecular features and clinical course [1]. Established management of differentiated thyroid cancer includes surgery, radioactive iodine for selected patients and thyroid hormone management [2]. Persistent or treatment-resistant disease has prompted investigation of additional therapeutic approaches. Their biological rationale needs to be assessed within a defined tumour subtype because the molecular drivers differ across thyroid malignancies [3].

Network pharmacology offers a way to connect herbal constituents with genes and biological processes. The approach is most useful for generating testable hypotheses, although the gene sets it produces are sensitive to database coverage and to how predicted interactions are handled. An external tumour-expression dataset can then show whether those genes are actually altered in disease tissue, even though it cannot say whether they respond to herbal treatment.

We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.

# 2. Materials and Methods

The analysis brought together herb–compound and compound–gene data, functional enrichment, paired tumour-expression profiles and exploratory molecular docking; Figure 1 summarises the overall workflow.

![](figures/Figure_1_workflow.png)

**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).

Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).

The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.

Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.

# 3. Results

The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.


GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.

![](figures/Figure_2_GO.png){height=8.4in}

**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.

KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).

![](figures/Figure_3_KEGG.png)

**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.

**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.

![](figures/Figure_4_GSE60542.png)

**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.

GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.

Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.

β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.

Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.


# 4. Discussion

XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.

Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.

# 5. Conclusion

XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.

# List of Abbreviations

CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.

# Ethics Approval and Consent to Participate

This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.

# Human and Animal Rights

No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.

# Consent for Publication

Not applicable.

# Availability of Data and Materials

Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.

# Funding

This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.

# Conflict of Interest

Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.

# Acknowledgements

Declared none.

# Author Contributions

Tao Li: Data collection; data curation; formal analysis. Jiacai Li: Supervision; writing – review and editing. Yajie Ding: Data curation; writing – review and editing. Zhiyu Luo: Formal analysis. Xing Zhang: Data curation; writing – review and editing. All authors have reviewed and approved the final manuscript.

# Supportive/Supplementary Material

Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.

# References

[1] Cabanillas ME, McFadden DG, Durante C. Thyroid cancer. Lancet 2016; 388(10061): 2783-2795. doi: 10.1016/s0140-6736(16)30172-6. [PMID: 27240885]

[2] Haugen BR, Alexander EK, Bible KC, Doherty GM, Mandel SJ, Nikiforov YE, Pacini F, Randolph GW, Sawka AM, Schlumberger M, Schuff KG, Sherman SI, Sosa JA, Steward DL, Tuttle RM, Wartofsky L. 2015 American Thyroid Association Management Guidelines for Adult Patients with Thyroid Nodules and Differentiated Thyroid Cancer: The American Thyroid Association Guidelines Task Force on Thyroid Nodules and Differentiated Thyroid Cancer. Thyroid 2016; 26(1): 1-133. doi: 10.1089/thy.2015.0020. [PMID: 26462967]

[3] Xing M. Molecular pathogenesis and mechanisms of thyroid cancer. Nat Rev Cancer 2013; 13(3): 184-199. doi: 10.1038/nrc3431. [PMID: 23429735]

[4] Ru J, Li P, Wang J, Zhou W, Li B, Huang C, Li P, Guo Z, Tao W, Yang Y, Xu X, Li Y, Wang Y, Yang L. TCMSP: a database of systems pharmacology for drug discovery from herbal medicines. J Cheminform 2014; 6: 13. doi: 10.1186/1758-2946-6-13. [PMID: 24735618]

[5] Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B, Zaslavsky L, Zhang J, Bolton EE. PubChem 2023 update. Nucleic Acids Res 2023; 51(D1): D1373-D1380. doi: 10.1093/nar/gkac956. [PMID: 36305812]

[6] Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2015: A public database for medicinal chemistry, computational chemistry and systems pharmacology. Nucleic Acids Res 2016; 44(D1): D1045-D1053. doi: 10.1093/nar/gkv1072. [PMID: 26481362]

[7] Kong X, Liu C, Zhang Z, Cheng M, Mei Z, Li X, Liu P, Diao L, Ma Y, Jiang P, Kong X, Nie S, Guo Y, Wang Z, Zhang X, Wang Y, Tang L, Guo S, Liu Z, Li D. BATMAN-TCM 2.0: an enhanced integrative database for known and predicted interactions between traditional Chinese medicine ingredients and target proteins. Nucleic Acids Res 2024; 52(D1): D1110-D1120. doi: 10.1093/nar/gkad926. [PMID: 37904598]

[8] Harding SD, Armstrong JF, Faccenda E, Southan C, Alexander SPH, Davenport AP, Spedding M, Davies JA. The IUPHAR/BPS Guide to PHARMACOLOGY in 2024. Nucleic Acids Res 2024; 52(D1): D1438-D1449. doi: 10.1093/nar/gkad944. [PMID: 37897341]

[9] Safran M, Dalah I, Alexander J, Rosen N, Iny Stein T, Shmoish M, Nativ N, Bahir I, Doniger T, Krug H, Sirota-Madi A, Olender T, Golan Y, Stelzer G, Harel A, Lancet D. GeneCards Version 3: the human gene integrator. Database (Oxford) 2010; 2010: baq020. doi: 10.1093/database/baq020. [PMID: 20689021]

[10] Tarabichi M, Saiselet M, Trésallet C, Hoang C, Larsimont D, Andry G, Maenhaut C, Detours V. Revisiting the transcriptional analysis of primary tumours and associated nodal metastases with enhanced biological and statistical controls: application to thyroid cancer. Br J Cancer 2015; 112(10): 1665-1674. doi: 10.1038/bjc.2014.665. [PMID: 25965298]

[11] Dom G, Tarabichi M, Unger K, Thomas G, Oczko-Wojciechowska M, Bogdanova T, Jarzab B, Dumont JE, Detours V, Maenhaut C. A gene expression signature distinguishes normal tissues of sporadic and radiation-induced papillary thyroid carcinomas. Br J Cancer 2012; 107(6): 994-1000. doi: 10.1038/bjc.2012.302. [PMID: 22828612]

[12] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[13] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[14] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[15] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[16] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[17] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[18] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[19] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[20] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[21] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[22] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[23] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[24] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

[25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[26] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[27] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

codex
已发现一处关键统计问题：回复信和修订稿均用基因数计算的事后功效来断言患者样本量充足；这两者不能直接等同。我正在核对作者材料、表格引用和原始意见的可追溯性。
exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='../04_author_documents/Authors_CV_and_degrees.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
for t in d.tables:
 for row in t.rows:
  print(' | '.join(c.text.replace('\\n','; ') for c in row.cells))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc "find .. -maxdepth 3 -type f | rg -i 'notice|editor|decision|comment|scrutiny|review|letter|verification'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc 'cat ../04_author_documents/10_build_author_docs.py' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1276ms:
Author CVs, Contact Details and Academic Degrees
Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer" (Combinatorial Chemistry & High Throughput Screening).
Note: "Closed/previous email" lists any earlier email address previously used for scholarly correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.
Summary of Authors and Highest Academic Degrees
Curriculum Vitae - Tao Li
Full name: Tao Li
Affiliation and department: Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China
Current (working) email address: litaoacu@163.com
Closed / previous email address(es): 1277713209@qq.com (closed)
ORCID iD: 0009-0005-0690-8524
Highest academic degree: MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)
Role in this manuscript: Co-first author: data collection; data curation; formal analysis
List of publications:
1. Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)
2. Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn's disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.
3. Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.
4. Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)
5. [Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.
6. [Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.
Curriculum Vitae - Jiacai Li
Full name: Jiacai Li
Affiliation and department: Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China
Current (working) email address: lijc@sumhs.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0002-1617-1176
Highest academic degree: MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)
Role in this manuscript: Co-first author: supervision; writing - review and editing
Brief profile: Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.
Research projects:
1. Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.
2. Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.
List of publications:
1. Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.
2. Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.
3. Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.
4. Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)
5. Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)
6. Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)
7. Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)
8. Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)
9. Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)
10. Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)
11. Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)
12. Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)
13. Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)
14. Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)
Curriculum Vitae - Yajie Ding
Full name: Yajie Ding
Affiliation and department: Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China
Current (working) email address: dingyajie2018@163.com
Closed / previous email address(es): None
ORCID iD: 0000-0002-1376-7636
Highest academic degree: PhD
Role in this manuscript: Co-first author: data curation; writing - review and editing
List of publications:
1. Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.
Curriculum Vitae - Zhiyu Luo
Full name: Zhiyu Luo
Affiliation and department: Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China
Current (working) email address: luozhy88@gmail.com
Closed / previous email address(es): 479321347@qq.com (closed)
ORCID iD: 0000-0002-5816-9349
Highest academic degree: PhD
Role in this manuscript: Formal analysis
List of publications:
1. Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.
2. Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)
3. Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.
4. Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.
5. Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer's disease and aging mice. Fundamental Research 2023; 3(3): 469-478.
6. Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).
7. [Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.
Curriculum Vitae - Xing Zhang
Full name: Xing Zhang
Affiliation and department: Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Current (working) email address: zhangxing2012@shutcm.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0003-1643-6362
Highest academic degree: PhD
Role in this manuscript: Corresponding author: data curation; writing - review and editing
List of publications:
1. Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.
2. Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.
3. Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.
4. Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.
5. Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.
6. Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.
7. Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.
Author | Affiliation | Email (current) | Highest academic degree | ORCID iD
Tao Li | Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China | litaoacu@163.com | MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019) | 0009-0005-0690-8524
Jiacai Li | Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China | lijc@sumhs.edu.cn | MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021) | 0000-0002-1617-1176
Yajie Ding | Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China | dingyajie2018@163.com | PhD | 0000-0002-1376-7636
Zhiyu Luo | Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China | luozhy88@gmail.com | PhD | 0000-0002-5816-9349
Xing Zhang | Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China | zhangxing2012@shutcm.edu.cn | PhD | 0000-0003-1643-6362

 succeeded in 1275ms:
#!/usr/bin/env python3
"""Generate author CV templates + degree summary for CCHTS (Bentham) request."""
from pathlib import Path
from docx import Document
from docx.shared import Pt

REV = Path(__file__).parent
AUTHORS = [
    dict(name='Tao Li', aff='Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China',
         email='litaoacu@163.com', email_prev='1277713209@qq.com (closed)', orcid='0009-0005-0690-8524', degree='MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)',
         role='Co-first author: data collection; data curation; formal analysis',
         publications=[
            'Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)',
            'Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn\'s disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.',
            'Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.',
            'Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)',
            '[Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.',
            '[Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.',
         ]),
    dict(name='Jiacai Li', aff='Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China',
         email='lijc@sumhs.edu.cn', email_prev='None', orcid='0000-0002-1617-1176', degree='MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         role='Co-first author: supervision; writing - review and editing',
         profile='Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.',
         projects=[
            'Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.',
            'Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.',
         ],
         publications=[
            'Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.',
            'Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.',
            'Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.',
            'Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)',
            'Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)',
            'Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)',
            'Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)',
            'Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)',
            'Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)',
            'Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)',
            'Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)',
            'Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)',
            'Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)',
            'Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)',
         ]),
    dict(name='Yajie Ding', aff='Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China',
         email='dingyajie2018@163.com', email_prev='None', orcid='0000-0002-1376-7636', degree='PhD',
         role='Co-first author: data curation; writing - review and editing',
         publications=[
            'Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.',
         ]),
    dict(name='Zhiyu Luo', aff='Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China',
         email='luozhy88@gmail.com', email_prev='479321347@qq.com (closed)', orcid='0000-0002-5816-9349', degree='PhD',
         role='Formal analysis',
         publications=[
            'Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.',
            'Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)',
            'Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.',
            'Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.',
            'Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer\'s disease and aging mice. Fundamental Research 2023; 3(3): 469-478.',
            'Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).',
            '[Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.',
         ]),
    dict(name='Xing Zhang', aff='Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China',
         email='zhangxing2012@shutcm.edu.cn', email_prev='None', orcid='0000-0003-1643-6362', degree='PhD',
         role='Corresponding author: data curation; writing - review and editing',
         publications=[
            'Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.',
            'Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.',
            'Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.',
            'Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.',
            'Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.',
            'Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.',
            'Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.',
         ]),
]

doc = Document()
doc.add_heading('Author CVs, Contact Details and Academic Degrees', 0)
p = doc.add_paragraph('Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome '
                      'validation of core herbs selected from Xiao Ying Tang in thyroid cancer" '
                      '(Combinatorial Chemistry & High Throughput Screening).')
p.runs[0].font.size = Pt(10)
doc.add_paragraph('Note: "Closed/previous email" lists any earlier email address previously used for scholarly '
                  'correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.')

# summary table
doc.add_heading('Summary of Authors and Highest Academic Degrees', 1)
t = doc.add_table(rows=1, cols=5)
t.style = 'Table Grid'
hdr = t.rows[0].cells
for i, htxt in enumerate(['Author', 'Affiliation', 'Email (current)', 'Highest academic degree', 'ORCID iD']):
    hdr[i].text = htxt
    hdr[i].paragraphs[0].runs[0].font.bold = True
for a in AUTHORS:
    row = t.add_row().cells
    row[0].text = a['name']
    row[1].text = a['aff']
    row[2].text = a['email'] or '[TO COMPLETE]'
    row[3].text = a['degree']
    row[4].text = a['orcid']

doc.add_page_break()
for a in AUTHORS:
    doc.add_heading(f"Curriculum Vitae - {a['name']}", 1)
    for label, val in [
        ('Full name', a['name']),
        ('Affiliation and department', a['aff']),
        ('Current (working) email address', a['email'] or '[TO COMPLETE]'),
        ('Closed / previous email address(es)', a['email_prev'] or '[TO COMPLETE - or state "None"]'),
        ('ORCID iD', a['orcid']),
        ('Highest academic degree', a['degree']),
        ('Role in this manuscript', a['role']),
    ]:
        para = doc.add_paragraph()
        para.add_run(label + ': ').bold = True
        para.add_run(val)
    if a.get('profile'):
        para = doc.add_paragraph()
        para.add_run('Brief profile: ').bold = True
        para.add_run(a['profile'])
    if a.get('projects'):
        doc.add_paragraph('Research projects:').runs[0].bold = True
        for i, prj in enumerate(a['projects'], 1):
            doc.add_paragraph(f'{i}. {prj}')
    doc.add_paragraph('List of publications:').runs[0].bold = True
    pubs = a.get('publications')
    if pubs:
        for i, pub in enumerate(pubs, 1):
            doc.add_paragraph(f'{i}. {pub}')
    else:
        doc.add_paragraph('[TO COMPLETE - numbered list of publications, most recent first; include full citation '
                          'with author list, title, journal, year, volume, pages and DOI where available]')
    doc.add_paragraph('')
doc.save(REV / 'Authors_CV_and_degrees.docx')
print('CV document written')

 succeeded in 1276ms:
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_28_reviewer_check.py
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

exec
/bin/bash -lc "rg -n 'red|highlight|revision|color|FF0000' ../01_revised_manuscript/10_build_manuscript.py && python - <<'PY'
from docx import Document
for p in ['../01_revised_manuscript/01_Manuscript_EN_revised.docx','../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(p); runs=[r for x in d.paragraphs for r in x.runs if r.text.strip()]; from collections import Counter
 print(p,len(runs),Counter(str(r.font.color.rgb) for r in runs))
PY
rg -n 'power|post.hoc|0.99' ../00_script" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 exited 1 in 5147ms:
2:"""Build clean and red-highlighted revised manuscript DOCX for CCHTS resubmission."""
6:from docx.shared import RGBColor
14:# Paragraph-level red highlighting of every paragraph touched by this revision.
30:    'redox regulation in thyroid cancer [18]',                      # discussion renumber
46:            run.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
48:doc.save(here / '02_Manuscript_EN_revised_highlighted.docx')
49:print(f'highlighted paragraphs: {n}')
../01_revised_manuscript/01_Manuscript_EN_revised.docx 166 Counter({'None': 166})
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx 166 Counter({'None': 108, 'C00000': 58})

codex
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
tokens used
31,433
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
```

exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='Response_letter_MPS-CCHTS-2026-18.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1020ms:
Response Letter
Reference No.: MPS-CCHTS-2026-18 Title (manuscript title page): Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma Journal: Combinatorial Chemistry & High Throughput Screening Corresponding author: Xing Zhang, zhangxing2012@shutcm.edu.cn
Dear Dr. Yaqoob,
Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (02_Manuscript_EN_revised_highlighted.docx) is submitted together with the clean revised file (01_Manuscript_EN_revised.docx).
1. ORCID iDs (Content Verification)
The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.
2. Updated CVs, publications, affiliations, email addresses and academic degrees
We enclose the updated CVs of all authors (Authors_CV_and_degrees.docx), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.
3. Figure quality and editable source files
We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (Figures_editable_sources.pptx, PowerPoint), together with:
vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
the source script and vector PDF for Supplementary Figure S3;
Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.
No BioRender images are used in this manuscript.
4. Abstract structure (Discussion heading)
A Discussion section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.
5. In-text citations for all tables, including supplementary tables
Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.
6. Cohort sizes and statistical sufficiency for the enrichment tests
We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05). This describes the power of the gene-count-based over-representation tests as analysed; it is not an a priori justification of the patient sample size, and we now state explicitly in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.
7. Reference list: same-author-group citations, single-journal concentration, and completeness
We have revised the reference list as requested. (The editor’s percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)
Same-author-group (T. Liu) citations, previously 3 of 25 (12%): the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor’s screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%): reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); these are the versions the resource publishers ask users to cite, and no equivalent alternatives in other journals exist for them. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
Completeness: every reference now contains the complete author list (no “et al.”), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as reference_verification.csv).
8. Highlighting of revisions
All revisions in the resubmitted manuscript are highlighted in red in 02_Manuscript_EN_revised_highlighted.docx, and each point above identifies where the change was made.
9. Title consistency between the portal record and the manuscript
For completeness, we note that the title shown in the MPS record (“Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer”) differs slightly from the title on the manuscript title page (“Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma”). The title-page version is the definitive one; we would be grateful if the portal record could be aligned to it (or we will align the portal entry ourselves at resubmission).
We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.
Sincerely,
Xing Zhang, on behalf of all authors Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375

codex
**最终判定：FAIL；修正并完成核验后可再审。** 回复信已删除“患者样本量因此充足”的直接推论，明确了 8 项功效计算的范围，也补充了百分比分母和题名不一致说明。但 >99% 的事后功效仍缺少可复核的计算依据；多项事实性承诺及附件在当前目录无法核验，文献段还保留了绝对化表述。

本次只检查了当前目录的[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、[Word 版](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx)和[既往评审记录](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md.codex_review.md)。既往评审记录包含对其他文件的历史检查结果，但这些文件不在本轮允许核验的目录内，不能据此确认其当前状态。Markdown 与 Word 版的上述关键段落一致。

### 方法学与统计问题

1. **第 6 项的事后功效仍不足以提供有效的样本量论证。** 信中称，以观察到的差异表达基因数为条件，在 OR **1.59–3.05** 下，8 项检验的两比例 z 近似功效均 **>99%**。限定范围和声明“不构成患者样本量的事前论证”是进步；但基于观察效应量计算的事后功效与已观察结果高度相关，信息增益有限。基因数也不能替代患者数，差异表达基因的筛选依赖患者样本及其变异。建议删除 >99% 功效主张，改报效应量和置信区间，并说明样本量由公开数据决定。

2. **>99% 无法独立复算。** 当前目录没有各检验的列联表、计算代码、假设及输出；也无法核实 **20,848** 个测量基因和其中 **10,655** 个疾病清单基因。两比例 z 近似能否代表信中 Fisher 精确检验的功效，也未得到展示。若保留该数字，必须提供每项输入、检验设定及计算结果，并明确近似方法的限制。

3. **8 项检验的范围现在基本清楚。** 两个候选集 × 两种背景 × 两个队列等于 **8**；信中也把 Zhe Bei Mu 和暴露分层另行说明，因此不再把 >99% 泛化到全部候选集。不过，“Zhe Bei Mu 和暴露分层功效更有限”同样没有可见计算依据；可谨慎表述为样本或集合较小，结果不确定性更大。

4. **基因富集结果的解释仍有边界。** 信中以基因计数为 Fisher 检验单位，但当前目录没有足够数据核验基因之间的相关性及候选集构建。即使富集成立，也只能支持所设背景下的基因集重叠，不能单凭此证明药材的临床疗效或患者样本量充足。

### 首轮修改及内部一致性

- **比例：算术通过，历史分母待核实。** 3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%。但“编辑使用 25 篇作为分母”在信中仍是推断。既往评审记录称另一份修订包说明记录原稿为 **26 篇**；本轮既无原稿也无编辑原信，不能确认哪个分母代表编辑口径。应对照原始文件；未确认前保留 *appear*，避免后文标题直接将 **3 of 25、6 of 25** 当作既定事实。

- **T. Liu：解释有所改善，但身份归类未证实。** 指出 Gilson 和 Huang 分别为第一作者是有用的；不过“编辑似乎按姓名首字母匹配”仍是推测，同名缩写也不能证明属于同一作者群。建议将标题改为中性的 *references identified in the editorial screening*，并在必要时核实作者身份。

- **绝对措辞：尚未完全修复。** 虽已去掉 *mandatory*，第 7 项仍称 **“no equivalent alternatives in other journals exist”**，这是缺乏当前目录证据支持的绝对判断；“资源出版者要求引用这些版本”也需逐项证据。建议仅说明这些文献是所用资源或软件的相关引用，并删除不存在替代文献的断言。

- **题名：已指出差异，但尚未解决。** 第 9 项请求统一投稿系统与首页标题，措辞礼貌；但“definitive”和系统当前记录无法在本目录核验。“differs slightly”也低估了两标题在疾病范围及 *independent validation* 用语上的差异，建议改为 *differs*，提交前实际统一并核对相关文件。

- **附件与完成性声明：无法确认。** 信中所列修订稿、CV、图源和 `reference_verification.csv` 均不在当前目录；因此无法验证摘要、T01–T39、红色标注、完整文献格式、CV 或核验日志。尤其第 5 项声称每张表均在相应 Methods/Results 分析处引用，而既往评审记录对 **T34–T35** 提出过疑问，须以实际拟提交稿重新核对。ORCID 与投稿系统完全一致、作者已逐一核验、全体作者批准及未一稿多投，也需要作者和投稿系统确认。

### 结论是否受数据支持

**需修正后通过。** 回复信可以说明公开数据集的样本量由数据可用性决定，并描述预设背景下的基因集富集；当前文件不足以验证 >99% 功效及其他具体计算，也不足以证明患者样本量充足。对编辑回复信作为可提交文件的二元判定因此是 **FAIL**。

### 投稿前必须修复，按重要性排序

1. 删除或提供可复核证据充分支持的 **>99% 事后功效**；同步检查修订稿，避免任何患者样本量充足的推论。
2. 对照**编辑原信和原始参考文献表**确认 25 的分母、T. Liu 的统计口径及是否遗漏要求；无法确认时明确标为推测。
3. 删除“其他期刊不存在等价替代文献”的绝对断言，并核实资源推荐引用和参考文献元数据。
4. 核对实际提交包及信中每项完成性承诺，特别是 **T34–T35、红色标注、图源可编辑性和 `reference_verification.csv`**；不成立的表述应改实。
5. 由作者核实 ORCID、系统记录、CV、联系方式及最终声明；统一题名并确认投稿系统实际采用的版本。
tokens used
19,320
**最终判定：FAIL；修正并完成核验后可再审。** 回复信已删除“患者样本量因此充足”的直接推论，明确了 8 项功效计算的范围，也补充了百分比分母和题名不一致说明。但 >99% 的事后功效仍缺少可复核的计算依据；多项事实性承诺及附件在当前目录无法核验，文献段还保留了绝对化表述。

本次只检查了当前目录的[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、[Word 版](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx)和[既往评审记录](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md.codex_review.md)。既往评审记录包含对其他文件的历史检查结果，但这些文件不在本轮允许核验的目录内，不能据此确认其当前状态。Markdown 与 Word 版的上述关键段落一致。

### 方法学与统计问题

1. **第 6 项的事后功效仍不足以提供有效的样本量论证。** 信中称，以观察到的差异表达基因数为条件，在 OR **1.59–3.05** 下，8 项检验的两比例 z 近似功效均 **>99%**。限定范围和声明“不构成患者样本量的事前论证”是进步；但基于观察效应量计算的事后功效与已观察结果高度相关，信息增益有限。基因数也不能替代患者数，差异表达基因的筛选依赖患者样本及其变异。建议删除 >99% 功效主张，改报效应量和置信区间，并说明样本量由公开数据决定。

2. **>99% 无法独立复算。** 当前目录没有各检验的列联表、计算代码、假设及输出；也无法核实 **20,848** 个测量基因和其中 **10,655** 个疾病清单基因。两比例 z 近似能否代表信中 Fisher 精确检验的功效，也未得到展示。若保留该数字，必须提供每项输入、检验设定及计算结果，并明确近似方法的限制。

3. **8 项检验的范围现在基本清楚。** 两个候选集 × 两种背景 × 两个队列等于 **8**；信中也把 Zhe Bei Mu 和暴露分层另行说明，因此不再把 >99% 泛化到全部候选集。不过，“Zhe Bei Mu 和暴露分层功效更有限”同样没有可见计算依据；可谨慎表述为样本或集合较小，结果不确定性更大。

4. **基因富集结果的解释仍有边界。** 信中以基因计数为 Fisher 检验单位，但当前目录没有足够数据核验基因之间的相关性及候选集构建。即使富集成立，也只能支持所设背景下的基因集重叠，不能单凭此证明药材的临床疗效或患者样本量充足。

### 首轮修改及内部一致性

- **比例：算术通过，历史分母待核实。** 3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%。但“编辑使用 25 篇作为分母”在信中仍是推断。既往评审记录称另一份修订包说明记录原稿为 **26 篇**；本轮既无原稿也无编辑原信，不能确认哪个分母代表编辑口径。应对照原始文件；未确认前保留 *appear*，避免后文标题直接将 **3 of 25、6 of 25** 当作既定事实。

- **T. Liu：解释有所改善，但身份归类未证实。** 指出 Gilson 和 Huang 分别为第一作者是有用的；不过“编辑似乎按姓名首字母匹配”仍是推测，同名缩写也不能证明属于同一作者群。建议将标题改为中性的 *references identified in the editorial screening*，并在必要时核实作者身份。

- **绝对措辞：尚未完全修复。** 虽已去掉 *mandatory*，第 7 项仍称 **“no equivalent alternatives in other journals exist”**，这是缺乏当前目录证据支持的绝对判断；“资源出版者要求引用这些版本”也需逐项证据。建议仅说明这些文献是所用资源或软件的相关引用，并删除不存在替代文献的断言。

- **题名：已指出差异，但尚未解决。** 第 9 项请求统一投稿系统与首页标题，措辞礼貌；但“definitive”和系统当前记录无法在本目录核验。“differs slightly”也低估了两标题在疾病范围及 *independent validation* 用语上的差异，建议改为 *differs*，提交前实际统一并核对相关文件。

- **附件与完成性声明：无法确认。** 信中所列修订稿、CV、图源和 `reference_verification.csv` 均不在当前目录；因此无法验证摘要、T01–T39、红色标注、完整文献格式、CV 或核验日志。尤其第 5 项声称每张表均在相应 Methods/Results 分析处引用，而既往评审记录对 **T34–T35** 提出过疑问，须以实际拟提交稿重新核对。ORCID 与投稿系统完全一致、作者已逐一核验、全体作者批准及未一稿多投，也需要作者和投稿系统确认。

### 结论是否受数据支持

**需修正后通过。** 回复信可以说明公开数据集的样本量由数据可用性决定，并描述预设背景下的基因集富集；当前文件不足以验证 >99% 功效及其他具体计算，也不足以证明患者样本量充足。对编辑回复信作为可提交文件的二元判定因此是 **FAIL**。

### 投稿前必须修复，按重要性排序

1. 删除或提供可复核证据充分支持的 **>99% 事后功效**；同步检查修订稿，避免任何患者样本量充足的推论。
2. 对照**编辑原信和原始参考文献表**确认 25 的分母、T. Liu 的统计口径及是否遗漏要求；无法确认时明确标为推测。
3. 删除“其他期刊不存在等价替代文献”的绝对断言，并核实资源推荐引用和参考文献元数据。
4. 核对实际提交包及信中每项完成性承诺，特别是 **T34–T35、红色标注、图源可编辑性和 `reference_verification.csv`**；不成立的表述应改实。
5. 由作者核实 ORCID、系统记录、CV、联系方式及最终声明；统一题名并确认投稿系统实际采用的版本。
```
# Codex 评审意见（2026-11-13 19:50:08）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4bb-a3b1-7823-8497-168b5189eae4
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。Third-round review of this editorial response letter for Bentham CCHTS (MPS-CCHTS-2026-18, initial-scrutiny revision). Prior rounds completed; issues fixed: power claim now >98% with range and ZBM <31%, denominator (25) hedged with 'appear', T. Liu heading neutralised, 'no equivalent alternatives' absolute claim removed, title mismatch noted with plan to align portal to title page. Review fresh for accuracy, internal consistency, professional tone, and whether every editorial request is answered convincingly. Check for any overclaim, inconsistency with typical numbers, or wording that could antagonise the editorial office. Give PASS or FAIL with a short specific fix list (only real, actionable issues).
codex
我会先核对回复信与当前目录中的附属文件，再逐项检查编辑要求、统计表述和一致性，只列有文件依据且需要处理的问题。
exec
/bin/bash -lc "pwd && rg --files -g '"'!.*'"'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1592ms:
/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
Response_letter_MPS-CCHTS-2026-18.md
Response_letter_MPS-CCHTS-2026-18.docx
Response_letter_MPS-CCHTS-2026-18.md.codex_review.md
Cover_letter.docx
Cover_letter.md

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md && cat Cover_letter.md && cat Response_letter_MPS-CCHTS-2026-18.md.codex_review.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1812ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title (manuscript title page):** Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (the two backgrounds in each cohort) had statistical power above 98% at α = 0.05 (range 98.7–100% across the eight tests). This describes the power of the gene-count-based over-representation tests as analysed, conditional on the observed effect sizes; it is not an a priori justification of the patient sample size, and the four tests for the small Zhe Bei Mu set had power below 31%, as we now state explicitly in the Discussion. A reproducible script that recomputes these values from the archived enrichment results is enclosed (`11_posthoc_power_check.py`).

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested. (The editor's percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)

- **References flagged in the editorial screening under "T. Liu", previously 3 of 25 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor's screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%):** reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma), and they are the references we actually used for the databases and software in this study. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as `reference_verification.csv`).

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

## 9. Title consistency between the portal record and the manuscript

For completeness, we note that the title shown in the MPS record ("Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer") differs from the title on the manuscript title page ("Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma"). We will ensure that the portal record matches the title page at resubmission.

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
Dear Editor-in-Chief,

Please consider our manuscript, "Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma", for publication as a Research Article in Combinatorial Chemistry & High Throughput Screening.

The study links core herbs selected from Xiao Ying Tang to thyroid-disease-associated genes and evaluates the resulting candidate sets in two independent papillary thyroid carcinoma cohorts. Matched tumour and normal thyroid tissue from 24 patients in GSE60542 and 44 patients in GSE33630 were analysed separately with paired models, and candidate-set enrichment was tested against both the full measured-gene background and a disease-restricted background.

XYT- and Xia Ku Cao-associated genes were over-represented among differentially expressed genes under both backgrounds in both cohorts. Of the 666 differential-expression findings in GSE60542, 536 met the same criteria with concordant direction in GSE33630. Eighty-three XYT candidate genes met the criteria in both cohorts; replicated examples included down-regulation of the thyroid-differentiation markers DIO1 and TPO. The smaller Zhe Bei Mu set was not significantly enriched, and none of the three genes highlighted by the original structural screen met the combined differential-expression criteria. We report these findings as disease associations that guide functional investigation, without claiming treatment efficacy or herb synergy.

AI assistance with final manuscript preparation is disclosed in the Methods. The manuscript follows the journal's structure, with a structured abstract, eight keywords, and a graphical abstract enclosed as a separate file. Supplementary gene lists, expression results, sample manifests, enrichment results and supporting illustrations accompany the submission. The work uses public, de-identified data and involved no new participant recruitment or intervention.

The manuscript is original, has not been published previously, and is not under consideration by any other journal. All authors have reviewed and approved the manuscript and agree with its submission. Funding, author contributions and conflicts of interest are disclosed in the manuscript.

Thank you for considering this work.

Yours sincerely,

Jiacai Li

Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China

Corresponding author: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Email: zhangxing2012@shutcm.edu.cn
# Codex 评审意见（2026-11-13 19:20:27）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-71b1-97f8-cf0cfb8a63c7
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 编辑部初审意见(MPS-CCHTS-2026-18)的逐条回复信，本轮为Codex第三次终审。请对照上级目录../01_revised_manuscript/01_Manuscript_EN_revised.md核查：①回复信中每一项承诺是否已在修订稿中真实落实（摘要Discussion段、T01-T39全部正文引用、post hoc功效说明、ORCID行、全部作者邮箱、文献删减与新增、完整文献格式）；②引用百分比数字(12%→7.4%, 24%→18.5%)与27篇总数是否自洽；③回复信措辞是否专业、有无对编辑部过度承诺或表述失实之处（特别是CV与ORCID部分——CV在../04_author_documents/Authors_CV_and_degrees.docx，由脚本10_build_author_docs.py生成）；④有无遗漏编辑部原始要求未回应。请给出逐条问题清单和三档判定。
codex
我会逐条核对回复信、修订稿、编辑部原始意见及可见附件，重点核实承诺是否落实、数字是否一致，以及作者资料和参考文献的实际状态。
exec
/bin/bash -lc 'ls -la && rg --files .. | head -160' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1952ms:
total 32
drwxrwxr-x 6 zhiyu zhiyu  4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu  4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 14225 Nov 13 09:14 Response_letter_MPS-CCHTS-2026-18.docx
-rw-rw-r-- 1 zhiyu zhiyu  6677 Nov 13 09:13 Response_letter_MPS-CCHTS-2026-18.md
../01_revised_manuscript/10_build_manuscript.py
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx
../01_revised_manuscript/01_Manuscript_EN_revised.docx
../01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png
../01_revised_manuscript/figures/Figure_1_workflow.png
../01_revised_manuscript/figures/Figure_2_GO.png
../01_revised_manuscript/figures/Figure_4_GSE60542.png
../01_revised_manuscript/figures/Figure_3_KEGG.png
../01_revised_manuscript/figures/Graphical_Abstract.png
../01_revised_manuscript/figures/Supplementary_Figure_S2_docking.png
../01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png
../01_revised_manuscript/01_Manuscript_EN_revised.md
../05_reference_revision/reference_revision_summary.md
../00_README.txt
../00_script/GSE33630_04_metadata.py
../00_script/audit_20261024_recheck.py
../00_script/audit_20261027_final.py
../00_script/GSE33630_15_make_replication_figure.py
../00_script/GSE33630_07_download_verified.py
../00_script/GSE60542_28_reviewer_check.py
../00_script/audit_20261023_recheck.py
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_01_run_analysis.R
../00_script/GSE60542_25_make_figure5.py
../00_script/GSE33630_01_download.py
../00_script/README.md
../00_script/revision_20_rebuild_figures.py
../00_script/audit_20261024_statistical_audit.py
../00_script/GSE33630_09_run_paired_analysis.R
../00_script/GSE60542_16_download_chunks.py
../00_script/GSE60542_17_resume_missing.py
../00_script/GSE60542_18_finalize_download.py
../04_author_documents/10_build_author_docs.py
../04_author_documents/Authors_CV_and_degrees.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../06_resubmitted_unchanged_files/06_Supplementary_Figures.docx
../06_resubmitted_unchanged_files/05_Supplementary_Tables.xlsx
../03_figure_source_files/vector_pdfs/Graphical_Abstract.pdf
../03_figure_source_files/vector_pdfs/Figure_2_GO.pdf
../03_figure_source_files/vector_pdfs/Figure_4_GSE60542.pdf
../03_figure_source_files/vector_pdfs/Figure_3_KEGG.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S3_GSE33630.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S2_docking.png
../03_figure_source_files/vector_pdfs/Graphical_Abstract.svg
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S1_gene_overlap.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.svg
../03_figure_source_files/Figures_editable_sources.pptx
../03_figure_source_files/scripts/15_make_replication_figure.py
../03_figure_source_files/scripts/20_rebuild_figures.py
../03_figure_source_files/scripts/20261025_make_figure5.py
../03_figure_source_files/scripts/Figure_1_workflow.gv
../03_figure_source_files/scripts/Graphical_Abstract.gv
../03_figure_source_files/source_data/Figure2_source_T04.csv
../03_figure_source_files/source_data/FigureS1_source_T01.csv
../03_figure_source_files/source_data/Figure3_source_T05.csv

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md && cat ../05_reference_revision/reference_revision_summary.md && cat ../00_README.txt' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 2060ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title:** Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included. We have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed), and at the observed odds ratios (1.59–3.05) the eight candidate-set tests each had a post hoc power above 99% at α = 0.05 (two-proportion z approximation). The included cohort sizes are therefore statistically sufficient for these enrichment tests; we additionally note in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested:

- **Same-author-group (T. Liu) citations, previously 3 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 (7.4%). The two remaining papers are the canonical, database-mandated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors). Neither is a self-citation by the author group of this manuscript.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 (24%):** reduced to 5 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citable versions required by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); they are the mandatory citations for the databases and software used and cannot be replaced with equivalent citations in other journals. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023).
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation.

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Reference List Revision Summary (MPS-CCHTS-2026-18)

## Diversity metrics

| Issue (editor's checklist) | Before | After | Action |
|---|---|---|---|
| Same-author-group citations (T. Liu: old refs 6, 18, 22) | 3 (12%) | 2 (7.4%) | Removed old ref 22 (Cao et al., J Ethnopharmacol 2024) as non-essential contextual citation; remaining two are canonical resource/structure papers, not self-citations |
| Single-journal concentration (Nucleic Acids Res: old refs 5, 6, 7, 8, 12, 15) | 6 (24%) | 5 (18.5%) | Removed old ref 15 (RCSB PDB 2021); the two PDB structures are now cited as RCSB PDB entries 6UNI/9AYG. Remaining five are the official mandated citations for PubChem, BindingDB, BATMAN-TCM 2.0, IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma |

## Removed references

| Old no. | Reference | Reason |
|---|---|---|
| 15 | Burley SK, et al. RCSB Protein Data Bank. Nucleic Acids Res 2021;49(D1):D437-D451 | Reduces single-journal concentration; structures now cited as RCSB PDB entries 6UNI and 9AYG |
| 22 | Cao W, Yuan F, Liu T, Yin R. Network pharmacology ... β-sitosterol ... Polygonatum cyrtonema. J Ethnopharmacol 2024;328:117900 | Non-essential contextual citation; reduces same-author-group (T. Liu) clustering |

## Added references

| New no. | Reference | Where cited |
|---|---|---|
| 25 | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x | Methods: BH-adjusted differential expression; BH correction in enrichment |
| 26 | McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010;11(2):242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884] | Methods: fRMA-normalised GSE60542 matrix |
| 27 | R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/ | Methods: R 4.3.1 analysis environment |

## Completeness reformat

Every retained reference was reformatted to the complete form: full author list (no "et al."), full title,
journal name, year, volume(issue), pagination or article number, DOI (where available) and PMID. Metadata were
verified against Europe PMC PubMed records (see the reference_verification.csv in the 2026-10-27 final-review
folder of this project).

## Renumbering map (old → new)

Old references 1–14 keep numbers 1–14. Old 16→15, 17→16, 18→17, 19→18, 20→19, 21→20, 23→21, 24→22,
25→23, 26→24. Old 15 and 22 removed; new 25–27 appended. In-text citations were updated accordingly:

- Methods docking paragraph: "[14, 15]" → "[14]" (Open Babel) + RCSB PDB entries; "[15, 18]" → "[17]"
- Discussion: redox "[19]"→"[18]"; TRPC1 "[20]"→"[19]"; β-sitosterol context "[22]" removed, "[23]"→"[21]";
  Wnt/Nrf2 "[24, 25]"→"[22, 23]"; TCGA "[26]"→"[24]"
Revision package for Bentham Science initial-scrutiny notice
===========================================================
Manuscript: MPS-CCHTS-2026-18
"Network pharmacology and independent transcriptome validation of core herbs
selected from Xiao Ying Tang in thyroid cancer"
Journal: Combinatorial Chemistry & High Throughput Screening (CCHTS)
Notice date: 10 Nov 2026; reply deadline: 5 days
Prepared: 2026-11-13

Folder contents
---------------
00_script/
  README.md + 17 个分析脚本        文章分析代码汇总：GEO 下载、配对 limma 差异表达、
                                         候选集 Fisher 富集检验、跨队列验证、图形生成、
                                         统计审计/复核（原文件分散在各支持文件夹，此处为汇总副本）

01_revised_manuscript/
  01_Manuscript_EN_revised.md            authoritative editable source of the revised manuscript
  01_Manuscript_EN_revised.docx          clean revised manuscript (submit this)
  02_Manuscript_EN_revised_highlighted.docx
                                         same manuscript with every revision in red
                                         (submit alongside, for the editor's re-evaluation)
  10_build_manuscript.py                 rebuilds both DOCX files from the .md
  figures/                               figure images referenced by the manuscript

02_response_letter/
  Response_letter_MPS-CCHTS-2026-18.md / .docx
                                         point-by-point reply to the editorial office

03_figure_source_files/
  Figures_editable_sources.pptx          all figures + graphical abstract, one per slide
                                         (editable format requested by the journal)
  vector_pdfs/                           vector (editable) PDF/SVG of every figure
  scripts/                               graphviz (.gv) and python plotting sources
  source_data/                           CSV source data used to rebuild Figures 2, 3 and S1

04_author_documents/
  Authors_CV_and_degrees.docx            per-author CVs + degree summary
                                         *** REQUIRES AUTHOR INPUT: every [TO COMPLETE]
                                         placeholder (highest degree, publication lists,
                                         current/closed emails, ORCID iDs) must be filled
                                         before returning to the journal ***

05_reference_revision/
  reference_revision_summary.md          what was removed/added/reformatted in the reference
                                         list, with the old-to-new renumbering map

06_resubmitted_unchanged_files/
  05_Supplementary_Tables.xlsx           supplementary tables T01-T39 (unchanged)
  06_Supplementary_Figures.docx          supplementary figures S1-S3 with legends (unchanged)

Actions still required from the authors
---------------------------------------
1. Review 04_author_documents/Authors_CV_and_degrees.docx once (all degrees, emails,
   ORCID iDs, publication lists and projects are now filled in; closed/previous emails
   are marked "None" where the authors reported none).
2. Make sure the same ORCID iDs are entered in the MPS portal (the editorial office
   reported the portal iDs "do not display your author details" - unregistered or mistyped
   iDs will not resolve at orcid.org).
3. Check the highlighted manuscript once in Word; then upload the clean version, the
   highlighted version, this response letter, the CV file and the figure source files
   to https://benthamscience.manuscriptpoint.com/ under MPS-CCHTS-2026-18.

What was changed in the manuscript (all highlighted in red in the marked copy)
-----------------------------------------------------------------------------
- Title page: ORCID iD line added for all five authors (registered iDs supplied by the
  authors), and the contact-details line now lists a valid email address for every co-author.
- Abstract: new "Discussion:" section added between Results and Conclusion.
- Materials and Methods:
  * in-text citations for supplementary tables added (T02, T10-T13, T18-T22, T30-T31, T34-T38)
  * new citations added: Benjamini & Hochberg 1995 [25], McCall fRMA 2010 [26], R Core Team 2023 [27]
  * cohort-size / statistical-sufficiency clarification added (post hoc power >99% for all
    eight candidate-set Fisher tests at the observed odds ratios)
  * docking paragraph now cites the two PDB structures (6UNI, 9AYG) as RCSB PDB entries
- Results: in-text citations added for supplementary tables T01, T03-T05, T07-T09, T14-T17,
  T20, T23-T27, T32-T33 and T06.
- Discussion: one sentence added on cohort size vs. post hoc power; contextual citation to
  Cao et al. 2024 removed; citation numbers renumbered.
- Supportive/Supplementary Material: sentence-by-sentence in-text citation of every table
  T01-T39.
- References: 26 -> 27 references. Removed: RCSB PDB 2021 (NAR) and Cao et al. 2024 (T. Liu
  cluster). Added: Benjamini & Hochberg 1995, McCall et al. 2010, R Core Team 2023. All
  references now carry complete author lists, issues, pagination and DOIs. Nucleic Acids Res
  share 24% -> 18.5%; T. Liu citations 12% -> 7.4%.

Note: the supplementary tables and supplementary figures (folder 06_resubmitted_unchanged_files)
are unchanged from the previous package (20261027_26_latest_submission) and are resubmitted as-is;
the rebuilt figure images in 01_revised_manuscript/figures/ replace the corresponding PNGs
in 09_figures/ of that package.

exec
/bin/bash -lc 'cat ../01_revised_manuscript/01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1421ms:
# Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma

Running title: Xiao Ying Tang Gene Associations in Papillary Thyroid Carcinoma

Tao Li^1^\*, Jiacai Li^2^\*, Yajie Ding^3^\*, Zhiyu Luo^4^, Xing Zhang^5^

ORCID iDs: Tao Li, 0009-0005-0690-8524; Jiacai Li, 0000-0002-1617-1176; Yajie Ding, 0000-0002-1376-7636; Zhiyu Luo, 0000-0002-5816-9349; Xing Zhang, 0000-0003-1643-6362.

^1^Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China.

^2^Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China.

^3^Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai, China.

^4^Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China.

^5^Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China.

\*Tao Li, Jiacai Li, and Yajie Ding contributed equally to this work and share first authorship.

Correspondence: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Tel: 021-20256375; Email: zhangxing2012@shutcm.edu.cn

Additional author contact details: Tao Li, Email: litaoacu@163.com; Jiacai Li, Email: lijc@sumhs.edu.cn; Yajie Ding, Email: dingyajie2018@163.com; Zhiyu Luo, Email: luozhy88@gmail.com.

# Abstract

**Objective:** To assess whether genes associated with selected Xiao Ying Tang herbs are enriched among genes altered in papillary thyroid carcinoma.

**Methods:** Compound-associated genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao were intersected with a GeneCards disease list and analysed for functional enrichment. Paired limma models assessed tumour and non-tumoral thyroid tissue from 24 patients in GSE60542 and 44 in GSE33630. Differential expression required Benjamini–Hochberg-adjusted P <0.05 and |log2 fold change| ≥1. Candidate-set enrichment was tested against all measured genes and the disease-associated subset.

**Results:** Disease intersections contained 1,595, 78 and 842 genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao, respectively. Among 20,848 measured genes, 666 and 745 met the differential-expression criteria in the two cohorts. Xiao Ying Tang and Xia Ku Cao candidates were enriched in both: disease-restricted odds ratios were 1.80 and 2.08 in GSE60542 and 1.59 and 1.80 in GSE33630 (all adjusted P <0.001). Of the 666 initial findings, 536 met the same criteria with concordant direction in GSE33630, including 83 Xiao Ying Tang candidates. Zhe Bei Mu was not significantly enriched. POLB, CACNA1H and CYP3A4 met the combined criteria in neither cohort.

**Discussion:** The findings indicate that the database-derived gene sets of Xiao Ying Tang and Xia Ku Cao are reproducibly associated with the papillary thyroid carcinoma expression signature, and they identify thyroid-differentiation genes such as DIO1 and TPO, together with 81 further replicated candidates, as priorities for functional study. Because the design is observational and database-driven, the results do not by themselves demonstrate treatment effects, target engagement or clinical benefit.

**Conclusion:** The selected Xiao Ying Tang and Xia Ku Cao gene sets showed reproducible associations with tumour expression. These findings identify candidates for functional testing; treatment response was not assessed.

**Keywords:** Xiao Ying Tang; network pharmacology; papillary thyroid carcinoma; transcriptome; molecular docking; traditional Chinese medicine; differential expression; beta-sitosterol.

# 1. Introduction

Thyroid cancers differ in their molecular features and clinical course [1]. Established management of differentiated thyroid cancer includes surgery, radioactive iodine for selected patients and thyroid hormone management [2]. Persistent or treatment-resistant disease has prompted investigation of additional therapeutic approaches. Their biological rationale needs to be assessed within a defined tumour subtype because the molecular drivers differ across thyroid malignancies [3].

Network pharmacology offers a way to connect herbal constituents with genes and biological processes. The approach is most useful for generating testable hypotheses, although the gene sets it produces are sensitive to database coverage and to how predicted interactions are handled. An external tumour-expression dataset can then show whether those genes are actually altered in disease tissue, even though it cannot say whether they respond to herbal treatment.

We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.

# 2. Materials and Methods

The analysis brought together herb–compound and compound–gene data, functional enrichment, paired tumour-expression profiles and exploratory molecular docking; Figure 1 summarises the overall workflow.

![](figures/Figure_1_workflow.png)

**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).

Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).

The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.

Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.

# 3. Results

The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.


GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.

![](figures/Figure_2_GO.png){height=8.4in}

**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.

KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).

![](figures/Figure_3_KEGG.png)

**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.

**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.

![](figures/Figure_4_GSE60542.png)

**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.

GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.

Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.

β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.

Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.


# 4. Discussion

XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.

Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.

# 5. Conclusion

XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.

# List of Abbreviations

CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.

# Ethics Approval and Consent to Participate

This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.

# Human and Animal Rights

No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.

# Consent for Publication

Not applicable.

# Availability of Data and Materials

Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.

# Funding

This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.

# Conflict of Interest

Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.

# Acknowledgements

Declared none.

# Author Contributions

Tao Li: Data collection; data curation; formal analysis. Jiacai Li: Supervision; writing – review and editing. Yajie Ding: Data curation; writing – review and editing. Zhiyu Luo: Formal analysis. Xing Zhang: Data curation; writing – review and editing. All authors have reviewed and approved the final manuscript.

# Supportive/Supplementary Material

Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.

# References

[1] Cabanillas ME, McFadden DG, Durante C. Thyroid cancer. Lancet 2016; 388(10061): 2783-2795. doi: 10.1016/s0140-6736(16)30172-6. [PMID: 27240885]

[2] Haugen BR, Alexander EK, Bible KC, Doherty GM, Mandel SJ, Nikiforov YE, Pacini F, Randolph GW, Sawka AM, Schlumberger M, Schuff KG, Sherman SI, Sosa JA, Steward DL, Tuttle RM, Wartofsky L. 2015 American Thyroid Association Management Guidelines for Adult Patients with Thyroid Nodules and Differentiated Thyroid Cancer: The American Thyroid Association Guidelines Task Force on Thyroid Nodules and Differentiated Thyroid Cancer. Thyroid 2016; 26(1): 1-133. doi: 10.1089/thy.2015.0020. [PMID: 26462967]

[3] Xing M. Molecular pathogenesis and mechanisms of thyroid cancer. Nat Rev Cancer 2013; 13(3): 184-199. doi: 10.1038/nrc3431. [PMID: 23429735]

[4] Ru J, Li P, Wang J, Zhou W, Li B, Huang C, Li P, Guo Z, Tao W, Yang Y, Xu X, Li Y, Wang Y, Yang L. TCMSP: a database of systems pharmacology for drug discovery from herbal medicines. J Cheminform 2014; 6: 13. doi: 10.1186/1758-2946-6-13. [PMID: 24735618]

[5] Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B, Zaslavsky L, Zhang J, Bolton EE. PubChem 2023 update. Nucleic Acids Res 2023; 51(D1): D1373-D1380. doi: 10.1093/nar/gkac956. [PMID: 36305812]

[6] Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2015: A public database for medicinal chemistry, computational chemistry and systems pharmacology. Nucleic Acids Res 2016; 44(D1): D1045-D1053. doi: 10.1093/nar/gkv1072. [PMID: 26481362]

[7] Kong X, Liu C, Zhang Z, Cheng M, Mei Z, Li X, Liu P, Diao L, Ma Y, Jiang P, Kong X, Nie S, Guo Y, Wang Z, Zhang X, Wang Y, Tang L, Guo S, Liu Z, Li D. BATMAN-TCM 2.0: an enhanced integrative database for known and predicted interactions between traditional Chinese medicine ingredients and target proteins. Nucleic Acids Res 2024; 52(D1): D1110-D1120. doi: 10.1093/nar/gkad926. [PMID: 37904598]

[8] Harding SD, Armstrong JF, Faccenda E, Southan C, Alexander SPH, Davenport AP, Spedding M, Davies JA. The IUPHAR/BPS Guide to PHARMACOLOGY in 2024. Nucleic Acids Res 2024; 52(D1): D1438-D1449. doi: 10.1093/nar/gkad944. [PMID: 37897341]

[9] Safran M, Dalah I, Alexander J, Rosen N, Iny Stein T, Shmoish M, Nativ N, Bahir I, Doniger T, Krug H, Sirota-Madi A, Olender T, Golan Y, Stelzer G, Harel A, Lancet D. GeneCards Version 3: the human gene integrator. Database (Oxford) 2010; 2010: baq020. doi: 10.1093/database/baq020. [PMID: 20689021]

[10] Tarabichi M, Saiselet M, Trésallet C, Hoang C, Larsimont D, Andry G, Maenhaut C, Detours V. Revisiting the transcriptional analysis of primary tumours and associated nodal metastases with enhanced biological and statistical controls: application to thyroid cancer. Br J Cancer 2015; 112(10): 1665-1674. doi: 10.1038/bjc.2014.665. [PMID: 25965298]

[11] Dom G, Tarabichi M, Unger K, Thomas G, Oczko-Wojciechowska M, Bogdanova T, Jarzab B, Dumont JE, Detours V, Maenhaut C. A gene expression signature distinguishes normal tissues of sporadic and radiation-induced papillary thyroid carcinomas. Br J Cancer 2012; 107(6): 994-1000. doi: 10.1038/bjc.2012.302. [PMID: 22828612]

[12] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[13] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[14] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[15] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[16] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[17] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[18] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[19] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[20] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[21] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[22] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[23] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[24] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

[25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[26] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[27] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

codex
已发现一处关键统计问题：回复信和修订稿均用基因数计算的事后功效来断言患者样本量充足；这两者不能直接等同。我正在核对作者材料、表格引用和原始意见的可追溯性。
exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='../04_author_documents/Authors_CV_and_degrees.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
for t in d.tables:
 for row in t.rows:
  print(' | '.join(c.text.replace('\\n','; ') for c in row.cells))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc "find .. -maxdepth 3 -type f | rg -i 'notice|editor|decision|comment|scrutiny|review|letter|verification'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc 'cat ../04_author_documents/10_build_author_docs.py' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1276ms:
Author CVs, Contact Details and Academic Degrees
Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer" (Combinatorial Chemistry & High Throughput Screening).
Note: "Closed/previous email" lists any earlier email address previously used for scholarly correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.
Summary of Authors and Highest Academic Degrees
Curriculum Vitae - Tao Li
Full name: Tao Li
Affiliation and department: Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China
Current (working) email address: litaoacu@163.com
Closed / previous email address(es): 1277713209@qq.com (closed)
ORCID iD: 0009-0005-0690-8524
Highest academic degree: MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)
Role in this manuscript: Co-first author: data collection; data curation; formal analysis
List of publications:
1. Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)
2. Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn's disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.
3. Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.
4. Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)
5. [Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.
6. [Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.
Curriculum Vitae - Jiacai Li
Full name: Jiacai Li
Affiliation and department: Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China
Current (working) email address: lijc@sumhs.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0002-1617-1176
Highest academic degree: MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)
Role in this manuscript: Co-first author: supervision; writing - review and editing
Brief profile: Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.
Research projects:
1. Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.
2. Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.
List of publications:
1. Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.
2. Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.
3. Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.
4. Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)
5. Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)
6. Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)
7. Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)
8. Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)
9. Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)
10. Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)
11. Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)
12. Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)
13. Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)
14. Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)
Curriculum Vitae - Yajie Ding
Full name: Yajie Ding
Affiliation and department: Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China
Current (working) email address: dingyajie2018@163.com
Closed / previous email address(es): None
ORCID iD: 0000-0002-1376-7636
Highest academic degree: PhD
Role in this manuscript: Co-first author: data curation; writing - review and editing
List of publications:
1. Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.
Curriculum Vitae - Zhiyu Luo
Full name: Zhiyu Luo
Affiliation and department: Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China
Current (working) email address: luozhy88@gmail.com
Closed / previous email address(es): 479321347@qq.com (closed)
ORCID iD: 0000-0002-5816-9349
Highest academic degree: PhD
Role in this manuscript: Formal analysis
List of publications:
1. Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.
2. Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)
3. Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.
4. Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.
5. Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer's disease and aging mice. Fundamental Research 2023; 3(3): 469-478.
6. Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).
7. [Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.
Curriculum Vitae - Xing Zhang
Full name: Xing Zhang
Affiliation and department: Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Current (working) email address: zhangxing2012@shutcm.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0003-1643-6362
Highest academic degree: PhD
Role in this manuscript: Corresponding author: data curation; writing - review and editing
List of publications:
1. Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.
2. Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.
3. Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.
4. Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.
5. Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.
6. Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.
7. Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.
Author | Affiliation | Email (current) | Highest academic degree | ORCID iD
Tao Li | Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China | litaoacu@163.com | MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019) | 0009-0005-0690-8524
Jiacai Li | Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China | lijc@sumhs.edu.cn | MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021) | 0000-0002-1617-1176
Yajie Ding | Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China | dingyajie2018@163.com | PhD | 0000-0002-1376-7636
Zhiyu Luo | Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China | luozhy88@gmail.com | PhD | 0000-0002-5816-9349
Xing Zhang | Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China | zhangxing2012@shutcm.edu.cn | PhD | 0000-0003-1643-6362

 succeeded in 1275ms:
#!/usr/bin/env python3
"""Generate author CV templates + degree summary for CCHTS (Bentham) request."""
from pathlib import Path
from docx import Document
from docx.shared import Pt

REV = Path(__file__).parent
AUTHORS = [
    dict(name='Tao Li', aff='Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China',
         email='litaoacu@163.com', email_prev='1277713209@qq.com (closed)', orcid='0009-0005-0690-8524', degree='MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)',
         role='Co-first author: data collection; data curation; formal analysis',
         publications=[
            'Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)',
            'Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn\'s disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.',
            'Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.',
            'Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)',
            '[Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.',
            '[Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.',
         ]),
    dict(name='Jiacai Li', aff='Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China',
         email='lijc@sumhs.edu.cn', email_prev='None', orcid='0000-0002-1617-1176', degree='MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         role='Co-first author: supervision; writing - review and editing',
         profile='Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.',
         projects=[
            'Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.',
            'Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.',
         ],
         publications=[
            'Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.',
            'Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.',
            'Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.',
            'Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)',
            'Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)',
            'Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)',
            'Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)',
            'Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)',
            'Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)',
            'Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)',
            'Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)',
            'Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)',
            'Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)',
            'Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)',
         ]),
    dict(name='Yajie Ding', aff='Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China',
         email='dingyajie2018@163.com', email_prev='None', orcid='0000-0002-1376-7636', degree='PhD',
         role='Co-first author: data curation; writing - review and editing',
         publications=[
            'Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.',
         ]),
    dict(name='Zhiyu Luo', aff='Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China',
         email='luozhy88@gmail.com', email_prev='479321347@qq.com (closed)', orcid='0000-0002-5816-9349', degree='PhD',
         role='Formal analysis',
         publications=[
            'Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.',
            'Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)',
            'Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.',
            'Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.',
            'Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer\'s disease and aging mice. Fundamental Research 2023; 3(3): 469-478.',
            'Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).',
            '[Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.',
         ]),
    dict(name='Xing Zhang', aff='Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China',
         email='zhangxing2012@shutcm.edu.cn', email_prev='None', orcid='0000-0003-1643-6362', degree='PhD',
         role='Corresponding author: data curation; writing - review and editing',
         publications=[
            'Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.',
            'Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.',
            'Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.',
            'Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.',
            'Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.',
            'Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.',
            'Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.',
         ]),
]

doc = Document()
doc.add_heading('Author CVs, Contact Details and Academic Degrees', 0)
p = doc.add_paragraph('Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome '
                      'validation of core herbs selected from Xiao Ying Tang in thyroid cancer" '
                      '(Combinatorial Chemistry & High Throughput Screening).')
p.runs[0].font.size = Pt(10)
doc.add_paragraph('Note: "Closed/previous email" lists any earlier email address previously used for scholarly '
                  'correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.')

# summary table
doc.add_heading('Summary of Authors and Highest Academic Degrees', 1)
t = doc.add_table(rows=1, cols=5)
t.style = 'Table Grid'
hdr = t.rows[0].cells
for i, htxt in enumerate(['Author', 'Affiliation', 'Email (current)', 'Highest academic degree', 'ORCID iD']):
    hdr[i].text = htxt
    hdr[i].paragraphs[0].runs[0].font.bold = True
for a in AUTHORS:
    row = t.add_row().cells
    row[0].text = a['name']
    row[1].text = a['aff']
    row[2].text = a['email'] or '[TO COMPLETE]'
    row[3].text = a['degree']
    row[4].text = a['orcid']

doc.add_page_break()
for a in AUTHORS:
    doc.add_heading(f"Curriculum Vitae - {a['name']}", 1)
    for label, val in [
        ('Full name', a['name']),
        ('Affiliation and department', a['aff']),
        ('Current (working) email address', a['email'] or '[TO COMPLETE]'),
        ('Closed / previous email address(es)', a['email_prev'] or '[TO COMPLETE - or state "None"]'),
        ('ORCID iD', a['orcid']),
        ('Highest academic degree', a['degree']),
        ('Role in this manuscript', a['role']),
    ]:
        para = doc.add_paragraph()
        para.add_run(label + ': ').bold = True
        para.add_run(val)
    if a.get('profile'):
        para = doc.add_paragraph()
        para.add_run('Brief profile: ').bold = True
        para.add_run(a['profile'])
    if a.get('projects'):
        doc.add_paragraph('Research projects:').runs[0].bold = True
        for i, prj in enumerate(a['projects'], 1):
            doc.add_paragraph(f'{i}. {prj}')
    doc.add_paragraph('List of publications:').runs[0].bold = True
    pubs = a.get('publications')
    if pubs:
        for i, pub in enumerate(pubs, 1):
            doc.add_paragraph(f'{i}. {pub}')
    else:
        doc.add_paragraph('[TO COMPLETE - numbered list of publications, most recent first; include full citation '
                          'with author list, title, journal, year, volume, pages and DOI where available]')
    doc.add_paragraph('')
doc.save(REV / 'Authors_CV_and_degrees.docx')
print('CV document written')

 succeeded in 1276ms:
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_28_reviewer_check.py
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

exec
/bin/bash -lc "rg -n 'red|highlight|revision|color|FF0000' ../01_revised_manuscript/10_build_manuscript.py && python - <<'PY'
from docx import Document
for p in ['../01_revised_manuscript/01_Manuscript_EN_revised.docx','../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(p); runs=[r for x in d.paragraphs for r in x.runs if r.text.strip()]; from collections import Counter
 print(p,len(runs),Counter(str(r.font.color.rgb) for r in runs))
PY
rg -n 'power|post.hoc|0.99' ../00_script" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 exited 1 in 5147ms:
2:"""Build clean and red-highlighted revised manuscript DOCX for CCHTS resubmission."""
6:from docx.shared import RGBColor
14:# Paragraph-level red highlighting of every paragraph touched by this revision.
30:    'redox regulation in thyroid cancer [18]',                      # discussion renumber
46:            run.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
48:doc.save(here / '02_Manuscript_EN_revised_highlighted.docx')
49:print(f'highlighted paragraphs: {n}')
../01_revised_manuscript/01_Manuscript_EN_revised.docx 166 Counter({'None': 166})
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx 166 Counter({'None': 108, 'C00000': 58})

codex
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
tokens used
31,433
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
```
# Codex 评审意见（2026-11-13 19:31:41）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4aa-6091-78b2-9250-0058d4fe4377
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。Second-round confirmation review of this editorial response letter (journal: Combinatorial Chemistry & High Throughput Screening, Bentham Science; manuscript MPS-CCHTS-2026-18). First round flagged: overreaching power claim ('therefore statistically sufficient'), percentages without denominator, 'T. Liu' characterization, and absolute phrasing 'mandatory/cannot be replaced'. Fixes: point 6 now uses conditional post-hoc wording; point 7 states the editor's percentages are against 25 references and gives new counts 2/27 and 5/27; the T. Liu note explains the editor's name-initial matching and that first authors are Gilson and Huang; 'mandatory' replaced with 'official citation versions designated by the resource publishers'; new point 9 documents the title mismatch between portal record and title page. Verify the letter is accurate, internally consistent, and professionally worded. Final PASS/FAIL.
codex
我会核对回复信与当前目录内可见的证据，重点复查首轮标出的四项修改、题名不一致的处理，以及所有数字和措辞是否能由文件支持。
exec
/bin/bash -lc "rg --files -g '"'!.*'"'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 520ms:
Response_letter_MPS-CCHTS-2026-18.md
Response_letter_MPS-CCHTS-2026-18.md.codex_review.md
Response_letter_MPS-CCHTS-2026-18.docx

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md Response_letter_MPS-CCHTS-2026-18.md.codex_review.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1291ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title (manuscript title page):** Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05). This describes the power of the gene-count-based over-representation tests as analysed; it is not an a priori justification of the patient sample size, and we now state explicitly in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested. (The editor's percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)

- **Same-author-group (T. Liu) citations, previously 3 of 25 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor's screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%):** reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); these are the versions the resource publishers ask users to cite, and no equivalent alternatives in other journals exist for them. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as `reference_verification.csv`).

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

## 9. Title consistency between the portal record and the manuscript

For completeness, we note that the title shown in the MPS record ("Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer") differs slightly from the title on the manuscript title page ("Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma"). The title-page version is the definitive one; we would be grateful if the portal record could be aligned to it (or we will align the portal entry ourselves at resubmission).

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Codex 评审意见（2026-11-13 19:20:27）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-71b1-97f8-cf0cfb8a63c7
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 Response_letter_MPS-CCHTS-2026-18.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 编辑部初审意见(MPS-CCHTS-2026-18)的逐条回复信，本轮为Codex第三次终审。请对照上级目录../01_revised_manuscript/01_Manuscript_EN_revised.md核查：①回复信中每一项承诺是否已在修订稿中真实落实（摘要Discussion段、T01-T39全部正文引用、post hoc功效说明、ORCID行、全部作者邮箱、文献删减与新增、完整文献格式）；②引用百分比数字(12%→7.4%, 24%→18.5%)与27篇总数是否自洽；③回复信措辞是否专业、有无对编辑部过度承诺或表述失实之处（特别是CV与ORCID部分——CV在../04_author_documents/Authors_CV_and_degrees.docx，由脚本10_build_author_docs.py生成）；④有无遗漏编辑部原始要求未回应。请给出逐条问题清单和三档判定。
codex
我会逐条核对回复信、修订稿、编辑部原始意见及可见附件，重点核实承诺是否落实、数字是否一致，以及作者资料和参考文献的实际状态。
exec
/bin/bash -lc 'ls -la && rg --files .. | head -160' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1952ms:
total 32
drwxrwxr-x 6 zhiyu zhiyu  4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu  4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu    40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 14225 Nov 13 09:14 Response_letter_MPS-CCHTS-2026-18.docx
-rw-rw-r-- 1 zhiyu zhiyu  6677 Nov 13 09:13 Response_letter_MPS-CCHTS-2026-18.md
../01_revised_manuscript/10_build_manuscript.py
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx
../01_revised_manuscript/01_Manuscript_EN_revised.docx
../01_revised_manuscript/figures/Supplementary_Figure_S3_GSE33630.png
../01_revised_manuscript/figures/Figure_1_workflow.png
../01_revised_manuscript/figures/Figure_2_GO.png
../01_revised_manuscript/figures/Figure_4_GSE60542.png
../01_revised_manuscript/figures/Figure_3_KEGG.png
../01_revised_manuscript/figures/Graphical_Abstract.png
../01_revised_manuscript/figures/Supplementary_Figure_S2_docking.png
../01_revised_manuscript/figures/Supplementary_Figure_S1_gene_overlap.png
../01_revised_manuscript/01_Manuscript_EN_revised.md
../05_reference_revision/reference_revision_summary.md
../00_README.txt
../00_script/GSE33630_04_metadata.py
../00_script/audit_20261024_recheck.py
../00_script/audit_20261027_final.py
../00_script/GSE33630_15_make_replication_figure.py
../00_script/GSE33630_07_download_verified.py
../00_script/GSE60542_28_reviewer_check.py
../00_script/audit_20261023_recheck.py
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_01_run_analysis.R
../00_script/GSE60542_25_make_figure5.py
../00_script/GSE33630_01_download.py
../00_script/README.md
../00_script/revision_20_rebuild_figures.py
../00_script/audit_20261024_statistical_audit.py
../00_script/GSE33630_09_run_paired_analysis.R
../00_script/GSE60542_16_download_chunks.py
../00_script/GSE60542_17_resume_missing.py
../00_script/GSE60542_18_finalize_download.py
../04_author_documents/10_build_author_docs.py
../04_author_documents/Authors_CV_and_degrees.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../06_resubmitted_unchanged_files/06_Supplementary_Figures.docx
../06_resubmitted_unchanged_files/05_Supplementary_Tables.xlsx
../03_figure_source_files/vector_pdfs/Graphical_Abstract.pdf
../03_figure_source_files/vector_pdfs/Figure_2_GO.pdf
../03_figure_source_files/vector_pdfs/Figure_4_GSE60542.pdf
../03_figure_source_files/vector_pdfs/Figure_3_KEGG.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S3_GSE33630.pdf
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S2_docking.png
../03_figure_source_files/vector_pdfs/Graphical_Abstract.svg
../03_figure_source_files/vector_pdfs/Supplementary_Figure_S1_gene_overlap.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.pdf
../03_figure_source_files/vector_pdfs/Figure_1_workflow.svg
../03_figure_source_files/Figures_editable_sources.pptx
../03_figure_source_files/scripts/15_make_replication_figure.py
../03_figure_source_files/scripts/20_rebuild_figures.py
../03_figure_source_files/scripts/20261025_make_figure5.py
../03_figure_source_files/scripts/Figure_1_workflow.gv
../03_figure_source_files/scripts/Graphical_Abstract.gv
../03_figure_source_files/source_data/Figure2_source_T04.csv
../03_figure_source_files/source_data/FigureS1_source_T01.csv
../03_figure_source_files/source_data/Figure3_source_T05.csv

exec
/bin/bash -lc 'cat Response_letter_MPS-CCHTS-2026-18.md && cat ../05_reference_revision/reference_revision_summary.md && cat ../00_README.txt' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 2060ms:
# Response Letter

**Reference No.:** MPS-CCHTS-2026-18
**Title:** Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer
**Journal:** Combinatorial Chemistry & High Throughput Screening
**Corresponding author:** Xing Zhang, zhangxing2012@shutcm.edu.cn

Dear Dr. Yaqoob,

Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (`02_Manuscript_EN_revised_highlighted.docx`) is submitted together with the clean revised file (`01_Manuscript_EN_revised.docx`).

## 1. ORCID iDs (Content Verification)

The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.

## 2. Updated CVs, publications, affiliations, email addresses and academic degrees

We enclose the updated CVs of all authors (`Authors_CV_and_degrees.docx`), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.

## 3. Figure quality and editable source files

We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (`Figures_editable_sources.pptx`, PowerPoint), together with:

- vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
- vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
- the source script and vector PDF for Supplementary Figure S3;
- Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.

No BioRender images are used in this manuscript.

## 4. Abstract structure (Discussion heading)

A **Discussion** section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.

## 5. In-text citations for all tables, including supplementary tables

Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.

## 6. Cohort sizes and statistical sufficiency for the enrichment tests

We agree that no formal a priori power calculation was included. We have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed), and at the observed odds ratios (1.59–3.05) the eight candidate-set tests each had a post hoc power above 99% at α = 0.05 (two-proportion z approximation). The included cohort sizes are therefore statistically sufficient for these enrichment tests; we additionally note in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.

## 7. Reference list: same-author-group citations, single-journal concentration, and completeness

We have revised the reference list as requested:

- **Same-author-group (T. Liu) citations, previously 3 (12%):** the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 (7.4%). The two remaining papers are the canonical, database-mandated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors). Neither is a self-citation by the author group of this manuscript.
- **Single-journal (Nucleic Acids Res) concentration, previously 6 (24%):** reduced to 5 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citable versions required by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); they are the mandatory citations for the databases and software used and cannot be replaced with equivalent citations in other journals. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023).
- **Completeness:** every reference now contains the complete author list (no "et al."), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation.

## 8. Highlighting of revisions

All revisions in the resubmitted manuscript are highlighted in red in `02_Manuscript_EN_revised_highlighted.docx`, and each point above identifies where the change was made.

We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.

Sincerely,

Xing Zhang, on behalf of all authors
Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375
# Reference List Revision Summary (MPS-CCHTS-2026-18)

## Diversity metrics

| Issue (editor's checklist) | Before | After | Action |
|---|---|---|---|
| Same-author-group citations (T. Liu: old refs 6, 18, 22) | 3 (12%) | 2 (7.4%) | Removed old ref 22 (Cao et al., J Ethnopharmacol 2024) as non-essential contextual citation; remaining two are canonical resource/structure papers, not self-citations |
| Single-journal concentration (Nucleic Acids Res: old refs 5, 6, 7, 8, 12, 15) | 6 (24%) | 5 (18.5%) | Removed old ref 15 (RCSB PDB 2021); the two PDB structures are now cited as RCSB PDB entries 6UNI/9AYG. Remaining five are the official mandated citations for PubChem, BindingDB, BATMAN-TCM 2.0, IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma |

## Removed references

| Old no. | Reference | Reason |
|---|---|---|
| 15 | Burley SK, et al. RCSB Protein Data Bank. Nucleic Acids Res 2021;49(D1):D437-D451 | Reduces single-journal concentration; structures now cited as RCSB PDB entries 6UNI and 9AYG |
| 22 | Cao W, Yuan F, Liu T, Yin R. Network pharmacology ... β-sitosterol ... Polygonatum cyrtonema. J Ethnopharmacol 2024;328:117900 | Non-essential contextual citation; reduces same-author-group (T. Liu) clustering |

## Added references

| New no. | Reference | Where cited |
|---|---|---|
| 25 | Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x | Methods: BH-adjusted differential expression; BH correction in enrichment |
| 26 | McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010;11(2):242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884] | Methods: fRMA-normalised GSE60542 matrix |
| 27 | R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/ | Methods: R 4.3.1 analysis environment |

## Completeness reformat

Every retained reference was reformatted to the complete form: full author list (no "et al."), full title,
journal name, year, volume(issue), pagination or article number, DOI (where available) and PMID. Metadata were
verified against Europe PMC PubMed records (see the reference_verification.csv in the 2026-10-27 final-review
folder of this project).

## Renumbering map (old → new)

Old references 1–14 keep numbers 1–14. Old 16→15, 17→16, 18→17, 19→18, 20→19, 21→20, 23→21, 24→22,
25→23, 26→24. Old 15 and 22 removed; new 25–27 appended. In-text citations were updated accordingly:

- Methods docking paragraph: "[14, 15]" → "[14]" (Open Babel) + RCSB PDB entries; "[15, 18]" → "[17]"
- Discussion: redox "[19]"→"[18]"; TRPC1 "[20]"→"[19]"; β-sitosterol context "[22]" removed, "[23]"→"[21]";
  Wnt/Nrf2 "[24, 25]"→"[22, 23]"; TCGA "[26]"→"[24]"
Revision package for Bentham Science initial-scrutiny notice
===========================================================
Manuscript: MPS-CCHTS-2026-18
"Network pharmacology and independent transcriptome validation of core herbs
selected from Xiao Ying Tang in thyroid cancer"
Journal: Combinatorial Chemistry & High Throughput Screening (CCHTS)
Notice date: 10 Nov 2026; reply deadline: 5 days
Prepared: 2026-11-13

Folder contents
---------------
00_script/
  README.md + 17 个分析脚本        文章分析代码汇总：GEO 下载、配对 limma 差异表达、
                                         候选集 Fisher 富集检验、跨队列验证、图形生成、
                                         统计审计/复核（原文件分散在各支持文件夹，此处为汇总副本）

01_revised_manuscript/
  01_Manuscript_EN_revised.md            authoritative editable source of the revised manuscript
  01_Manuscript_EN_revised.docx          clean revised manuscript (submit this)
  02_Manuscript_EN_revised_highlighted.docx
                                         same manuscript with every revision in red
                                         (submit alongside, for the editor's re-evaluation)
  10_build_manuscript.py                 rebuilds both DOCX files from the .md
  figures/                               figure images referenced by the manuscript

02_response_letter/
  Response_letter_MPS-CCHTS-2026-18.md / .docx
                                         point-by-point reply to the editorial office

03_figure_source_files/
  Figures_editable_sources.pptx          all figures + graphical abstract, one per slide
                                         (editable format requested by the journal)
  vector_pdfs/                           vector (editable) PDF/SVG of every figure
  scripts/                               graphviz (.gv) and python plotting sources
  source_data/                           CSV source data used to rebuild Figures 2, 3 and S1

04_author_documents/
  Authors_CV_and_degrees.docx            per-author CVs + degree summary
                                         *** REQUIRES AUTHOR INPUT: every [TO COMPLETE]
                                         placeholder (highest degree, publication lists,
                                         current/closed emails, ORCID iDs) must be filled
                                         before returning to the journal ***

05_reference_revision/
  reference_revision_summary.md          what was removed/added/reformatted in the reference
                                         list, with the old-to-new renumbering map

06_resubmitted_unchanged_files/
  05_Supplementary_Tables.xlsx           supplementary tables T01-T39 (unchanged)
  06_Supplementary_Figures.docx          supplementary figures S1-S3 with legends (unchanged)

Actions still required from the authors
---------------------------------------
1. Review 04_author_documents/Authors_CV_and_degrees.docx once (all degrees, emails,
   ORCID iDs, publication lists and projects are now filled in; closed/previous emails
   are marked "None" where the authors reported none).
2. Make sure the same ORCID iDs are entered in the MPS portal (the editorial office
   reported the portal iDs "do not display your author details" - unregistered or mistyped
   iDs will not resolve at orcid.org).
3. Check the highlighted manuscript once in Word; then upload the clean version, the
   highlighted version, this response letter, the CV file and the figure source files
   to https://benthamscience.manuscriptpoint.com/ under MPS-CCHTS-2026-18.

What was changed in the manuscript (all highlighted in red in the marked copy)
-----------------------------------------------------------------------------
- Title page: ORCID iD line added for all five authors (registered iDs supplied by the
  authors), and the contact-details line now lists a valid email address for every co-author.
- Abstract: new "Discussion:" section added between Results and Conclusion.
- Materials and Methods:
  * in-text citations for supplementary tables added (T02, T10-T13, T18-T22, T30-T31, T34-T38)
  * new citations added: Benjamini & Hochberg 1995 [25], McCall fRMA 2010 [26], R Core Team 2023 [27]
  * cohort-size / statistical-sufficiency clarification added (post hoc power >99% for all
    eight candidate-set Fisher tests at the observed odds ratios)
  * docking paragraph now cites the two PDB structures (6UNI, 9AYG) as RCSB PDB entries
- Results: in-text citations added for supplementary tables T01, T03-T05, T07-T09, T14-T17,
  T20, T23-T27, T32-T33 and T06.
- Discussion: one sentence added on cohort size vs. post hoc power; contextual citation to
  Cao et al. 2024 removed; citation numbers renumbered.
- Supportive/Supplementary Material: sentence-by-sentence in-text citation of every table
  T01-T39.
- References: 26 -> 27 references. Removed: RCSB PDB 2021 (NAR) and Cao et al. 2024 (T. Liu
  cluster). Added: Benjamini & Hochberg 1995, McCall et al. 2010, R Core Team 2023. All
  references now carry complete author lists, issues, pagination and DOIs. Nucleic Acids Res
  share 24% -> 18.5%; T. Liu citations 12% -> 7.4%.

Note: the supplementary tables and supplementary figures (folder 06_resubmitted_unchanged_files)
are unchanged from the previous package (20261027_26_latest_submission) and are resubmitted as-is;
the rebuilt figure images in 01_revised_manuscript/figures/ replace the corresponding PNGs
in 09_figures/ of that package.

exec
/bin/bash -lc 'cat ../01_revised_manuscript/01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1421ms:
# Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma

Running title: Xiao Ying Tang Gene Associations in Papillary Thyroid Carcinoma

Tao Li^1^\*, Jiacai Li^2^\*, Yajie Ding^3^\*, Zhiyu Luo^4^, Xing Zhang^5^

ORCID iDs: Tao Li, 0009-0005-0690-8524; Jiacai Li, 0000-0002-1617-1176; Yajie Ding, 0000-0002-1376-7636; Zhiyu Luo, 0000-0002-5816-9349; Xing Zhang, 0000-0003-1643-6362.

^1^Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China.

^2^Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China.

^3^Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai, China.

^4^Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China.

^5^Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China.

\*Tao Li, Jiacai Li, and Yajie Ding contributed equally to this work and share first authorship.

Correspondence: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Tel: 021-20256375; Email: zhangxing2012@shutcm.edu.cn

Additional author contact details: Tao Li, Email: litaoacu@163.com; Jiacai Li, Email: lijc@sumhs.edu.cn; Yajie Ding, Email: dingyajie2018@163.com; Zhiyu Luo, Email: luozhy88@gmail.com.

# Abstract

**Objective:** To assess whether genes associated with selected Xiao Ying Tang herbs are enriched among genes altered in papillary thyroid carcinoma.

**Methods:** Compound-associated genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao were intersected with a GeneCards disease list and analysed for functional enrichment. Paired limma models assessed tumour and non-tumoral thyroid tissue from 24 patients in GSE60542 and 44 in GSE33630. Differential expression required Benjamini–Hochberg-adjusted P <0.05 and |log2 fold change| ≥1. Candidate-set enrichment was tested against all measured genes and the disease-associated subset.

**Results:** Disease intersections contained 1,595, 78 and 842 genes for Xiao Ying Tang, Zhe Bei Mu and Xia Ku Cao, respectively. Among 20,848 measured genes, 666 and 745 met the differential-expression criteria in the two cohorts. Xiao Ying Tang and Xia Ku Cao candidates were enriched in both: disease-restricted odds ratios were 1.80 and 2.08 in GSE60542 and 1.59 and 1.80 in GSE33630 (all adjusted P <0.001). Of the 666 initial findings, 536 met the same criteria with concordant direction in GSE33630, including 83 Xiao Ying Tang candidates. Zhe Bei Mu was not significantly enriched. POLB, CACNA1H and CYP3A4 met the combined criteria in neither cohort.

**Discussion:** The findings indicate that the database-derived gene sets of Xiao Ying Tang and Xia Ku Cao are reproducibly associated with the papillary thyroid carcinoma expression signature, and they identify thyroid-differentiation genes such as DIO1 and TPO, together with 81 further replicated candidates, as priorities for functional study. Because the design is observational and database-driven, the results do not by themselves demonstrate treatment effects, target engagement or clinical benefit.

**Conclusion:** The selected Xiao Ying Tang and Xia Ku Cao gene sets showed reproducible associations with tumour expression. These findings identify candidates for functional testing; treatment response was not assessed.

**Keywords:** Xiao Ying Tang; network pharmacology; papillary thyroid carcinoma; transcriptome; molecular docking; traditional Chinese medicine; differential expression; beta-sitosterol.

# 1. Introduction

Thyroid cancers differ in their molecular features and clinical course [1]. Established management of differentiated thyroid cancer includes surgery, radioactive iodine for selected patients and thyroid hormone management [2]. Persistent or treatment-resistant disease has prompted investigation of additional therapeutic approaches. Their biological rationale needs to be assessed within a defined tumour subtype because the molecular drivers differ across thyroid malignancies [3].

Network pharmacology offers a way to connect herbal constituents with genes and biological processes. The approach is most useful for generating testable hypotheses, although the gene sets it produces are sensitive to database coverage and to how predicted interactions are handled. An external tumour-expression dataset can then show whether those genes are actually altered in disease tissue, even though it cannot say whether they respond to herbal treatment.

We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.

# 2. Materials and Methods

The analysis brought together herb–compound and compound–gene data, functional enrichment, paired tumour-expression profiles and exploratory molecular docking; Figure 1 summarises the overall workflow.

![](figures/Figure_1_workflow.png)

**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).

Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).

The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.

Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.

# 3. Results

The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.


GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.

![](figures/Figure_2_GO.png){height=8.4in}

**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.

KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).

![](figures/Figure_3_KEGG.png)

**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.

**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.

![](figures/Figure_4_GSE60542.png)

**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.

GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.

Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.

β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.

Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.


# 4. Discussion

XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.

Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.

# 5. Conclusion

XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.

# List of Abbreviations

CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.

# Ethics Approval and Consent to Participate

This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.

# Human and Animal Rights

No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.

# Consent for Publication

Not applicable.

# Availability of Data and Materials

Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.

# Funding

This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.

# Conflict of Interest

Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.

# Acknowledgements

Declared none.

# Author Contributions

Tao Li: Data collection; data curation; formal analysis. Jiacai Li: Supervision; writing – review and editing. Yajie Ding: Data curation; writing – review and editing. Zhiyu Luo: Formal analysis. Xing Zhang: Data curation; writing – review and editing. All authors have reviewed and approved the final manuscript.

# Supportive/Supplementary Material

Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.

# References

[1] Cabanillas ME, McFadden DG, Durante C. Thyroid cancer. Lancet 2016; 388(10061): 2783-2795. doi: 10.1016/s0140-6736(16)30172-6. [PMID: 27240885]

[2] Haugen BR, Alexander EK, Bible KC, Doherty GM, Mandel SJ, Nikiforov YE, Pacini F, Randolph GW, Sawka AM, Schlumberger M, Schuff KG, Sherman SI, Sosa JA, Steward DL, Tuttle RM, Wartofsky L. 2015 American Thyroid Association Management Guidelines for Adult Patients with Thyroid Nodules and Differentiated Thyroid Cancer: The American Thyroid Association Guidelines Task Force on Thyroid Nodules and Differentiated Thyroid Cancer. Thyroid 2016; 26(1): 1-133. doi: 10.1089/thy.2015.0020. [PMID: 26462967]

[3] Xing M. Molecular pathogenesis and mechanisms of thyroid cancer. Nat Rev Cancer 2013; 13(3): 184-199. doi: 10.1038/nrc3431. [PMID: 23429735]

[4] Ru J, Li P, Wang J, Zhou W, Li B, Huang C, Li P, Guo Z, Tao W, Yang Y, Xu X, Li Y, Wang Y, Yang L. TCMSP: a database of systems pharmacology for drug discovery from herbal medicines. J Cheminform 2014; 6: 13. doi: 10.1186/1758-2946-6-13. [PMID: 24735618]

[5] Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B, Zaslavsky L, Zhang J, Bolton EE. PubChem 2023 update. Nucleic Acids Res 2023; 51(D1): D1373-D1380. doi: 10.1093/nar/gkac956. [PMID: 36305812]

[6] Gilson MK, Liu T, Baitaluk M, Nicola G, Hwang L, Chong J. BindingDB in 2015: A public database for medicinal chemistry, computational chemistry and systems pharmacology. Nucleic Acids Res 2016; 44(D1): D1045-D1053. doi: 10.1093/nar/gkv1072. [PMID: 26481362]

[7] Kong X, Liu C, Zhang Z, Cheng M, Mei Z, Li X, Liu P, Diao L, Ma Y, Jiang P, Kong X, Nie S, Guo Y, Wang Z, Zhang X, Wang Y, Tang L, Guo S, Liu Z, Li D. BATMAN-TCM 2.0: an enhanced integrative database for known and predicted interactions between traditional Chinese medicine ingredients and target proteins. Nucleic Acids Res 2024; 52(D1): D1110-D1120. doi: 10.1093/nar/gkad926. [PMID: 37904598]

[8] Harding SD, Armstrong JF, Faccenda E, Southan C, Alexander SPH, Davenport AP, Spedding M, Davies JA. The IUPHAR/BPS Guide to PHARMACOLOGY in 2024. Nucleic Acids Res 2024; 52(D1): D1438-D1449. doi: 10.1093/nar/gkad944. [PMID: 37897341]

[9] Safran M, Dalah I, Alexander J, Rosen N, Iny Stein T, Shmoish M, Nativ N, Bahir I, Doniger T, Krug H, Sirota-Madi A, Olender T, Golan Y, Stelzer G, Harel A, Lancet D. GeneCards Version 3: the human gene integrator. Database (Oxford) 2010; 2010: baq020. doi: 10.1093/database/baq020. [PMID: 20689021]

[10] Tarabichi M, Saiselet M, Trésallet C, Hoang C, Larsimont D, Andry G, Maenhaut C, Detours V. Revisiting the transcriptional analysis of primary tumours and associated nodal metastases with enhanced biological and statistical controls: application to thyroid cancer. Br J Cancer 2015; 112(10): 1665-1674. doi: 10.1038/bjc.2014.665. [PMID: 25965298]

[11] Dom G, Tarabichi M, Unger K, Thomas G, Oczko-Wojciechowska M, Bogdanova T, Jarzab B, Dumont JE, Detours V, Maenhaut C. A gene expression signature distinguishes normal tissues of sporadic and radiation-induced papillary thyroid carcinomas. Br J Cancer 2012; 107(6): 994-1000. doi: 10.1038/bjc.2012.302. [PMID: 22828612]

[12] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[13] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[14] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[15] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[16] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[17] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[18] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[19] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[20] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[21] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[22] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[23] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[24] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

[25] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[26] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[27] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

codex
已发现一处关键统计问题：回复信和修订稿均用基因数计算的事后功效来断言患者样本量充足；这两者不能直接等同。我正在核对作者材料、表格引用和原始意见的可追溯性。
exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='../04_author_documents/Authors_CV_and_degrees.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
for t in d.tables:
 for row in t.rows:
  print(' | '.join(c.text.replace('\\n','; ') for c in row.cells))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc "find .. -maxdepth 3 -type f | rg -i 'notice|editor|decision|comment|scrutiny|review|letter|verification'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
exec
/bin/bash -lc 'cat ../04_author_documents/10_build_author_docs.py' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1276ms:
Author CVs, Contact Details and Academic Degrees
Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer" (Combinatorial Chemistry & High Throughput Screening).
Note: "Closed/previous email" lists any earlier email address previously used for scholarly correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.
Summary of Authors and Highest Academic Degrees
Curriculum Vitae - Tao Li
Full name: Tao Li
Affiliation and department: Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China
Current (working) email address: litaoacu@163.com
Closed / previous email address(es): 1277713209@qq.com (closed)
ORCID iD: 0009-0005-0690-8524
Highest academic degree: MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)
Role in this manuscript: Co-first author: data collection; data curation; formal analysis
List of publications:
1. Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)
2. Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn's disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.
3. Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.
4. Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)
5. [Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.
6. [Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.
Curriculum Vitae - Jiacai Li
Full name: Jiacai Li
Affiliation and department: Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China
Current (working) email address: lijc@sumhs.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0002-1617-1176
Highest academic degree: MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)
Role in this manuscript: Co-first author: supervision; writing - review and editing
Brief profile: Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.
Research projects:
1. Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.
2. Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.
List of publications:
1. Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.
2. Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.
3. Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.
4. Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)
5. Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)
6. Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)
7. Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)
8. Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)
9. Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)
10. Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)
11. Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)
12. Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)
13. Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)
14. Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)
Curriculum Vitae - Yajie Ding
Full name: Yajie Ding
Affiliation and department: Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China
Current (working) email address: dingyajie2018@163.com
Closed / previous email address(es): None
ORCID iD: 0000-0002-1376-7636
Highest academic degree: PhD
Role in this manuscript: Co-first author: data curation; writing - review and editing
List of publications:
1. Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.
Curriculum Vitae - Zhiyu Luo
Full name: Zhiyu Luo
Affiliation and department: Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China
Current (working) email address: luozhy88@gmail.com
Closed / previous email address(es): 479321347@qq.com (closed)
ORCID iD: 0000-0002-5816-9349
Highest academic degree: PhD
Role in this manuscript: Formal analysis
List of publications:
1. Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.
2. Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)
3. Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.
4. Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.
5. Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer's disease and aging mice. Fundamental Research 2023; 3(3): 469-478.
6. Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).
7. [Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.
Curriculum Vitae - Xing Zhang
Full name: Xing Zhang
Affiliation and department: Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China
Current (working) email address: zhangxing2012@shutcm.edu.cn
Closed / previous email address(es): None
ORCID iD: 0000-0003-1643-6362
Highest academic degree: PhD
Role in this manuscript: Corresponding author: data curation; writing - review and editing
List of publications:
1. Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.
2. Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.
3. Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.
4. Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.
5. Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.
6. Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.
7. Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.
Author | Affiliation | Email (current) | Highest academic degree | ORCID iD
Tao Li | Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China | litaoacu@163.com | MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019) | 0009-0005-0690-8524
Jiacai Li | Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China | lijc@sumhs.edu.cn | MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021) | 0000-0002-1617-1176
Yajie Ding | Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China | dingyajie2018@163.com | PhD | 0000-0002-1376-7636
Zhiyu Luo | Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China | luozhy88@gmail.com | PhD | 0000-0002-5816-9349
Xing Zhang | Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China | zhangxing2012@shutcm.edu.cn | PhD | 0000-0003-1643-6362

 succeeded in 1275ms:
#!/usr/bin/env python3
"""Generate author CV templates + degree summary for CCHTS (Bentham) request."""
from pathlib import Path
from docx import Document
from docx.shared import Pt

REV = Path(__file__).parent
AUTHORS = [
    dict(name='Tao Li', aff='Department of Acupuncture and Moxibustion, Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China',
         email='litaoacu@163.com', email_prev='1277713209@qq.com (closed)', orcid='0009-0005-0690-8524', degree='MS (Master of Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)',
         role='Co-first author: data collection; data curation; formal analysis',
         publications=[
            'Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)',
            'Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn\'s disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.',
            'Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.',
            'Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)',
            '[Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.',
            '[Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.',
         ]),
    dict(name='Jiacai Li', aff='Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China',
         email='lijc@sumhs.edu.cn', email_prev='None', orcid='0000-0002-1617-1176', degree='MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         role='Co-first author: supervision; writing - review and editing',
         profile='Lecturer and attending physician, Shanghai University of Medicine & Health Sciences; course lead of Clinical Skills and Medical Practice Skills. Research interests: objectification of traditional Chinese medicine diagnostics and clinical research on metabolic diseases.',
         projects=[
            'Shanghai Research Center for the Theory of Education for Older Adults project (ZX0551-25), 2025.',
            'Policies and pathways for training interdisciplinary digital-health professionals in Shanghai in the context of the digital and intelligent transformation of healthcare (2025JZ02), 2025.',
         ],
         publications=[
            'Shi Y, Cui J, Li J, Bi Z, Li J, et al. Correlation analysis of data of tongue and pulse in patients with disease fatigue and sub-health fatigue. Inquiry 2022; 59: 469580211060781. doi: 10.1177/00469580211060781.',
            'Shi Y, Xu J, Li J, et al. A new approach of fatigue classification based on data of tongue and pulse with machine learning. Front Physiol 2022; 12: 708742. doi: 10.3389/fphys.2021.708742.',
            'Li J, Hu X, Li J, et al. A tongue features fusion approach to predicting prediabetes and diabetes with machine learning. J Biomed Inform 2021; 115: 103693. doi: 10.1016/j.jbi.2021.103693.',
            'Li J, Lyu Y. Application of the analogy method in the teaching of the peripheral nervous system in human anatomy. Basic Medical Education 2026; 28(7): 595-599. (in Chinese)',
            'Zhang H, Li J, Tang H. Exploration of social-practice education pathways in application-oriented medical universities based on competency orientation. Zhejiang Medical Education 2026; 25(3): 139-143. (in Chinese)',
            'Li J, Zhang H. Immersive on-site teaching through two-dimensional companion-style education: practical teaching exploration in the Practical Health Preservation of Traditional Chinese Medicine course of the senior college of Shanghai University of Medicine & Health Sciences. Career and Employment 2026; (6): 41-45. (in Chinese)',
            'Li J, Zhang H. Research progress in sub-health assessment based on modern four-diagnostic techniques of traditional Chinese medicine. Chinese Journal of Modern Distance Education of Traditional Chinese Medicine 2025; 23(16): 178-181. (in Chinese)',
            'Li J, Zhang H, Sun A, Wang G, Zhang X, Chen Y. Exploration and practice of the five-star teaching method in Clinical Skills. China Continuing Medical Education 2024; 16(20): 105-109. (in Chinese)',
            'Li J, Zhang H, Shen Y, Qin J. Application exploration of a digital-twin-based care system for older adults with dementia. China Digital Medicine 2023; 18(12): 64-67, 79. (in Chinese)',
            'Li J, Xu J, Tu L, Shi Y, Li J. Facial complexion characteristics of a population with hyperuricemia based on digital facial indicators. Chinese Journal of Basic Medicine in Traditional Chinese Medicine 2023; 29(10): 1696-1700. (in Chinese)',
            'Shi Y, Liu J, Li J, Bi Z, Li J, Hu X, Gong Y, Liu L, Xu J. Tongue and pulse diagnostic parameters of traditional Chinese medicine syndromes in non-small cell lung cancer. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(6): 3395-3400. (in Chinese)',
            'Li J, Tu L, Yao X, Cui J, Shi Y, Li J, Bi Z, Xu J. Facial complexion characteristics of healthy populations based on digital facial-diagnosis technology of traditional Chinese medicine. China Journal of Traditional Chinese Medicine and Pharmacy 2022; 37(1): 342-347. (in Chinese)',
            'Li J, Xu J, Tu L, Cui L, Shi Y, Li J, Qiu X. Analysis of objective tongue and pulse diagnostic indicators before and after acupuncture treatment for chronic low back pain. China Journal of Traditional Chinese Medicine and Pharmacy 2021; 36(9): 5182-5186. (in Chinese)',
            'Li J. Research and application of facial-complexion diagnostic technology in traditional Chinese medicine based on digital image indicators. Doctoral dissertation, Shanghai University of Traditional Chinese Medicine, 2021. (in Chinese)',
         ]),
    dict(name='Yajie Ding', aff='Department of Oncology, Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China',
         email='dingyajie2018@163.com', email_prev='None', orcid='0000-0002-1376-7636', degree='PhD',
         role='Co-first author: data curation; writing - review and editing',
         publications=[
            'Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.',
         ]),
    dict(name='Zhiyu Luo', aff='Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China',
         email='luozhy88@gmail.com', email_prev='479321347@qq.com (closed)', orcid='0000-0002-5816-9349', degree='PhD',
         role='Formal analysis',
         publications=[
            'Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.',
            'Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)',
            'Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.',
            'Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.',
            'Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer\'s disease and aging mice. Fundamental Research 2023; 3(3): 469-478.',
            'Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).',
            '[Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.',
         ]),
    dict(name='Xing Zhang', aff='Department of Pulmonary Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China; Pulmonary Research Institute of Traditional Chinese Medicine, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China',
         email='zhangxing2012@shutcm.edu.cn', email_prev='None', orcid='0000-0003-1643-6362', degree='PhD',
         role='Corresponding author: data curation; writing - review and editing',
         publications=[
            'Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.',
            'Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.',
            'Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.',
            'Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.',
            'Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.',
            'Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: a retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.',
            'Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: a retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.',
         ]),
]

doc = Document()
doc.add_heading('Author CVs, Contact Details and Academic Degrees', 0)
p = doc.add_paragraph('Manuscript: MPS-CCHTS-2026-18 - "Network pharmacology and independent transcriptome '
                      'validation of core herbs selected from Xiao Ying Tang in thyroid cancer" '
                      '(Combinatorial Chemistry & High Throughput Screening).')
p.runs[0].font.size = Pt(10)
doc.add_paragraph('Note: "Closed/previous email" lists any earlier email address previously used for scholarly '
                  'correspondence ("None" if not applicable). Highest degree examples: BS, MS, MD, MBBS, PhD.')

# summary table
doc.add_heading('Summary of Authors and Highest Academic Degrees', 1)
t = doc.add_table(rows=1, cols=5)
t.style = 'Table Grid'
hdr = t.rows[0].cells
for i, htxt in enumerate(['Author', 'Affiliation', 'Email (current)', 'Highest academic degree', 'ORCID iD']):
    hdr[i].text = htxt
    hdr[i].paragraphs[0].runs[0].font.bold = True
for a in AUTHORS:
    row = t.add_row().cells
    row[0].text = a['name']
    row[1].text = a['aff']
    row[2].text = a['email'] or '[TO COMPLETE]'
    row[3].text = a['degree']
    row[4].text = a['orcid']

doc.add_page_break()
for a in AUTHORS:
    doc.add_heading(f"Curriculum Vitae - {a['name']}", 1)
    for label, val in [
        ('Full name', a['name']),
        ('Affiliation and department', a['aff']),
        ('Current (working) email address', a['email'] or '[TO COMPLETE]'),
        ('Closed / previous email address(es)', a['email_prev'] or '[TO COMPLETE - or state "None"]'),
        ('ORCID iD', a['orcid']),
        ('Highest academic degree', a['degree']),
        ('Role in this manuscript', a['role']),
    ]:
        para = doc.add_paragraph()
        para.add_run(label + ': ').bold = True
        para.add_run(val)
    if a.get('profile'):
        para = doc.add_paragraph()
        para.add_run('Brief profile: ').bold = True
        para.add_run(a['profile'])
    if a.get('projects'):
        doc.add_paragraph('Research projects:').runs[0].bold = True
        for i, prj in enumerate(a['projects'], 1):
            doc.add_paragraph(f'{i}. {prj}')
    doc.add_paragraph('List of publications:').runs[0].bold = True
    pubs = a.get('publications')
    if pubs:
        for i, pub in enumerate(pubs, 1):
            doc.add_paragraph(f'{i}. {pub}')
    else:
        doc.add_paragraph('[TO COMPLETE - numbered list of publications, most recent first; include full citation '
                          'with author list, title, journal, year, volume, pages and DOI where available]')
    doc.add_paragraph('')
doc.save(REV / 'Authors_CV_and_degrees.docx')
print('CV document written')

 succeeded in 1276ms:
../00_script/GSE33630_12_review_results.py
../00_script/GSE60542_28_reviewer_check.py
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx
../02_response_letter/Response_letter_MPS-CCHTS-2026-18.md

exec
/bin/bash -lc "rg -n 'red|highlight|revision|color|FF0000' ../01_revised_manuscript/10_build_manuscript.py && python - <<'PY'
from docx import Document
for p in ['../01_revised_manuscript/01_Manuscript_EN_revised.docx','../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(p); runs=[r for x in d.paragraphs for r in x.runs if r.text.strip()]; from collections import Counter
 print(p,len(runs),Counter(str(r.font.color.rgb) for r in runs))
PY
rg -n 'power|post.hoc|0.99' ../00_script" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 exited 1 in 5147ms:
2:"""Build clean and red-highlighted revised manuscript DOCX for CCHTS resubmission."""
6:from docx.shared import RGBColor
14:# Paragraph-level red highlighting of every paragraph touched by this revision.
30:    'redox regulation in thyroid cancer [18]',                      # discussion renumber
46:            run.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
48:doc.save(here / '02_Manuscript_EN_revised_highlighted.docx')
49:print(f'highlighted paragraphs: {n}')
../01_revised_manuscript/01_Manuscript_EN_revised.docx 166 Counter({'None': 166})
../01_revised_manuscript/02_Manuscript_EN_revised_highlighted.docx 166 Counter({'None': 108, 'C00000': 58})

codex
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
tokens used
31,433
**综合判定：需修正后通过；当前版本不宜提交。** 两个独立队列中的候选基因富集和表达复现结果，可以支持“数据库定义的候选基因集与甲状腺乳头状癌表达特征相关、可供后续功能研究”的有限结论。现有材料**不能支持患者样本量已被证明充足**，也不能支持治疗效果、靶点结合或临床获益。

本次依据回复信、修订稿及修订包内可见附件核查。未找到编辑部原始通知，因此**不能确认所有原始要求均已回应**；也没有可见证据证明投稿系统 ORCID、作者本人核验、邮箱有效性及实际提交状态。

### 一、方法学与统计问题

1. **事后功效不能证明 24 对和 44 对患者样本量充足。** 回复信第 6 项及修订稿 Methods、Discussion 称，基于 20,848 个测量基因、观察到的 OR 1.59–3.05，8 个检验的事后功效均超过 99%，因此患者样本量“statistically sufficient”。基因层面的两比例近似功效，不能评估以患者为独立观测单位的差异表达分析功效；差异表达结果本身依赖患者数、个体变异和筛选阈值。此外，观察效应量计算的事后功效与已观察到的显著性高度相关。**应删除“样本量充足”和据此推导的 >99% 结论**，保留公开数据集样本量固定及不确定性说明。

2. **“8 个检验”与“each candidate-set test”不一致。** 每队列有 XYT、XKC、ZBM 三组、两种背景，共 6 项，两队列共 12 项；所报 OR 1.59–3.05 对应的是 XYT 和 XKC 的 8 项，不能概括为全部候选集检验。Discussion 同时称“每项”功效 >99%，又称小型 ZBM 集合功效较低，表述自相矛盾。应明确检验范围；建议删除这组事后功效主张。

3. **富集 P 值的独立性假设限制了推断。** 修订稿已承认 Fisher 检验将基因视作可交换单位，未处理基因表达相关性；XYT 与 XKC、ZBM 集合也相互重叠。因此显著结果支持指定模型下的基因集合重叠，不能当作多个独立的药物效应证据。两队列复现有价值，但共同数据库及同一芯片平台的偏倚仍可能存在。

4. **ZBM 未显著不等于没有作用，也不等于与其他药材有显著差异。** 两队列分别仅 4/77、2/77 个候选基因满足差异表达条件。正文对“不确定”和未作直接组间比较已有说明，应继续保留。

5. **中药数据的定义与可重现性有限。** GeneCards 疾病清单含 12,987 个基因，未设相关性阈值；BindingDB 记录未按物种或亲和力限制，并与预测关联混合。数据库版本和原始检索日期缺失，药材剂量、制法和成分浓度未建模。这些限制削弱了候选集的特异性和药理解释。正文已披露，但不能据此将结果写成已验证的中药靶点。

6. **对接结果不能证明结合。** CYP3A4 缺少血红素辅因子，自动搜索区域未经验证；原始筛选中的 4P5A 也不是人 POLB。修订稿已撤回结合亲和力和靶点参与的主张，这一处理恰当；不得在其他提交材料中恢复此类结论。

### 二、回复信逐项核对

| 回复信事项 | 核查结果 | 判定 |
|---|---|---|
| **1. ORCID** | 修订稿首页和 CV 均列出五人的 ORCID，彼此一致。但本地文件不能证明每位作者已核验注册信息、姓名及机构，也不能证明与投稿系统记录完全一致。 | **需修正后通过**：核验后再作肯定声明；否则改为待作者及系统核实。 |
| **2. CV、学位和邮箱** | [CV 文件](../04_author_documents/Authors_CV_and_degrees.docx)实际有五人的单位、现用及旧邮箱字段、ORCID、最高学位和出版物列表；生成脚本也包含这些数据。因此不能说 CV 仍为空模板。部分学位仅写 PhD，部分出版物信息不完整，且无法仅凭本地文件确认其真实性或完整性。Xing Zhang 的 CV 单位写 *Pulmonary Disease* 并增加研究所，稿件写 *Respiratory Disease*，需作者核对。README 同时出现“全部占位符须填写”和“均已填写”的矛盾说明。 | **需修正后通过**：作者逐人确认，统一或解释单位差异，并更新 README。 |
| **3. 图源** | PPTX、Graphviz 源文件、绘图脚本、部分源数据及 PDF/SVG 文件存在；S2 为 PNG 分子图。文件存在不能单独证明 PPT 中每个元素均可编辑，也不能证明 PDF 内容全部可编辑。 | **需修正后通过**：检查实际可编辑程度，避免将整套图笼统描述为完全可编辑；说明 S2 是嵌入的位图。 |
| **4. 摘要 Discussion** | 已在 Results 后、Conclusion 前加入 Discussion，结构与回复一致。 | **通过**。 |
| **5. T01–T39** | 补充材料说明段以单表及范围方式覆盖 T01–T39；正文分析段也引用了多数表。但 T34–T35 出现在补充材料映射段，未见于对应的 Methods/Results 分析叙述。回复称“每张表均在分析描述处引用”过于绝对。 | **需修正后通过**：在相关分析处补引，或准确说明部分引用集中在补充材料映射段。 |
| **6. 样本量及功效** | 两处确已加入说明，但核心“样本量充足”推断不成立，且 8 项的范围不清。 | **不通过**，按上文第 1、2 条修改回复及正文。 |
| **7. 文献删减、新增及格式** | 修订稿有 27 条；新增 [25] BH、[26] McCall、[27] R Core Team，正文均有引用。修订摘要记载删除 Cao 2024 和 Burley 2021；前后原稿未在本次可见文件中独立核实。参考文献列表无 “et al.”，但“全部元数据均经 Europe PMC 核实”缺少随包核验记录，不能仅凭声明确认。数据库和软件文献均“mandatory”“cannot be replaced”也缺少可见依据。 | **需修正后通过**：保留可核实事实，删除或证实绝对化声明；逐条核对元数据及期刊格式。 |
| **8. 红色标注** | 红色版 DOCX 存在；生成脚本按修改段落着色，文件中确有红色文本。但未见可用的原稿差异对照，不能确认“所有修改”均被标出。 | **需修正后通过**：与原提交稿逐项比对后再确认。 |

回复信和 CV 文件使用的论文标题为 *Network pharmacology and independent transcriptome validation…*，修订稿实际标题为 *Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma*。如果标题确已修改，应统一各文件，并核对投稿系统中的标题。

### 三、引用百分比核查

现稿的百分比**自洽**：

- 同名作者 T. Liu 出现在 [6] 和 [17]：2/27 = **7.4%**。
- *Nucleic Acids Research* 出现在 [5]、[6]、[7]、[8]、[12]：5/27 = **18.5%**。

旧值的分母存在问题。修订包 README 写明旧稿 **26 篇**；若以 26 为分母，3/26 = **11.5%**，四舍五入为 12%；6/26 = **23.1%**，通常应写 23%，不是 24%。**12% 和 24% 恰好对应 3/25 和 6/25。** 应对照原稿和编辑部通知确认其统计分母，并在回复中明确；不能在未说明口径的情况下直接比较。

另外，仅凭作者缩写 “T. Liu” 不能证明两篇文献属于同一作者群体；回复信解释它们并非本稿作者的自引是有用的，但“同名作者”“同一作者群体”和“自引”应区分。

### 四、投稿前必须修复，按重要性排序

1. **同步修改回复信和修订稿的功效段落**：删除“>99% 证明患者样本量充足”；说明样本量由公开数据集决定，并保留样本量及基因相关性的限制。
2. **取得编辑部原始通知并逐条对照**：目前只能核对回复信自行列出的八项，无法排除遗漏；核实原文对 CV、ORCID、图源、表格引用、文献比例和标红的具体要求。
3. **由作者核实 ORCID、投稿系统记录、邮箱、学位和 CV**，处理单位差异；在核实完成前删除“每位作者均已核验”“与系统完全一致”等确定性声明。
4. **修正旧文献百分比的分母和口径**；核实两篇删除文献、27 条现有文献的元数据和期刊要求。将未经证实的“mandatory”“cannot be replaced”“全部已验证”改为有证据支持的表述。
5. **补齐或准确描述 T34–T35 的正文引用**，并检查图源是否真能满足编辑部要求；S2 的位图性质应明确。
6. **统一论文标题，逐项核对红色稿**；同步修正 README 对 CV 占位符的矛盾说明。
7. **核实最终确认性声明**：包括全体作者批准、联系方式最终版本及未一稿多投。这些属于作者和投稿系统才能确认的事实，本地文本不能替代确认。

主要依据：[回复信](Response_letter_MPS-CCHTS-2026-18.md)、[修订稿](../01_revised_manuscript/01_Manuscript_EN_revised.md)、[文献修订摘要](../05_reference_revision/reference_revision_summary.md)、[CV 生成脚本](../04_author_documents/10_build_author_docs.py)和[修订包说明](../00_README.txt)。
```

exec
/bin/bash -lc "python - <<'PY'
from docx import Document
p='Response_letter_MPS-CCHTS-2026-18.docx'
d=Document(p)
for x in d.paragraphs:
 if x.text.strip(): print(x.text)
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1020ms:
Response Letter
Reference No.: MPS-CCHTS-2026-18 Title (manuscript title page): Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma Journal: Combinatorial Chemistry & High Throughput Screening Corresponding author: Xing Zhang, zhangxing2012@shutcm.edu.cn
Dear Dr. Yaqoob,
Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (02_Manuscript_EN_revised_highlighted.docx) is submitted together with the clean revised file (01_Manuscript_EN_revised.docx).
1. ORCID iDs (Content Verification)
The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.
2. Updated CVs, publications, affiliations, email addresses and academic degrees
We enclose the updated CVs of all authors (Authors_CV_and_degrees.docx), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.
3. Figure quality and editable source files
We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (Figures_editable_sources.pptx, PowerPoint), together with:
vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
the source script and vector PDF for Supplementary Figure S3;
Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.
No BioRender images are used in this manuscript.
4. Abstract structure (Discussion heading)
A Discussion section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.
5. In-text citations for all tables, including supplementary tables
Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.
6. Cohort sizes and statistical sufficiency for the enrichment tests
We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05). This describes the power of the gene-count-based over-representation tests as analysed; it is not an a priori justification of the patient sample size, and we now state explicitly in the Discussion that power is more limited for the small Zhe Bei Mu set and for the exposure-stratum subsets.
7. Reference list: same-author-group citations, single-journal concentration, and completeness
We have revised the reference list as requested. (The editor’s percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)
Same-author-group (T. Liu) citations, previously 3 of 25 (12%): the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor’s screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%): reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the official citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma); these are the versions the resource publishers ask users to cite, and no equivalent alternatives in other journals exist for them. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
Completeness: every reference now contains the complete author list (no “et al.”), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as reference_verification.csv).
8. Highlighting of revisions
All revisions in the resubmitted manuscript are highlighted in red in 02_Manuscript_EN_revised_highlighted.docx, and each point above identifies where the change was made.
9. Title consistency between the portal record and the manuscript
For completeness, we note that the title shown in the MPS record (“Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer”) differs slightly from the title on the manuscript title page (“Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma”). The title-page version is the definitive one; we would be grateful if the portal record could be aligned to it (or we will align the portal entry ourselves at resubmission).
We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.
Sincerely,
Xing Zhang, on behalf of all authors Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375

codex
**最终判定：FAIL；修正并完成核验后可再审。** 回复信已删除“患者样本量因此充足”的直接推论，明确了 8 项功效计算的范围，也补充了百分比分母和题名不一致说明。但 >99% 的事后功效仍缺少可复核的计算依据；多项事实性承诺及附件在当前目录无法核验，文献段还保留了绝对化表述。

本次只检查了当前目录的[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、[Word 版](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx)和[既往评审记录](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md.codex_review.md)。既往评审记录包含对其他文件的历史检查结果，但这些文件不在本轮允许核验的目录内，不能据此确认其当前状态。Markdown 与 Word 版的上述关键段落一致。

### 方法学与统计问题

1. **第 6 项的事后功效仍不足以提供有效的样本量论证。** 信中称，以观察到的差异表达基因数为条件，在 OR **1.59–3.05** 下，8 项检验的两比例 z 近似功效均 **>99%**。限定范围和声明“不构成患者样本量的事前论证”是进步；但基于观察效应量计算的事后功效与已观察结果高度相关，信息增益有限。基因数也不能替代患者数，差异表达基因的筛选依赖患者样本及其变异。建议删除 >99% 功效主张，改报效应量和置信区间，并说明样本量由公开数据决定。

2. **>99% 无法独立复算。** 当前目录没有各检验的列联表、计算代码、假设及输出；也无法核实 **20,848** 个测量基因和其中 **10,655** 个疾病清单基因。两比例 z 近似能否代表信中 Fisher 精确检验的功效，也未得到展示。若保留该数字，必须提供每项输入、检验设定及计算结果，并明确近似方法的限制。

3. **8 项检验的范围现在基本清楚。** 两个候选集 × 两种背景 × 两个队列等于 **8**；信中也把 Zhe Bei Mu 和暴露分层另行说明，因此不再把 >99% 泛化到全部候选集。不过，“Zhe Bei Mu 和暴露分层功效更有限”同样没有可见计算依据；可谨慎表述为样本或集合较小，结果不确定性更大。

4. **基因富集结果的解释仍有边界。** 信中以基因计数为 Fisher 检验单位，但当前目录没有足够数据核验基因之间的相关性及候选集构建。即使富集成立，也只能支持所设背景下的基因集重叠，不能单凭此证明药材的临床疗效或患者样本量充足。

### 首轮修改及内部一致性

- **比例：算术通过，历史分母待核实。** 3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%。但“编辑使用 25 篇作为分母”在信中仍是推断。既往评审记录称另一份修订包说明记录原稿为 **26 篇**；本轮既无原稿也无编辑原信，不能确认哪个分母代表编辑口径。应对照原始文件；未确认前保留 *appear*，避免后文标题直接将 **3 of 25、6 of 25** 当作既定事实。

- **T. Liu：解释有所改善，但身份归类未证实。** 指出 Gilson 和 Huang 分别为第一作者是有用的；不过“编辑似乎按姓名首字母匹配”仍是推测，同名缩写也不能证明属于同一作者群。建议将标题改为中性的 *references identified in the editorial screening*，并在必要时核实作者身份。

- **绝对措辞：尚未完全修复。** 虽已去掉 *mandatory*，第 7 项仍称 **“no equivalent alternatives in other journals exist”**，这是缺乏当前目录证据支持的绝对判断；“资源出版者要求引用这些版本”也需逐项证据。建议仅说明这些文献是所用资源或软件的相关引用，并删除不存在替代文献的断言。

- **题名：已指出差异，但尚未解决。** 第 9 项请求统一投稿系统与首页标题，措辞礼貌；但“definitive”和系统当前记录无法在本目录核验。“differs slightly”也低估了两标题在疾病范围及 *independent validation* 用语上的差异，建议改为 *differs*，提交前实际统一并核对相关文件。

- **附件与完成性声明：无法确认。** 信中所列修订稿、CV、图源和 `reference_verification.csv` 均不在当前目录；因此无法验证摘要、T01–T39、红色标注、完整文献格式、CV 或核验日志。尤其第 5 项声称每张表均在相应 Methods/Results 分析处引用，而既往评审记录对 **T34–T35** 提出过疑问，须以实际拟提交稿重新核对。ORCID 与投稿系统完全一致、作者已逐一核验、全体作者批准及未一稿多投，也需要作者和投稿系统确认。

### 结论是否受数据支持

**需修正后通过。** 回复信可以说明公开数据集的样本量由数据可用性决定，并描述预设背景下的基因集富集；当前文件不足以验证 >99% 功效及其他具体计算，也不足以证明患者样本量充足。对编辑回复信作为可提交文件的二元判定因此是 **FAIL**。

### 投稿前必须修复，按重要性排序

1. 删除或提供可复核证据充分支持的 **>99% 事后功效**；同步检查修订稿，避免任何患者样本量充足的推论。
2. 对照**编辑原信和原始参考文献表**确认 25 的分母、T. Liu 的统计口径及是否遗漏要求；无法确认时明确标为推测。
3. 删除“其他期刊不存在等价替代文献”的绝对断言，并核实资源推荐引用和参考文献元数据。
4. 核对实际提交包及信中每项完成性承诺，特别是 **T34–T35、红色标注、图源可编辑性和 `reference_verification.csv`**；不成立的表述应改实。
5. 由作者核实 ORCID、系统记录、CV、联系方式及最终声明；统一题名并确认投稿系统实际采用的版本。
tokens used
19,320
**最终判定：FAIL；修正并完成核验后可再审。** 回复信已删除“患者样本量因此充足”的直接推论，明确了 8 项功效计算的范围，也补充了百分比分母和题名不一致说明。但 >99% 的事后功效仍缺少可复核的计算依据；多项事实性承诺及附件在当前目录无法核验，文献段还保留了绝对化表述。

本次只检查了当前目录的[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、[Word 版](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.docx)和[既往评审记录](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md.codex_review.md)。既往评审记录包含对其他文件的历史检查结果，但这些文件不在本轮允许核验的目录内，不能据此确认其当前状态。Markdown 与 Word 版的上述关键段落一致。

### 方法学与统计问题

1. **第 6 项的事后功效仍不足以提供有效的样本量论证。** 信中称，以观察到的差异表达基因数为条件，在 OR **1.59–3.05** 下，8 项检验的两比例 z 近似功效均 **>99%**。限定范围和声明“不构成患者样本量的事前论证”是进步；但基于观察效应量计算的事后功效与已观察结果高度相关，信息增益有限。基因数也不能替代患者数，差异表达基因的筛选依赖患者样本及其变异。建议删除 >99% 功效主张，改报效应量和置信区间，并说明样本量由公开数据决定。

2. **>99% 无法独立复算。** 当前目录没有各检验的列联表、计算代码、假设及输出；也无法核实 **20,848** 个测量基因和其中 **10,655** 个疾病清单基因。两比例 z 近似能否代表信中 Fisher 精确检验的功效，也未得到展示。若保留该数字，必须提供每项输入、检验设定及计算结果，并明确近似方法的限制。

3. **8 项检验的范围现在基本清楚。** 两个候选集 × 两种背景 × 两个队列等于 **8**；信中也把 Zhe Bei Mu 和暴露分层另行说明，因此不再把 >99% 泛化到全部候选集。不过，“Zhe Bei Mu 和暴露分层功效更有限”同样没有可见计算依据；可谨慎表述为样本或集合较小，结果不确定性更大。

4. **基因富集结果的解释仍有边界。** 信中以基因计数为 Fisher 检验单位，但当前目录没有足够数据核验基因之间的相关性及候选集构建。即使富集成立，也只能支持所设背景下的基因集重叠，不能单凭此证明药材的临床疗效或患者样本量充足。

### 首轮修改及内部一致性

- **比例：算术通过，历史分母待核实。** 3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%。但“编辑使用 25 篇作为分母”在信中仍是推断。既往评审记录称另一份修订包说明记录原稿为 **26 篇**；本轮既无原稿也无编辑原信，不能确认哪个分母代表编辑口径。应对照原始文件；未确认前保留 *appear*，避免后文标题直接将 **3 of 25、6 of 25** 当作既定事实。

- **T. Liu：解释有所改善，但身份归类未证实。** 指出 Gilson 和 Huang 分别为第一作者是有用的；不过“编辑似乎按姓名首字母匹配”仍是推测，同名缩写也不能证明属于同一作者群。建议将标题改为中性的 *references identified in the editorial screening*，并在必要时核实作者身份。

- **绝对措辞：尚未完全修复。** 虽已去掉 *mandatory*，第 7 项仍称 **“no equivalent alternatives in other journals exist”**，这是缺乏当前目录证据支持的绝对判断；“资源出版者要求引用这些版本”也需逐项证据。建议仅说明这些文献是所用资源或软件的相关引用，并删除不存在替代文献的断言。

- **题名：已指出差异，但尚未解决。** 第 9 项请求统一投稿系统与首页标题，措辞礼貌；但“definitive”和系统当前记录无法在本目录核验。“differs slightly”也低估了两标题在疾病范围及 *independent validation* 用语上的差异，建议改为 *differs*，提交前实际统一并核对相关文件。

- **附件与完成性声明：无法确认。** 信中所列修订稿、CV、图源和 `reference_verification.csv` 均不在当前目录；因此无法验证摘要、T01–T39、红色标注、完整文献格式、CV 或核验日志。尤其第 5 项声称每张表均在相应 Methods/Results 分析处引用，而既往评审记录对 **T34–T35** 提出过疑问，须以实际拟提交稿重新核对。ORCID 与投稿系统完全一致、作者已逐一核验、全体作者批准及未一稿多投，也需要作者和投稿系统确认。

### 结论是否受数据支持

**需修正后通过。** 回复信可以说明公开数据集的样本量由数据可用性决定，并描述预设背景下的基因集富集；当前文件不足以验证 >99% 功效及其他具体计算，也不足以证明患者样本量充足。对编辑回复信作为可提交文件的二元判定因此是 **FAIL**。

### 投稿前必须修复，按重要性排序

1. 删除或提供可复核证据充分支持的 **>99% 事后功效**；同步检查修订稿，避免任何患者样本量充足的推论。
2. 对照**编辑原信和原始参考文献表**确认 25 的分母、T. Liu 的统计口径及是否遗漏要求；无法确认时明确标为推测。
3. 删除“其他期刊不存在等价替代文献”的绝对断言，并核实资源推荐引用和参考文献元数据。
4. 核对实际提交包及信中每项完成性承诺，特别是 **T34–T35、红色标注、图源可编辑性和 `reference_verification.csv`**；不成立的表述应改实。
5. 由作者核实 ORCID、系统记录、CV、联系方式及最终声明；统一题名并确认投稿系统实际采用的版本。
```

exec
/bin/bash -lc "python - <<'PY'
from docx import Document
from pathlib import Path
for f in Path('.').glob('*.docx'):
 d=Document(f); s='\\n'.join(p.text for p in d.paragraphs)
 print('\\n',f, '\\n',s[:18000])
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter
 succeeded in 1495ms:

 Cover_letter.docx 
 Dear Editor-in-Chief,
Please consider our manuscript, “Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma”, for publication as a Research Article in Combinatorial Chemistry & High Throughput Screening.
The study links core herbs selected from Xiao Ying Tang to thyroid-disease-associated genes and evaluates the resulting candidate sets in two independent papillary thyroid carcinoma cohorts. Matched tumour and normal thyroid tissue from 24 patients in GSE60542 and 44 patients in GSE33630 were analysed separately with paired models, and candidate-set enrichment was tested against both the full measured-gene background and a disease-restricted background.
XYT- and Xia Ku Cao-associated genes were over-represented among differentially expressed genes under both backgrounds in both cohorts. Of the 666 differential-expression findings in GSE60542, 536 met the same criteria with concordant direction in GSE33630. Eighty-three XYT candidate genes met the criteria in both cohorts; replicated examples included down-regulation of the thyroid-differentiation markers DIO1 and TPO. The smaller Zhe Bei Mu set was not significantly enriched, and none of the three genes highlighted by the original structural screen met the combined differential-expression criteria. We report these findings as disease associations that guide functional investigation, without claiming treatment efficacy or herb synergy.
AI assistance with final manuscript preparation is disclosed in the Methods. The manuscript follows the journal’s structure, with a structured abstract, eight keywords, and a graphical abstract enclosed as a separate file. Supplementary gene lists, expression results, sample manifests, enrichment results and supporting illustrations accompany the submission. The work uses public, de-identified data and involved no new participant recruitment or intervention.
The manuscript is original, has not been published previously, and is not under consideration by any other journal. All authors have reviewed and approved the manuscript and agree with its submission. Funding, author contributions and conflicts of interest are disclosed in the manuscript.
Thank you for considering this work.
Yours sincerely,
Jiacai Li
Practical Teaching Center, Shanghai University of Medicine & Health Sciences, Shanghai, China
Corresponding author: Xing Zhang, Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China. Email: zhangxing2012@shutcm.edu.cn

 Response_letter_MPS-CCHTS-2026-18.docx 
 Response Letter
Reference No.: MPS-CCHTS-2026-18 Title (manuscript title page): Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma Journal: Combinatorial Chemistry & High Throughput Screening Corresponding author: Xing Zhang, zhangxing2012@shutcm.edu.cn
Dear Dr. Yaqoob,
Thank you for the initial scrutiny of our manuscript and for the opportunity to correct the submission. We have addressed every point below. All changes are incorporated in the revised manuscript; a copy with all revisions highlighted in red (02_Manuscript_EN_revised_highlighted.docx) is submitted together with the clean revised file (01_Manuscript_EN_revised.docx).
1. ORCID iDs (Content Verification)
The ORCID iDs have been added to the manuscript title page for all five authors, and each author has verified that the ORCID iD entered in the manuscript portal is registered at orcid.org and displays the correct name and affiliation. We confirm that the iDs now shown on the title page match the portal records exactly.
2. Updated CVs, publications, affiliations, email addresses and academic degrees
We enclose the updated CVs of all authors (Authors_CV_and_degrees.docx), incorporating for each author: affiliation and department, current (working) email address, any closed/previous email addresses, ORCID iD, highest academic degree, and a list of publications.
3. Figure quality and editable source files
We apologise for the poor rendering quality of the figures in the initial submission. We now provide the complete set of figure source files in editable formats (Figures_editable_sources.pptx, PowerPoint), together with:
vector (editable) PDF and SVG exports of Figure 1 and the graphical abstract, generated from their Graphviz source files;
vector PDF re-exports of Figures 2–4 and Supplementary Figure S1, regenerated from the analysis source data (the same data as supplementary source tables T01, T04 and T05 and the archived differential-expression/enrichment files) with editable plotting scripts;
the source script and vector PDF for Supplementary Figure S3;
Supplementary Figure S2 consists of original molecular-render images from the docking software; the high-resolution image is embedded in the PowerPoint file, and all docking parameters are tabulated in Supplementary Table T06.
No BioRender images are used in this manuscript.
4. Abstract structure (Discussion heading)
A Discussion section has been added to the abstract after the Results, summarising the key implications and significance of the findings, as requested. The abstract now follows the Objective / Methods / Results / Discussion / Conclusion structure.
5. In-text citations for all tables, including supplementary tables
Every supplementary table (T01–T39) is now cited in the text. Citations were added at the point where each analysis is described (Materials and Methods and Results), and the Supportive/Supplementary Material section now contains an explicit sentence-by-sentence mapping that cites every supplementary table by number and states its content.
6. Cohort sizes and statistical sufficiency for the enrichment tests
We agree that no formal a priori power calculation was included, and we have added a clarification to Materials and Methods and to the Discussion (Limitations). Briefly: both cohorts are fixed public datasets, and all eligible matched pairs were included, so the number of patients was determined by data availability rather than by a prospective power calculation. The over-representation (Fisher exact) tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes per cohort, of which 10,655 were disease-listed). As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight candidate-set tests for the Xiao Ying Tang and Xia Ku Cao sets (the two backgrounds in each cohort) had statistical power above 98% at α = 0.05 (range 98.7–100% across the eight tests). This describes the power of the gene-count-based over-representation tests as analysed, conditional on the observed effect sizes; it is not an a priori justification of the patient sample size, and the four tests for the small Zhe Bei Mu set had power below 31%, as we now state explicitly in the Discussion. A reproducible script that recomputes these values from the archived enrichment results is enclosed (11_posthoc_power_check.py).
7. Reference list: same-author-group citations, single-journal concentration, and completeness
We have revised the reference list as requested. (The editor’s percentages appear to be calculated against the 25 references in the originally submitted list; after our revision the list contains 27 references, and we give the corresponding new counts below.)
References flagged in the editorial screening under “T. Liu”, previously 3 of 25 (12%): the contextual citation to Cao et al. (J Ethnopharmacol 2024) has been removed as non-essential, reducing the count to 2 of 27 (7.4%). The two remaining papers are the canonical, database-designated citation for BindingDB (Gilson et al., 2016, in which T. Liu is one of six authors) and the primary structural paper for the CaV3.2 crystal structure 9AYG used in our docking assessment (Huang et al., 2024, in which T. Liu is one of ten authors and is not a co-author of the present manuscript). We note that the editor’s screening appears to match author names by initial; the first authors of these two papers are Gilson and Huang, respectively.
Single-journal (Nucleic Acids Res) concentration, previously 6 of 25 (24%): reduced to 5 of 27 (18.5%) by citing the two PDB structures (6UNI, 9AYG) as RCSB Protein Data Bank entries directly. The five remaining Nucleic Acids Research papers are the citation versions designated by the respective resources (PubChem, BindingDB, BATMAN-TCM 2.0, the IUPHAR/BPS Guide to PHARMACOLOGY 2024 and limma), and they are the references we actually used for the databases and software in this study. To further rebalance the list, three additional methodologically relevant references outside Nucleic Acids Research were added (Benjamini & Hochberg 1995; McCall et al. 2010; R Core Team 2023), and the numbered list was reordered so that in-text citations follow the order of first appearance, as required for numbered referencing.
Completeness: every reference now contains the complete author list (no “et al.”), full article title, journal name, year, volume, issue, pagination or article number, and DOI (where one exists; the R Foundation citation has no DOI). All DOIs and PubMed records were verified against Europe PMC during preparation (verification log enclosed as reference_verification.csv).
8. Highlighting of revisions
All revisions in the resubmitted manuscript are highlighted in red in 02_Manuscript_EN_revised_highlighted.docx, and each point above identifies where the change was made.
9. Title consistency between the portal record and the manuscript
For completeness, we note that the title shown in the MPS record (“Network pharmacology and independent transcriptome validation of core herbs selected from Xiao Ying Tang in thyroid cancer”) differs from the title on the manuscript title page (“Network Pharmacology of Xiao Ying Tang Core Herbs with Transcriptomic Assessment in Papillary Thyroid Carcinoma”). We will ensure that the portal record matches the title page at resubmission.
We confirm that the author list, affiliations and contact details are final, that all authors have approved the revised manuscript, and that the manuscript is not under consideration elsewhere. Thank you for your assistance; we hope the revised submission is now suitable for further processing.
Sincerely,
Xing Zhang, on behalf of all authors Department of Respiratory Disease, Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China Email: zhangxing2012@shutcm.edu.cn; Tel: 021-20256375

codex
**判定：FAIL；修正并完成核验后可再提交。** 对研究结论的三档判定是**需修正后通过**：回复信已说明事后功效不能证明患者样本量充足，但高功效数字仍容易被误读，且当前文件不足以复核其计算。

本轮依据[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、同目录 Word 版和[投稿信](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Cover_letter.md)。既往评审记录可供定位问题，但不能证明其他文件的当前状态。回复信 Markdown 和 Word 版的关键表述一致。

**方法学与统计问题**

1. **第 6 项的事后功效不能解决患者样本量是否充分的问题。** 信中报告 8 项 XYT／夏枯草富集检验的功效为 **98.7%–100%**，4 项浙贝母检验的功效 **低于 31%**。这些数字基于观察到的效应量，信息增益有限；差异表达基因的筛选本身受患者样本量和变异影响。信中虽已作限定，将高功效置于“cohort sizes and statistical sufficiency”回复中仍容易造成样本充分的印象。建议删除事后功效百分比，改为报告富集效应量及置信区间，并说明固定公开队列和结果不确定性。

2. **功效数字无法依据当前目录独立复算。** 信中提及的 `11_posthoc_power_check.py`、富集结果及各检验输入均不在当前目录，故不能核实 **98.7%–100%**、**<31%**，也不能检验两比例 z 近似与实际 Fisher 精确检验之间的差异。若保留数字，应提供脚本、输入和计算设定，说明近似及基因相关性的局限。

3. **基因数不能替代患者数。** 信中列出每队列 **20,848** 个测量基因、其中 **10,655** 个疾病清单基因；这些数值在当前目录无法核验。基因重叠检验使用基因计数，并不意味着有相同数量的独立患者观测。投稿信将结果限定为疾病关联、未宣称疗效或协同作用，这一解释边界是恰当的，但具体富集和重复结果仍无法用当前文件验证。

**编辑回复与一致性**

- 引用比例算术自洽：**3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%**。但原始参考文献表和编辑原信不在当前目录，无法确认 **25** 是编辑使用的分母，也无法核实 27 篇及分类计数。已有 *appear* 的限定是合理的。
- 回复信已逐项涉及 ORCID、CV、图件、摘要、表格引用、样本量、参考文献和红色标注，语气总体专业；此前的“无等价替代文献”绝对断言已删除。**由于没有编辑原信，无法断定是否覆盖了所有原始要求。**
- 第 1、2、5、8 项及开头作出了已经完成的明确声明，但当前目录缺少修订稿、CV、图源和核验日志，也无法访问投稿系统。因此无法确认作者逐一核验了 ORCID、T01–T39 均在所述位置引用、所有修订均标红，或所列附件实际齐备。第 5 项尤其应核对每张表是否真的在对应 Methods／Results 分析处引用，而不只是列在补充材料说明中。
- 第 9 项已明确题名不一致并承诺统一；投稿信使用的是回复信所列的标题页题名。投稿前仍须实际核对系统记录。

**投稿前修复清单，按重要性排序**

1. 删除高事后功效百分比，或提供完整可复算材料并明确其不能证明患者样本量充分；同步检查修订稿中的对应表述。
2. 对照编辑原信及最终提交包，逐项核实所有完成性声明和附件，重点检查 ORCID、CV、T01–T39 引用、红色标注及图源；未完成的事项不要写成已完成。
3. 对照原始和修订后参考文献表核实分母、分类计数及资源指定引用；统一投稿系统与标题页题名。
tokens used
18,653
**判定：FAIL；修正并完成核验后可再提交。** 对研究结论的三档判定是**需修正后通过**：回复信已说明事后功效不能证明患者样本量充足，但高功效数字仍容易被误读，且当前文件不足以复核其计算。

本轮依据[回复信 Markdown](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Response_letter_MPS-CCHTS-2026-18.md)、同目录 Word 版和[投稿信](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/02_response_letter/Cover_letter.md)。既往评审记录可供定位问题，但不能证明其他文件的当前状态。回复信 Markdown 和 Word 版的关键表述一致。

**方法学与统计问题**

1. **第 6 项的事后功效不能解决患者样本量是否充分的问题。** 信中报告 8 项 XYT／夏枯草富集检验的功效为 **98.7%–100%**，4 项浙贝母检验的功效 **低于 31%**。这些数字基于观察到的效应量，信息增益有限；差异表达基因的筛选本身受患者样本量和变异影响。信中虽已作限定，将高功效置于“cohort sizes and statistical sufficiency”回复中仍容易造成样本充分的印象。建议删除事后功效百分比，改为报告富集效应量及置信区间，并说明固定公开队列和结果不确定性。

2. **功效数字无法依据当前目录独立复算。** 信中提及的 `11_posthoc_power_check.py`、富集结果及各检验输入均不在当前目录，故不能核实 **98.7%–100%**、**<31%**，也不能检验两比例 z 近似与实际 Fisher 精确检验之间的差异。若保留数字，应提供脚本、输入和计算设定，说明近似及基因相关性的局限。

3. **基因数不能替代患者数。** 信中列出每队列 **20,848** 个测量基因、其中 **10,655** 个疾病清单基因；这些数值在当前目录无法核验。基因重叠检验使用基因计数，并不意味着有相同数量的独立患者观测。投稿信将结果限定为疾病关联、未宣称疗效或协同作用，这一解释边界是恰当的，但具体富集和重复结果仍无法用当前文件验证。

**编辑回复与一致性**

- 引用比例算术自洽：**3/25＝12%，6/25＝24%，2/27≈7.4%，5/27≈18.5%**。但原始参考文献表和编辑原信不在当前目录，无法确认 **25** 是编辑使用的分母，也无法核实 27 篇及分类计数。已有 *appear* 的限定是合理的。
- 回复信已逐项涉及 ORCID、CV、图件、摘要、表格引用、样本量、参考文献和红色标注，语气总体专业；此前的“无等价替代文献”绝对断言已删除。**由于没有编辑原信，无法断定是否覆盖了所有原始要求。**
- 第 1、2、5、8 项及开头作出了已经完成的明确声明，但当前目录缺少修订稿、CV、图源和核验日志，也无法访问投稿系统。因此无法确认作者逐一核验了 ORCID、T01–T39 均在所述位置引用、所有修订均标红，或所列附件实际齐备。第 5 项尤其应核对每张表是否真的在对应 Methods／Results 分析处引用，而不只是列在补充材料说明中。
- 第 9 项已明确题名不一致并承诺统一；投稿信使用的是回复信所列的标题页题名。投稿前仍须实际核对系统记录。

**投稿前修复清单，按重要性排序**

1. 删除高事后功效百分比，或提供完整可复算材料并明确其不能证明患者样本量充分；同步检查修订稿中的对应表述。
2. 对照编辑原信及最终提交包，逐项核实所有完成性声明和附件，重点检查 ORCID、CV、T01–T39 引用、红色标注及图源；未完成的事项不要写成已完成。
3. 对照原始和修订后参考文献表核实分母、分类计数及资源指定引用；统一投稿系统与标题页题名。
```
