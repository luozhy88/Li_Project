Revision package for Bentham Science initial-scrutiny notice
===========================================================
Manuscript: MPS-CCHTS-2026-18
Title (final, unified): "Network Pharmacology and Independent Transcriptome
Validation of Xiao Ying Tang Core Herbs in Papillary Thyroid Carcinoma"
Journal: Combinatorial Chemistry & High Throughput Screening (CCHTS)
Notice date: 10 Nov 2026; reply deadline: 5 days (≈15 Nov 2026)
Prepared: 2026-11-13 (updated same day after two rounds of independent Codex review)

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
  *.codex_review.md                      audit trails of the two independent Codex reviews

02_response_letter/
  Response_letter_MPS-CCHTS-2026-18.md / .docx
                                         point-by-point reply to the editorial office
  Cover_letter.md / .docx                 cover letter for the resubmission (revision
                                         identity and MPS-CCHTS-2026-18 reference added)

03_figure_source_files/
  Figures_editable_sources.pptx          all figures + graphical abstract, one per slide
                                         (editable format requested by the journal)
  vector_pdfs/                           vector (editable) PDF/SVG of every figure
  scripts/                               graphviz (.gv) and python plotting sources
  source_data/                           CSV source data used to rebuild Figures 2, 3 and S1

04_author_documents/
  Authors_CV_and_degrees.docx            per-author CVs (all five authors) + degree summary, structured
                                         exactly after the editor's enclosed CV specimen (General
                                         Information / Academic Background / Employment / Publications),
                                         in English, with current + closed emails and ORCID iDs.
                                         Fully completed - every specimen field is filled for all five
                                         authors (no blank cells).
                                         *** Authors: review everything once in Word before returning ***

05_reference_revision/
  reference_revision_summary.md          what was removed/added/reformatted in the reference
                                         list, with the old-to-new renumbering map
  reference_verification.csv             Europe PMC verification log for all references

06_resubmitted_unchanged_files/
  05.1_Supplementary_Tables_T01-T22.xlsx supplementary tables T01-T22 (unchanged)
  05.2_Supplementary_Tables_T23-T34_T36-T39.xlsx
                                         supplementary tables T23-T34 and T36-T39 (unchanged)
  T35_GSE33630_expression_part1of3.csv   Table T35 (GSE33630 averaged expression matrix)
  T35_GSE33630_expression_part2of3.csv   exported as three CSV parts (header row repeated
  T35_GSE33630_expression_part3of3.csv   in each part) to stay under the 10 MB upload limit
  06_Supplementary_Figures.docx          supplementary figures S1-S3 with legends (unchanged)
  (the original single 05_Supplementary_Tables.xlsx, 30 MB, was split for the upload limit;
  it remains available in output/20261027_26_latest_submission/)

Actions still required from the authors
---------------------------------------
1. Review 04_author_documents/Authors_CV_and_degrees.docx once in Word (fully
   completed; check degrees, emails, ORCID iDs and publication lists for accuracy).
2. Title (DECIDED): the unified title is "Network Pharmacology and Independent
   Transcriptome Validation of Xiao Ying Tang Core Herbs in Papillary Thyroid
   Carcinoma". The manuscript, cover letter, CV file and response letter all use it;
   update the MPS portal entry to the same title at resubmission (the editor's notice
   carried the older, broader "thyroid cancer" wording).
3. Make sure the same ORCID iDs are entered in the MPS portal (the editorial office
   reported the portal iDs "do not display your author details" - unregistered or mistyped
   iDs will not resolve at orcid.org). All five iDs on the title page were re-checked and
   resolve correctly at orcid.org.
4. Check the highlighted manuscript once in Word; then upload the clean version, the
   highlighted version, this response letter, the CV file and the figure source files
   to https://benthamscience.manuscriptpoint.com/ under MPS-CCHTS-2026-18.

What was changed in the manuscript (all highlighted in red in the marked copy)
-----------------------------------------------------------------------------
- Title page: ORCID iD line added for all five authors (registered iDs supplied by the
  authors), and the contact-details line now lists a valid email address for every co-author.
- Abstract: new "Discussion:" section added between Results and Conclusion.
- Materials and Methods:
  * in-text citations for supplementary tables added (T02, T10-T13, T18-T22, T30-T31, T34-T38)
  * new citations added: McCall fRMA 2010 [12], R Core Team 2023 [13], Benjamini & Hochberg 1995 [15]
  * cohort-size / statistical-sufficiency clarification added: the Fisher tests draw their
    inferential unit from genome-wide gene counts (20,848 measured / 10,655 disease-listed
    per cohort), effect sizes are reported as conditional odds ratios with exact 95% CIs,
    and no patient-level a priori power is claimed. Third-party review advised against
    reporting post hoc power percentages for the actual Fisher tests, so the earlier
    z-approximation power numbers were removed from Methods and Discussion.
  * docking paragraph now cites the two PDB structures (6UNI, 9AYG) as RCSB PDB entries
- Results: in-text citations added for supplementary tables T01, T03-T05, T07-T09, T14-T17,
  T20, T23-T27, T32-T33 and T06.
- Discussion: cohort-size wording aligned with the Methods (gene-count inferential unit, no
  patient-level power claim); OR-reduction sentence softened to a possibility interpretation
  ("consistent with"); unsupported "non-small-cell lung cancer" clause removed from the
  beta-sitosterol sentence (only the Hashimoto's thyrocyte citation remains); citation
  numbers renumbered.
- Supportive/Supplementary Material: sentence-by-sentence in-text citation of every table
  T01-T39.
- References: 26 -> 27 references; the whole list renumbered so in-text citations follow the
  order of first appearance (verified by scripted check: first-appearance sequence is
  exactly 1..27). Removed: RCSB PDB 2021 (NAR) and Cao et al. 2024 (T. Liu cluster).
  Added: McCall et al. 2010 (fRMA, new [12]), R Core Team 2023 (new [13]), Benjamini &
  Hochberg 1995 (new [15]). All references now carry complete author lists, issues,
  pagination and DOIs. Nucleic Acids Res share 24% -> 18.5%; T. Liu citations 12% -> 7.4%.

Quality control
---------------
The revised manuscript and the response letter each underwent two rounds of independent
review by a third-party review agent (Codex, GPT-based). All substantive findings were fixed
before packaging; the second-round reports are kept for transparency (note that the reviewer
could only see single files, so several of its remaining remarks are scope-limited, e.g.
unable to verify the supplementary files that are in fact included in this package). Review records: *.codex_review.md in 01_revised_manuscript/ and
02_response_letter/.

Note: the supplementary tables and supplementary figures (folder 06_resubmitted_unchanged_files)
are unchanged from the previous package (20261027_26_latest_submission) and are resubmitted as-is;
the rebuilt figure images in 01_revised_manuscript/figures/ replace the corresponding PNGs
in 09_figures/ of that package.
