# Codex 评审意见（2026-11-13 19:20:38）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-7961-b76e-009bf118bc00
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 01_Manuscript_EN_revised.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 修回稿 MPS-CCHTS-2026-18 的第三次审核。背景：本稿因编辑部初审（非同行评审）被要求修改：(1)摘要需加Discussion标题段；(2)所有表格含补充表T01-T39需正文引用；(3)需说明GSE60542(24对)/GSE33630(44对)队列规模对过表征富集检验的统计充分性（无先验功效计算，我们补了post hoc功效>99%的两比例z近似论证）；(4)文献问题：T.Liu同作者群引用3篇12%→删1篇至2篇7.4%；Nucleic Acids Res 6篇24%→删RCSB PDB引用、PDB条目直接引用后5篇18.5%，另新增BH1995/fRMA/R三篇；(5)所有文献改为完整作者列表+卷期页+DOI；(6)标题页加ORCID与所有作者邮箱。重点核查：①引用编号27条与正文一一对应且无旧编号残留；②新引用25(Benjamini&Hochberg 1995, doi:10.1111/j.2517-6161.1995.tb02031.x)、26(McCall fRMA 2010, doi:10.1093/biostatistics/kxp059)、27(R Core Team 2023)的准确性与引用位置恰当性；③post hoc功效论证的统计表述是否严谨无夸大；④摘要Discussion段与正文结论一致；⑤删去Cao et al. 2024后Discussion相关表述是否仍成立；⑥有无任何数据、数值、声明与之前版本矛盾。同目录figures/为正文图片。请给出逐条问题清单和三档判定。
codex
我会先核对正文、参考文献和目录中的附属文件，再逐项检查功效论证、图表引用与版本间的数据一致性。
exec
/bin/bash -lc "pwd && rg --files -g '"'!*.png'"' -g '"'!*.jpg'"' -g '"'!*.tif'"' -g '"'!*.tiff'"' -g '"'!*.pdf'"' | head -200" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1985ms:
/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
10_build_manuscript.py
02_Manuscript_EN_revised_highlighted.docx
01_Manuscript_EN_revised.docx
01_Manuscript_EN_revised.md

exec
/bin/bash -lc 'ls -la && find figures -maxdepth 2 -type f 2>/dev/null && wc -l 01_Manuscript_EN_revised.md && cat 01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1968ms:
total 2656
drwxrwxr-x 7 zhiyu zhiyu    4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu    4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 1330038 Nov 13 09:37 01_Manuscript_EN_revised.docx
-rw-rw-r-- 1 zhiyu zhiyu   39219 Nov 13 09:37 01_Manuscript_EN_revised.md
-rw-rw-r-- 1 zhiyu zhiyu 1329832 Nov 13 09:37 02_Manuscript_EN_revised_highlighted.docx
-rw-rw-r-- 1 zhiyu zhiyu    3064 Nov 13 09:31 10_build_manuscript.py
drwxrwxr-x 2 zhiyu zhiyu    4096 Nov 13 09:07 figures
figures/Supplementary_Figure_S1_gene_overlap.png
figures/Supplementary_Figure_S2_docking.png
figures/Graphical_Abstract.png
figures/Figure_3_KEGG.png
figures/Figure_4_GSE60542.png
figures/Figure_2_GO.png
figures/Figure_1_workflow.png
figures/Supplementary_Figure_S3_GSE33630.png
223 01_Manuscript_EN_revised.md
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

exec
/bin/bash -lc "nl -ba 01_Manuscript_EN_revised.md | sed -n '55,160p'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1391ms:
    55	Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).
    56	
    57	The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.
    58	
    59	Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.
    60	
    61	Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).
    62	
    63	Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.
    64	
    65	Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.
    66	
    67	The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.
    68	
    69	Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.
    70	
    71	OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.
    72	
    73	# 3. Results
    74	
    75	The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.
    76	
    77	
    78	GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.
    79	
    80	![](figures/Figure_2_GO.png){height=8.4in}
    81	
    82	**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.
    83	
    84	KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).
    85	
    86	![](figures/Figure_3_KEGG.png)
    87	
    88	**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.
    89	
    90	**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.
    91	
    92	![](figures/Figure_4_GSE60542.png)
    93	
    94	**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.
    95	
    96	GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.
    97	
    98	Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.
    99	
   100	β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.
   101	
   102	Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.
   103	
   104	
   105	# 4. Discussion
   106	
   107	XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.
   108	
   109	Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.
   110	
   111	The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.
   112	
   113	The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.
   114	
   115	Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.
   116	
   117	Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.
   118	
   119	The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.
   120	
   121	Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.
   122	
   123	Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.
   124	
   125	# 5. Conclusion
   126	
   127	XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.
   128	
   129	# List of Abbreviations
   130	
   131	CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.
   132	
   133	# Ethics Approval and Consent to Participate
   134	
   135	This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.
   136	
   137	# Human and Animal Rights
   138	
   139	No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.
   140	
   141	# Consent for Publication
   142	
   143	Not applicable.
   144	
   145	# Availability of Data and Materials
   146	
   147	Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.
   148	
   149	# Funding
   150	
   151	This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.
   152	
   153	# Conflict of Interest
   154	
   155	Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.
   156	
   157	# Acknowledgements
   158	
   159	Declared none.
   160	

exec
/bin/bash -lc "python - <<'PY'
from docx import Document
for f in ['01_Manuscript_EN_revised.docx','02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(f); s='\\n'.join(p.text for p in d.paragraphs); print(f, len(d.paragraphs),len(s), 'NSCLC:', 'non-small-cell lung cancer models' in s, 'power:',s.count('power above 99%')); print('tables',len(d.tables),'inline_shapes',len(d.inline_shapes))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 5961ms:
01_Manuscript_EN_revised.docx 111 38658 NSCLC: True power: 2
tables 0 inline_shapes 4
02_Manuscript_EN_revised_highlighted.docx 111 38658 NSCLC: True power: 2
tables 0 inline_shapes 4

codex
正文中已发现功效论证与实际检验对象不匹配，以及删文献后讨论段存在引文支持缺口。我正在核对编号覆盖、补充表是否实际随稿和关键数字的内部一致性。
exec
/bin/bash -lc "python - <<'PY'
import re
s=open('01_Manuscript_EN_revised.md').read(); body=s.split('# References')[0]; refs=s.split('# References')[1]; nums=[]
for x in re.findall(r'\\[(\\d+(?:\\s*[-,]\\s*\\d+)*)\\]',body):
 for p in x.split(','):
  z=p.split('-'); nums.extend(range(int(z[0]),int(z[-1])+1))
print('body citations',sorted(set(nums))); print('reference entries',re.findall(r'"'^'"\\[(\\d+)\\]',refs,re.M))
print('Tables only in supportive section',sorted(set(range(1,40))-set(int(n) for x in re.findall(r'T(\\d\\d)(?:[–-]T(\\d\\d))?',body.split('# Supportive/Supplementary Material')[0]) for n in (range(int(x[0]),int(x[1])+1) if x[1] else [int(x[0])]))))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 2000ms:
body citations [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27]
reference entries ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27']
Tables only in supportive section [34, 35]

codex
**判定：需修正后通过。** 稿件中“XYT、XKC 数据库候选基因集与两队列 PTC 表达差异存在富集关联”的限定性结论，与报告的结果方向一致；但当前稿件不能直接投稿。最严重的问题是用基于观察到的基因重叠结果计算的事后功效，宣称 24 对和 44 对样本“统计充分”。这一推论不成立。删除 Cao 等文献后，Discussion 也留下了一处明确的引文支持缺口。

本次只依据当前目录可见文件审核：[英文稿](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md)、两份 DOCX、构建脚本及 `figures/`。目录中**没有**稿件所称的 `05_Supplementary_Tables.xlsx`、`06_Supplementary_Figures.docx`、原始分析数据、分析代码或修订前稿件。因此，下面区分“正文可确认的问题”和“缺少文件，无法核实的问题”。

## 一、方法学与统计问题

1. **事后功效不能证明患者样本量充分。** [方法部分第 63 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称，在观察到的 OR 为 1.59–3.05 时，8 个 Fisher 检验的事后功效均超过 99%，由此认定队列规模对富集检验“statistically sufficient”。基因数是构成富集列联表的单位，不是 24 或 44 名患者的替代样本量。患者数影响差异表达检出的精度和稳定性，进而影响进入富集分析的基因集合；基因间相关性也没有被两比例 z 近似解决。用观察效应量计算的事后功效主要重复已有显著性信息，不能独立证明样本充分。

2. **功效计算的对象和推断范围表述矛盾。** 方法中“8 个”及 OR 1.59–3.05 对应的是两队列中 XYT、XKC 各两个背景的检验；全文同时还有 ZBM 检验。[Discussion 第 121 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)却写“each candidate-set test”均有超过 99% 的功效，紧接着又说小型 ZBM 集合功效较有限。两句范围不一致。报告也未提供逐检验输入、计算代码、单侧方向及多重校正如何纳入功效计算，无法复核“>99%”。

3. **差异表达和富集结果的不确定性无法仅靠富集 P 值概括。** 稿件先按 BH 校正 P 值及 `|log2FC| ≥1` 筛选差异基因，再以筛选结果作 Fisher 检验。该检验条件于已经得到的基因名单，未传播表达估计和阈值筛选的不确定性；基因相关性和不同基因的检出概率也可能影响结果。稿件第 119 行已承认部分限制，但不应在第 63、121 行用高功效结论抵消这些限制。应保留 OR、精确置信区间和两队列结果，并明确这是模型下的探索性重叠证据。

4. **候选集与疾病注释背景造成选择偏倚。** 三个候选集先与 12,987 个 GeneCards“Thyroid tumor”基因取交集，再开展 GO/KEGG 富集；例如 XYT 为 1,595 个疾病交集基因，随后报告甲状腺癌通路显著。该结果部分受事先按甲状腺肿瘤注释选基因的过程影响，不能作为独立机制验证。疾病限制背景改善了表达富集比较，但不能消除数据库覆盖、研究热度及基因相关性偏倚。正文已有提醒，结论应持续维持这一边界。

5. **XYT、XKC、ZBM 的结果不代表独立的药物效应。** 报告称 1,595 个 XYT 候选基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT 与 XKC 的显著结果因此有共享基因；这不是两次独立的药物效应验证，也不能推断方药协同或单味药贡献。两队列是独立患者数据，但使用相同数据库候选集和同一平台，可能共享系统偏倚。

6. **ZBM 未显著不等于无富集或与其他药物不同。** 两队列分别为 4/77 和 2/77 个差异基因，信息有限。稿件结论使用“inconclusive”是恰当的；摘要的“not significantly enriched”也可以保留，但不应改写为“无效”或“无关联”。

7. **表达复制有明确条件，但不能解释为治疗验证。** 536/666 指第一队列差异基因在第二队列同方向且再次达到相同阈值；83/111 是其中的 XYT 候选基因。它们支持表达结果的跨队列一致性，不证明这些基因受到中药调控。DIO1、TPO 等是查看结果后选出的示例，存在选择性展示风险；正文已披露，建议保持这一说明。

8. **药材与靶点定义限制可解释性和可重复性。** XYT 的历史名称匹配误纳入白毛夏枯草；剔除后 2,131 降为 2,128，疾病交集仍为 1,595。这个敏感性分析说明所报告的疾病交集未变，但不能替代方剂的准确药材、剂量、炮制和制剂定义。BindingDB 未按物种或亲和力限制，且纳入预测关联，故候选基因不应称为已验证的人体药物靶点。原始数据库版本与检索日期缺失、代码不公开，也妨碍完整复现。

9. **对接结果不能支持结合结论。** CYP3A4 受体缺少血红素，自动搜索区域亦未验证；−9.12 和 −9.68 kcal/mol 是对应设置下的评分，不是实测结合能。报告已承认这些问题，并将对接定位为探索性；这一限制必须保留。原筛选的 4P5A 也并非人 POLB，不能作为人靶点证据。

10. **分层结果不能证明辐射暴露效应。** GSE33630 两个暴露层各 22 对，XYT、XKC 层内富集均报告为校正后 P <0.001；但“两个分层均显著”不能证明暴露组之间相同或不同。稿件已明确未检验暴露与组织类型的交互作用，这一限定正确。

## 二、引文、摘要和版本核查

- **编号覆盖：通过；逐条文献元数据及旧版本残留：不能完全确认。** 正文使用了 1–27 全部编号，参考文献表也恰有 1–27，各编号均有正文对应，未发现超出 27 的数字引文。首次出现顺序为 26、27、25，与参考文献表顺序不一致；若期刊要求按首次引用顺序编号，必须整体重排。没有旧稿，不能据此证明所有旧编号语义均已清除。

- **新文献 25–27 的引用位置基本恰当。** [25] 用于 BH 多重检验校正，[26] 用于 fRMA，[27] 用于 R 软件，正文用途与各自题名相符。稿中 [25]、[26] 的 DOI 与题目中给定的 DOI 一致；[27] 是软件机构及版本年份式引文。由于本次按要求未查外部来源，不能独立确认三条的全部作者、页码、DOI 元数据，也不能确认 GSE60542 提交矩阵实际采用的归一化方法。

- **删除 Cao 等后，Discussion 有明确缺口。** [第 115 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)称既往 β-sitosterol 研究包括“非小细胞肺癌模型和桥本病炎症甲状腺细胞模型”，但唯一所引 [21] 的题名是夏枯草活性成分与桥本病甲状腺细胞研究；从当前可见参考文献信息，不能支持非小细胞肺癌模型这一分支，也不能仅凭题名确认其中所有 β-sitosterol 细节。应删除无支持的肺癌分句，或补入实际支持该分句的文献并重新核对编号。

- **摘要 Discussion 与正文结论基本一致。** 两者均将 XYT/XKC 结果限定为表达关联及后续功能研究线索，并否认已证明治疗效果。摘要“DIO1、TPO 加另外 81 个”与正文 83 个 XYT 复制候选在算术上相符。前提是附表 T39 确实包含这两个基因及另外 81 个；该表当前不可见，无法核验。

- **编辑要求的引文比例在当前列表中算术成立，但文献完整性未获外部验证。** 现有 27 条中，作者名含 Liu T 的 [6]、[17] 为 2/27＝7.4%；刊名为 *Nucleic Acids Research* 的 [5]–[8]、[12] 为 5/27＝18.5%。这只能确认当前列表的可见计数，不能确认删除前的比例或“同作者群”的完整判定。机构作者 [24] 也需要按期刊规则确认是否接受，不宜直接认定满足“所有文献完整作者列表”。

- **表格引用和附属文件尚未满足可核查条件。** 正文方法及结果部分引用了 T01–T33、T36–T39；T34、T35 只出现在文末 Supportive/Supplementary Material 清单，未见于相关方法或结果叙述。若编辑要求“所有表格在正文引用”，应将 T34、T35 加到对应分析段落，并请编辑确认文末清单是否足够。更关键的是，所称 T01–T39 工作簿和补充图 DOCX 均不在当前目录；仅有补充图 PNG，无法核查表格、图例、配对、2×2 列联表和 T39 名单。

- **与前版是否矛盾：无法判定。** 当前目录没有修订前稿及原始结果。正文内部可核算的 347＋319＝666、407＋338＝745、83＝2＋81，以及疾病集差值等数字一致；但这不等于已证明与前版或原始数据一致。

## 三、投稿前必须修复：按重要性排序

1. **删除或彻底重写两处“>99% 功效证明样本量充分”的表述。** 向编辑如实说明无先验功效计算、样本量由可用配对决定；报告效应量及置信区间，并承认患者样本量对差异表达检出和富集稳定性的限制。若保留任何事后近似计算，必须明确检验对象、参数、假设与局限，且不得据此宣称患者样本充分。

2. **补齐并核对实际投稿附件。** 提供 T01–T39 工作簿、补充图及图例；逐项复核患者配对、20,848 个基因、666/745 个差异基因、富集列联表和 OR、83 个复制候选，以及分层结果。当前缺件使这些核心数值无法独立核实。

3. **修复第 115 行的引文缺口。** 删除无可见文献支持的非小细胞肺癌表述，或补充准确文献；同步核对 [21] 对桥本病及 β-sitosterol 表述的实际支持范围。

4. **处理 T34、T35 的正文引用，并复核所有附件交叉引用。** 将其放入对应方法或结果段，确保编辑能在正文找到每张表的用途。

5. **核对参考文献的首次出现顺序及完整元数据。** 特别核实 25–27、机构作者 [24]、PDB 条目的引用格式；如按首次出现顺序编号，则全文和文献表一并重排。

6. **保留并强化解释边界。** 将结果限定为数据库候选集与 PTC 组织表达差异的探索性关联；不得将对接评分、通路富集或跨队列复制表述为中药疗效、直接结合或临床获益。

7. **用修订前稿、原始分析及附件做版本对照。** 核查样本数、筛选阈值、基因数、效应量、图表和声明；在这些材料不可见的情况下，不能宣称“与之前版本无矛盾”。
tokens used
26,156
**判定：需修正后通过。** 稿件中“XYT、XKC 数据库候选基因集与两队列 PTC 表达差异存在富集关联”的限定性结论，与报告的结果方向一致；但当前稿件不能直接投稿。最严重的问题是用基于观察到的基因重叠结果计算的事后功效，宣称 24 对和 44 对样本“统计充分”。这一推论不成立。删除 Cao 等文献后，Discussion 也留下了一处明确的引文支持缺口。

本次只依据当前目录可见文件审核：[英文稿](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md)、两份 DOCX、构建脚本及 `figures/`。目录中**没有**稿件所称的 `05_Supplementary_Tables.xlsx`、`06_Supplementary_Figures.docx`、原始分析数据、分析代码或修订前稿件。因此，下面区分“正文可确认的问题”和“缺少文件，无法核实的问题”。

## 一、方法学与统计问题

1. **事后功效不能证明患者样本量充分。** [方法部分第 63 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称，在观察到的 OR 为 1.59–3.05 时，8 个 Fisher 检验的事后功效均超过 99%，由此认定队列规模对富集检验“statistically sufficient”。基因数是构成富集列联表的单位，不是 24 或 44 名患者的替代样本量。患者数影响差异表达检出的精度和稳定性，进而影响进入富集分析的基因集合；基因间相关性也没有被两比例 z 近似解决。用观察效应量计算的事后功效主要重复已有显著性信息，不能独立证明样本充分。

2. **功效计算的对象和推断范围表述矛盾。** 方法中“8 个”及 OR 1.59–3.05 对应的是两队列中 XYT、XKC 各两个背景的检验；全文同时还有 ZBM 检验。[Discussion 第 121 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)却写“each candidate-set test”均有超过 99% 的功效，紧接着又说小型 ZBM 集合功效较有限。两句范围不一致。报告也未提供逐检验输入、计算代码、单侧方向及多重校正如何纳入功效计算，无法复核“>99%”。

3. **差异表达和富集结果的不确定性无法仅靠富集 P 值概括。** 稿件先按 BH 校正 P 值及 `|log2FC| ≥1` 筛选差异基因，再以筛选结果作 Fisher 检验。该检验条件于已经得到的基因名单，未传播表达估计和阈值筛选的不确定性；基因相关性和不同基因的检出概率也可能影响结果。稿件第 119 行已承认部分限制，但不应在第 63、121 行用高功效结论抵消这些限制。应保留 OR、精确置信区间和两队列结果，并明确这是模型下的探索性重叠证据。

4. **候选集与疾病注释背景造成选择偏倚。** 三个候选集先与 12,987 个 GeneCards“Thyroid tumor”基因取交集，再开展 GO/KEGG 富集；例如 XYT 为 1,595 个疾病交集基因，随后报告甲状腺癌通路显著。该结果部分受事先按甲状腺肿瘤注释选基因的过程影响，不能作为独立机制验证。疾病限制背景改善了表达富集比较，但不能消除数据库覆盖、研究热度及基因相关性偏倚。正文已有提醒，结论应持续维持这一边界。

5. **XYT、XKC、ZBM 的结果不代表独立的药物效应。** 报告称 1,595 个 XYT 候选基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT 与 XKC 的显著结果因此有共享基因；这不是两次独立的药物效应验证，也不能推断方药协同或单味药贡献。两队列是独立患者数据，但使用相同数据库候选集和同一平台，可能共享系统偏倚。

6. **ZBM 未显著不等于无富集或与其他药物不同。** 两队列分别为 4/77 和 2/77 个差异基因，信息有限。稿件结论使用“inconclusive”是恰当的；摘要的“not significantly enriched”也可以保留，但不应改写为“无效”或“无关联”。

7. **表达复制有明确条件，但不能解释为治疗验证。** 536/666 指第一队列差异基因在第二队列同方向且再次达到相同阈值；83/111 是其中的 XYT 候选基因。它们支持表达结果的跨队列一致性，不证明这些基因受到中药调控。DIO1、TPO 等是查看结果后选出的示例，存在选择性展示风险；正文已披露，建议保持这一说明。

8. **药材与靶点定义限制可解释性和可重复性。** XYT 的历史名称匹配误纳入白毛夏枯草；剔除后 2,131 降为 2,128，疾病交集仍为 1,595。这个敏感性分析说明所报告的疾病交集未变，但不能替代方剂的准确药材、剂量、炮制和制剂定义。BindingDB 未按物种或亲和力限制，且纳入预测关联，故候选基因不应称为已验证的人体药物靶点。原始数据库版本与检索日期缺失、代码不公开，也妨碍完整复现。

9. **对接结果不能支持结合结论。** CYP3A4 受体缺少血红素，自动搜索区域亦未验证；−9.12 和 −9.68 kcal/mol 是对应设置下的评分，不是实测结合能。报告已承认这些问题，并将对接定位为探索性；这一限制必须保留。原筛选的 4P5A 也并非人 POLB，不能作为人靶点证据。

10. **分层结果不能证明辐射暴露效应。** GSE33630 两个暴露层各 22 对，XYT、XKC 层内富集均报告为校正后 P <0.001；但“两个分层均显著”不能证明暴露组之间相同或不同。稿件已明确未检验暴露与组织类型的交互作用，这一限定正确。

## 二、引文、摘要和版本核查

- **编号覆盖：通过；逐条文献元数据及旧版本残留：不能完全确认。** 正文使用了 1–27 全部编号，参考文献表也恰有 1–27，各编号均有正文对应，未发现超出 27 的数字引文。首次出现顺序为 26、27、25，与参考文献表顺序不一致；若期刊要求按首次引用顺序编号，必须整体重排。没有旧稿，不能据此证明所有旧编号语义均已清除。

- **新文献 25–27 的引用位置基本恰当。** [25] 用于 BH 多重检验校正，[26] 用于 fRMA，[27] 用于 R 软件，正文用途与各自题名相符。稿中 [25]、[26] 的 DOI 与题目中给定的 DOI 一致；[27] 是软件机构及版本年份式引文。由于本次按要求未查外部来源，不能独立确认三条的全部作者、页码、DOI 元数据，也不能确认 GSE60542 提交矩阵实际采用的归一化方法。

- **删除 Cao 等后，Discussion 有明确缺口。** [第 115 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)称既往 β-sitosterol 研究包括“非小细胞肺癌模型和桥本病炎症甲状腺细胞模型”，但唯一所引 [21] 的题名是夏枯草活性成分与桥本病甲状腺细胞研究；从当前可见参考文献信息，不能支持非小细胞肺癌模型这一分支，也不能仅凭题名确认其中所有 β-sitosterol 细节。应删除无支持的肺癌分句，或补入实际支持该分句的文献并重新核对编号。

- **摘要 Discussion 与正文结论基本一致。** 两者均将 XYT/XKC 结果限定为表达关联及后续功能研究线索，并否认已证明治疗效果。摘要“DIO1、TPO 加另外 81 个”与正文 83 个 XYT 复制候选在算术上相符。前提是附表 T39 确实包含这两个基因及另外 81 个；该表当前不可见，无法核验。

- **编辑要求的引文比例在当前列表中算术成立，但文献完整性未获外部验证。** 现有 27 条中，作者名含 Liu T 的 [6]、[17] 为 2/27＝7.4%；刊名为 *Nucleic Acids Research* 的 [5]–[8]、[12] 为 5/27＝18.5%。这只能确认当前列表的可见计数，不能确认删除前的比例或“同作者群”的完整判定。机构作者 [24] 也需要按期刊规则确认是否接受，不宜直接认定满足“所有文献完整作者列表”。

- **表格引用和附属文件尚未满足可核查条件。** 正文方法及结果部分引用了 T01–T33、T36–T39；T34、T35 只出现在文末 Supportive/Supplementary Material 清单，未见于相关方法或结果叙述。若编辑要求“所有表格在正文引用”，应将 T34、T35 加到对应分析段落，并请编辑确认文末清单是否足够。更关键的是，所称 T01–T39 工作簿和补充图 DOCX 均不在当前目录；仅有补充图 PNG，无法核查表格、图例、配对、2×2 列联表和 T39 名单。

- **与前版是否矛盾：无法判定。** 当前目录没有修订前稿及原始结果。正文内部可核算的 347＋319＝666、407＋338＝745、83＝2＋81，以及疾病集差值等数字一致；但这不等于已证明与前版或原始数据一致。

## 三、投稿前必须修复：按重要性排序

1. **删除或彻底重写两处“>99% 功效证明样本量充分”的表述。** 向编辑如实说明无先验功效计算、样本量由可用配对决定；报告效应量及置信区间，并承认患者样本量对差异表达检出和富集稳定性的限制。若保留任何事后近似计算，必须明确检验对象、参数、假设与局限，且不得据此宣称患者样本充分。

2. **补齐并核对实际投稿附件。** 提供 T01–T39 工作簿、补充图及图例；逐项复核患者配对、20,848 个基因、666/745 个差异基因、富集列联表和 OR、83 个复制候选，以及分层结果。当前缺件使这些核心数值无法独立核实。

3. **修复第 115 行的引文缺口。** 删除无可见文献支持的非小细胞肺癌表述，或补充准确文献；同步核对 [21] 对桥本病及 β-sitosterol 表述的实际支持范围。

4. **处理 T34、T35 的正文引用，并复核所有附件交叉引用。** 将其放入对应方法或结果段，确保编辑能在正文找到每张表的用途。

5. **核对参考文献的首次出现顺序及完整元数据。** 特别核实 25–27、机构作者 [24]、PDB 条目的引用格式；如按首次出现顺序编号，则全文和文献表一并重排。

6. **保留并强化解释边界。** 将结果限定为数据库候选集与 PTC 组织表达差异的探索性关联；不得将对接评分、通路富集或跨队列复制表述为中药疗效、直接结合或临床获益。

7. **用修订前稿、原始分析及附件做版本对照。** 核查样本数、筛选阈值、基因数、效应量、图表和声明；在这些材料不可见的情况下，不能宣称“与之前版本无矛盾”。
```
# Codex 评审意见（2026-11-13 19:31:44）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4aa-6091-7763-92a4-70f901a33862
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 01_Manuscript_EN_revised.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。Second-round confirmation review. In the first round you flagged 6 issues: (1) post-hoc power wording overreaching into a priori sample-size justification, (2) unsupported non-small-cell lung cancer claim for beta-sitosterol, (3) missing in-text citations for supplementary tables T34-T35, (4) reference numbering not in order of first appearance, (5) title mismatch between portal and title page, (6) absolute phrasing like 'mandatory/cannot be replaced' in the response letter. All were addressed: power wording is now conditional (post hoc, gene-count-based, XYT/XKC eight tests only, ZBM lower); the NSCLC clause was deleted; Methods cites T18-T19, T30-T31, T34-T38; references were renumbered so first-appearance order is exactly 1..27 (script-verified); response letter point 9 notes the title and asks to align the portal; absolute phrasing softened. Please verify the fixes are correct and complete, and give a final PASS/FAIL.
codex
我会先核对修订稿和当前目录中的附属文件，逐项验证六处修改，再审查方法、统计和结论是否一致。
exec
/bin/bash -lc "rg --files -g '"'!.*'"'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1124ms:
10_build_manuscript.py
02_Manuscript_EN_revised_highlighted.docx
figures/Graphical_Abstract.png
figures/Supplementary_Figure_S2_docking.png
figures/Supplementary_Figure_S1_gene_overlap.png
01_Manuscript_EN_revised.md
01_Manuscript_EN_revised.docx
01_Manuscript_EN_revised.md.codex_review.md
figures/Figure_2_GO.png
figures/Figure_4_GSE60542.png
figures/Figure_3_KEGG.png
figures/Figure_1_workflow.png
figures/Supplementary_Figure_S3_GSE33630.png

exec
/bin/bash -lc 'cat 01_Manuscript_EN_revised.md.codex_review.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
exec
/bin/bash -lc 'cat 01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
exec
/bin/bash -lc 'ls -la' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 960ms:
total 2748
drwxrwxr-x 7 zhiyu zhiyu    4096 Nov 13 19:31 .
drwxrwxr-x 9 zhiyu zhiyu    4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:31 .agents
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:31 .aws
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:31 .codex
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:31 .git
-rw-rw-r-- 1 zhiyu zhiyu 1330077 Nov 13 19:26 01_Manuscript_EN_revised.docx
-rw-rw-r-- 1 zhiyu zhiyu   39416 Nov 13 19:25 01_Manuscript_EN_revised.md
-rw-rw-r-- 1 zhiyu zhiyu   92375 Nov 13 19:20 01_Manuscript_EN_revised.md.codex_review.md
-rw-rw-r-- 1 zhiyu zhiyu 1329872 Nov 13 19:26 02_Manuscript_EN_revised_highlighted.docx
-rw-rw-r-- 1 zhiyu zhiyu    3056 Nov 13 19:26 10_build_manuscript.py
drwxrwxr-x 2 zhiyu zhiyu    4096 Nov 13 09:07 figures

 succeeded in 962ms:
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

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [12] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T34–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [13] with limma 3.58.1 and robust empirical Bayes moderation [14]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [15] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight Fisher tests for the XYT and XKC sets (the two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05); this describes the power of the gene-count-based over-representation tests as analysed, not a justification of the patient sample size by prior design, and power for the small ZBM set is lower.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [16]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [15] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [17], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [18, 19]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [20]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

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

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [21]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [22]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [23], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier work on bioactive components of Prunella vulgaris (the plant source of Xia Ku Cao) offers useful context but was conducted in inflammatory thyrocyte models of Hashimoto's disease rather than in thyroid cancer [24]; it does not establish the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [25, 26], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [27]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; the post hoc description above indicates that the gene-count-based enrichment tests for the XYT and XKC sets were well powered conditional on the observed differential-expression counts, but this does not by itself establish patient-level power, and power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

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

[12] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[13] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

[14] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[15] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[16] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[17] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[18] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[19] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[20] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[21] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[22] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[23] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[24] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[25] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[26] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[27] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

 succeeded in 964ms:
# Codex 评审意见（2026-11-13 19:20:38）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4a1-aae0-7961-b76e-009bf118bc00
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 01_Manuscript_EN_revised.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。这是投稿期刊 Combinatorial Chemistry & High Throughput Screening (Bentham) 修回稿 MPS-CCHTS-2026-18 的第三次审核。背景：本稿因编辑部初审（非同行评审）被要求修改：(1)摘要需加Discussion标题段；(2)所有表格含补充表T01-T39需正文引用；(3)需说明GSE60542(24对)/GSE33630(44对)队列规模对过表征富集检验的统计充分性（无先验功效计算，我们补了post hoc功效>99%的两比例z近似论证）；(4)文献问题：T.Liu同作者群引用3篇12%→删1篇至2篇7.4%；Nucleic Acids Res 6篇24%→删RCSB PDB引用、PDB条目直接引用后5篇18.5%，另新增BH1995/fRMA/R三篇；(5)所有文献改为完整作者列表+卷期页+DOI；(6)标题页加ORCID与所有作者邮箱。重点核查：①引用编号27条与正文一一对应且无旧编号残留；②新引用25(Benjamini&Hochberg 1995, doi:10.1111/j.2517-6161.1995.tb02031.x)、26(McCall fRMA 2010, doi:10.1093/biostatistics/kxp059)、27(R Core Team 2023)的准确性与引用位置恰当性；③post hoc功效论证的统计表述是否严谨无夸大；④摘要Discussion段与正文结论一致；⑤删去Cao et al. 2024后Discussion相关表述是否仍成立；⑥有无任何数据、数值、声明与之前版本矛盾。同目录figures/为正文图片。请给出逐条问题清单和三档判定。
codex
我会先核对正文、参考文献和目录中的附属文件，再逐项检查功效论证、图表引用与版本间的数据一致性。
exec
/bin/bash -lc "pwd && rg --files -g '"'!*.png'"' -g '"'!*.jpg'"' -g '"'!*.tif'"' -g '"'!*.tiff'"' -g '"'!*.pdf'"' | head -200" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1985ms:
/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
10_build_manuscript.py
02_Manuscript_EN_revised_highlighted.docx
01_Manuscript_EN_revised.docx
01_Manuscript_EN_revised.md

exec
/bin/bash -lc 'ls -la && find figures -maxdepth 2 -type f 2>/dev/null && wc -l 01_Manuscript_EN_revised.md && cat 01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1968ms:
total 2656
drwxrwxr-x 7 zhiyu zhiyu    4096 Nov 13 19:19 .
drwxrwxr-x 9 zhiyu zhiyu    4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .agents
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .aws
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .codex
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:19 .git
-rw-rw-r-- 1 zhiyu zhiyu 1330038 Nov 13 09:37 01_Manuscript_EN_revised.docx
-rw-rw-r-- 1 zhiyu zhiyu   39219 Nov 13 09:37 01_Manuscript_EN_revised.md
-rw-rw-r-- 1 zhiyu zhiyu 1329832 Nov 13 09:37 02_Manuscript_EN_revised_highlighted.docx
-rw-rw-r-- 1 zhiyu zhiyu    3064 Nov 13 09:31 10_build_manuscript.py
drwxrwxr-x 2 zhiyu zhiyu    4096 Nov 13 09:07 figures
figures/Supplementary_Figure_S1_gene_overlap.png
figures/Supplementary_Figure_S2_docking.png
figures/Graphical_Abstract.png
figures/Figure_3_KEGG.png
figures/Figure_4_GSE60542.png
figures/Figure_2_GO.png
figures/Figure_1_workflow.png
figures/Supplementary_Figure_S3_GSE33630.png
223 01_Manuscript_EN_revised.md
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

exec
/bin/bash -lc "nl -ba 01_Manuscript_EN_revised.md | sed -n '55,160p'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1391ms:
    55	Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).
    56	
    57	The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.
    58	
    59	Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.
    60	
    61	Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [26] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T36–T38).
    62	
    63	Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [27] with limma 3.58.1 and robust empirical Bayes moderation [12]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [25] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. The over-representation tests, however, draw their inferential unit from genome-wide gene counts (20,848 measured genes, of which 10,655 were disease-listed): at the observed odds ratios (1.59–3.05) the eight candidate-set Fisher tests had post hoc power above 99% at α = 0.05 (two-proportion z approximation), indicating that the included cohort sizes are statistically sufficient for these enrichment tests.
    64	
    65	Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [13]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [25] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.
    66	
    67	The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.
    68	
    69	Ligands were prepared with Open Babel [14], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [15, 16]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [17]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.
    70	
    71	OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.
    72	
    73	# 3. Results
    74	
    75	The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.
    76	
    77	
    78	GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.
    79	
    80	![](figures/Figure_2_GO.png){height=8.4in}
    81	
    82	**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.
    83	
    84	KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).
    85	
    86	![](figures/Figure_3_KEGG.png)
    87	
    88	**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.
    89	
    90	**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.
    91	
    92	![](figures/Figure_4_GSE60542.png)
    93	
    94	**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.
    95	
    96	GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.
    97	
    98	Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.
    99	
   100	β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.
   101	
   102	Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.
   103	
   104	
   105	# 4. Discussion
   106	
   107	XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.
   108	
   109	Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.
   110	
   111	The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [18]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [19]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.
   112	
   113	The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [20], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.
   114	
   115	Earlier β-sitosterol studies offer useful context but were done in different systems, including non-small-cell lung cancer models and inflammatory thyrocyte models of Hashimoto's disease [21]; neither establishes the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [22, 23], but whether the selected herbs modulate them was not measured here.
   116	
   117	Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [24]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.
   118	
   119	The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.
   120	
   121	Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; because the enrichment inference rests on genome-wide gene counts, the included pairs nonetheless provided post hoc power above 99% for each candidate-set test at the observed effect sizes, although power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.
   122	
   123	Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.
   124	
   125	# 5. Conclusion
   126	
   127	XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.
   128	
   129	# List of Abbreviations
   130	
   131	CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.
   132	
   133	# Ethics Approval and Consent to Participate
   134	
   135	This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.
   136	
   137	# Human and Animal Rights
   138	
   139	No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.
   140	
   141	# Consent for Publication
   142	
   143	Not applicable.
   144	
   145	# Availability of Data and Materials
   146	
   147	Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.
   148	
   149	# Funding
   150	
   151	This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.
   152	
   153	# Conflict of Interest
   154	
   155	Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.
   156	
   157	# Acknowledgements
   158	
   159	Declared none.
   160	

exec
/bin/bash -lc "python - <<'PY'
from docx import Document
for f in ['01_Manuscript_EN_revised.docx','02_Manuscript_EN_revised_highlighted.docx']:
 d=Document(f); s='\\n'.join(p.text for p in d.paragraphs); print(f, len(d.paragraphs),len(s), 'NSCLC:', 'non-small-cell lung cancer models' in s, 'power:',s.count('power above 99%')); print('tables',len(d.tables),'inline_shapes',len(d.inline_shapes))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 5961ms:
01_Manuscript_EN_revised.docx 111 38658 NSCLC: True power: 2
tables 0 inline_shapes 4
02_Manuscript_EN_revised_highlighted.docx 111 38658 NSCLC: True power: 2
tables 0 inline_shapes 4

codex
正文中已发现功效论证与实际检验对象不匹配，以及删文献后讨论段存在引文支持缺口。我正在核对编号覆盖、补充表是否实际随稿和关键数字的内部一致性。
exec
/bin/bash -lc "python - <<'PY'
import re
s=open('01_Manuscript_EN_revised.md').read(); body=s.split('# References')[0]; refs=s.split('# References')[1]; nums=[]
for x in re.findall(r'\\[(\\d+(?:\\s*[-,]\\s*\\d+)*)\\]',body):
 for p in x.split(','):
  z=p.split('-'); nums.extend(range(int(z[0]),int(z[-1])+1))
print('body citations',sorted(set(nums))); print('reference entries',re.findall(r'"'^'"\\[(\\d+)\\]',refs,re.M))
print('Tables only in supportive section',sorted(set(range(1,40))-set(int(n) for x in re.findall(r'T(\\d\\d)(?:[–-]T(\\d\\d))?',body.split('# Supportive/Supplementary Material')[0]) for n in (range(int(x[0]),int(x[1])+1) if x[1] else [int(x[0])]))))
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 2000ms:
body citations [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27]
reference entries ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12', '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', '23', '24', '25', '26', '27']
Tables only in supportive section [34, 35]

codex
**判定：需修正后通过。** 稿件中“XYT、XKC 数据库候选基因集与两队列 PTC 表达差异存在富集关联”的限定性结论，与报告的结果方向一致；但当前稿件不能直接投稿。最严重的问题是用基于观察到的基因重叠结果计算的事后功效，宣称 24 对和 44 对样本“统计充分”。这一推论不成立。删除 Cao 等文献后，Discussion 也留下了一处明确的引文支持缺口。

本次只依据当前目录可见文件审核：[英文稿](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md)、两份 DOCX、构建脚本及 `figures/`。目录中**没有**稿件所称的 `05_Supplementary_Tables.xlsx`、`06_Supplementary_Figures.docx`、原始分析数据、分析代码或修订前稿件。因此，下面区分“正文可确认的问题”和“缺少文件，无法核实的问题”。

## 一、方法学与统计问题

1. **事后功效不能证明患者样本量充分。** [方法部分第 63 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称，在观察到的 OR 为 1.59–3.05 时，8 个 Fisher 检验的事后功效均超过 99%，由此认定队列规模对富集检验“statistically sufficient”。基因数是构成富集列联表的单位，不是 24 或 44 名患者的替代样本量。患者数影响差异表达检出的精度和稳定性，进而影响进入富集分析的基因集合；基因间相关性也没有被两比例 z 近似解决。用观察效应量计算的事后功效主要重复已有显著性信息，不能独立证明样本充分。

2. **功效计算的对象和推断范围表述矛盾。** 方法中“8 个”及 OR 1.59–3.05 对应的是两队列中 XYT、XKC 各两个背景的检验；全文同时还有 ZBM 检验。[Discussion 第 121 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)却写“each candidate-set test”均有超过 99% 的功效，紧接着又说小型 ZBM 集合功效较有限。两句范围不一致。报告也未提供逐检验输入、计算代码、单侧方向及多重校正如何纳入功效计算，无法复核“>99%”。

3. **差异表达和富集结果的不确定性无法仅靠富集 P 值概括。** 稿件先按 BH 校正 P 值及 `|log2FC| ≥1` 筛选差异基因，再以筛选结果作 Fisher 检验。该检验条件于已经得到的基因名单，未传播表达估计和阈值筛选的不确定性；基因相关性和不同基因的检出概率也可能影响结果。稿件第 119 行已承认部分限制，但不应在第 63、121 行用高功效结论抵消这些限制。应保留 OR、精确置信区间和两队列结果，并明确这是模型下的探索性重叠证据。

4. **候选集与疾病注释背景造成选择偏倚。** 三个候选集先与 12,987 个 GeneCards“Thyroid tumor”基因取交集，再开展 GO/KEGG 富集；例如 XYT 为 1,595 个疾病交集基因，随后报告甲状腺癌通路显著。该结果部分受事先按甲状腺肿瘤注释选基因的过程影响，不能作为独立机制验证。疾病限制背景改善了表达富集比较，但不能消除数据库覆盖、研究热度及基因相关性偏倚。正文已有提醒，结论应持续维持这一边界。

5. **XYT、XKC、ZBM 的结果不代表独立的药物效应。** 报告称 1,595 个 XYT 候选基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT 与 XKC 的显著结果因此有共享基因；这不是两次独立的药物效应验证，也不能推断方药协同或单味药贡献。两队列是独立患者数据，但使用相同数据库候选集和同一平台，可能共享系统偏倚。

6. **ZBM 未显著不等于无富集或与其他药物不同。** 两队列分别为 4/77 和 2/77 个差异基因，信息有限。稿件结论使用“inconclusive”是恰当的；摘要的“not significantly enriched”也可以保留，但不应改写为“无效”或“无关联”。

7. **表达复制有明确条件，但不能解释为治疗验证。** 536/666 指第一队列差异基因在第二队列同方向且再次达到相同阈值；83/111 是其中的 XYT 候选基因。它们支持表达结果的跨队列一致性，不证明这些基因受到中药调控。DIO1、TPO 等是查看结果后选出的示例，存在选择性展示风险；正文已披露，建议保持这一说明。

8. **药材与靶点定义限制可解释性和可重复性。** XYT 的历史名称匹配误纳入白毛夏枯草；剔除后 2,131 降为 2,128，疾病交集仍为 1,595。这个敏感性分析说明所报告的疾病交集未变，但不能替代方剂的准确药材、剂量、炮制和制剂定义。BindingDB 未按物种或亲和力限制，且纳入预测关联，故候选基因不应称为已验证的人体药物靶点。原始数据库版本与检索日期缺失、代码不公开，也妨碍完整复现。

9. **对接结果不能支持结合结论。** CYP3A4 受体缺少血红素，自动搜索区域亦未验证；−9.12 和 −9.68 kcal/mol 是对应设置下的评分，不是实测结合能。报告已承认这些问题，并将对接定位为探索性；这一限制必须保留。原筛选的 4P5A 也并非人 POLB，不能作为人靶点证据。

10. **分层结果不能证明辐射暴露效应。** GSE33630 两个暴露层各 22 对，XYT、XKC 层内富集均报告为校正后 P <0.001；但“两个分层均显著”不能证明暴露组之间相同或不同。稿件已明确未检验暴露与组织类型的交互作用，这一限定正确。

## 二、引文、摘要和版本核查

- **编号覆盖：通过；逐条文献元数据及旧版本残留：不能完全确认。** 正文使用了 1–27 全部编号，参考文献表也恰有 1–27，各编号均有正文对应，未发现超出 27 的数字引文。首次出现顺序为 26、27、25，与参考文献表顺序不一致；若期刊要求按首次引用顺序编号，必须整体重排。没有旧稿，不能据此证明所有旧编号语义均已清除。

- **新文献 25–27 的引用位置基本恰当。** [25] 用于 BH 多重检验校正，[26] 用于 fRMA，[27] 用于 R 软件，正文用途与各自题名相符。稿中 [25]、[26] 的 DOI 与题目中给定的 DOI 一致；[27] 是软件机构及版本年份式引文。由于本次按要求未查外部来源，不能独立确认三条的全部作者、页码、DOI 元数据，也不能确认 GSE60542 提交矩阵实际采用的归一化方法。

- **删除 Cao 等后，Discussion 有明确缺口。** [第 115 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)称既往 β-sitosterol 研究包括“非小细胞肺癌模型和桥本病炎症甲状腺细胞模型”，但唯一所引 [21] 的题名是夏枯草活性成分与桥本病甲状腺细胞研究；从当前可见参考文献信息，不能支持非小细胞肺癌模型这一分支，也不能仅凭题名确认其中所有 β-sitosterol 细节。应删除无支持的肺癌分句，或补入实际支持该分句的文献并重新核对编号。

- **摘要 Discussion 与正文结论基本一致。** 两者均将 XYT/XKC 结果限定为表达关联及后续功能研究线索，并否认已证明治疗效果。摘要“DIO1、TPO 加另外 81 个”与正文 83 个 XYT 复制候选在算术上相符。前提是附表 T39 确实包含这两个基因及另外 81 个；该表当前不可见，无法核验。

- **编辑要求的引文比例在当前列表中算术成立，但文献完整性未获外部验证。** 现有 27 条中，作者名含 Liu T 的 [6]、[17] 为 2/27＝7.4%；刊名为 *Nucleic Acids Research* 的 [5]–[8]、[12] 为 5/27＝18.5%。这只能确认当前列表的可见计数，不能确认删除前的比例或“同作者群”的完整判定。机构作者 [24] 也需要按期刊规则确认是否接受，不宜直接认定满足“所有文献完整作者列表”。

- **表格引用和附属文件尚未满足可核查条件。** 正文方法及结果部分引用了 T01–T33、T36–T39；T34、T35 只出现在文末 Supportive/Supplementary Material 清单，未见于相关方法或结果叙述。若编辑要求“所有表格在正文引用”，应将 T34、T35 加到对应分析段落，并请编辑确认文末清单是否足够。更关键的是，所称 T01–T39 工作簿和补充图 DOCX 均不在当前目录；仅有补充图 PNG，无法核查表格、图例、配对、2×2 列联表和 T39 名单。

- **与前版是否矛盾：无法判定。** 当前目录没有修订前稿及原始结果。正文内部可核算的 347＋319＝666、407＋338＝745、83＝2＋81，以及疾病集差值等数字一致；但这不等于已证明与前版或原始数据一致。

## 三、投稿前必须修复：按重要性排序

1. **删除或彻底重写两处“>99% 功效证明样本量充分”的表述。** 向编辑如实说明无先验功效计算、样本量由可用配对决定；报告效应量及置信区间，并承认患者样本量对差异表达检出和富集稳定性的限制。若保留任何事后近似计算，必须明确检验对象、参数、假设与局限，且不得据此宣称患者样本充分。

2. **补齐并核对实际投稿附件。** 提供 T01–T39 工作簿、补充图及图例；逐项复核患者配对、20,848 个基因、666/745 个差异基因、富集列联表和 OR、83 个复制候选，以及分层结果。当前缺件使这些核心数值无法独立核实。

3. **修复第 115 行的引文缺口。** 删除无可见文献支持的非小细胞肺癌表述，或补充准确文献；同步核对 [21] 对桥本病及 β-sitosterol 表述的实际支持范围。

4. **处理 T34、T35 的正文引用，并复核所有附件交叉引用。** 将其放入对应方法或结果段，确保编辑能在正文找到每张表的用途。

5. **核对参考文献的首次出现顺序及完整元数据。** 特别核实 25–27、机构作者 [24]、PDB 条目的引用格式；如按首次出现顺序编号，则全文和文献表一并重排。

6. **保留并强化解释边界。** 将结果限定为数据库候选集与 PTC 组织表达差异的探索性关联；不得将对接评分、通路富集或跨队列复制表述为中药疗效、直接结合或临床获益。

7. **用修订前稿、原始分析及附件做版本对照。** 核查样本数、筛选阈值、基因数、效应量、图表和声明；在这些材料不可见的情况下，不能宣称“与之前版本无矛盾”。
tokens used
26,156
**判定：需修正后通过。** 稿件中“XYT、XKC 数据库候选基因集与两队列 PTC 表达差异存在富集关联”的限定性结论，与报告的结果方向一致；但当前稿件不能直接投稿。最严重的问题是用基于观察到的基因重叠结果计算的事后功效，宣称 24 对和 44 对样本“统计充分”。这一推论不成立。删除 Cao 等文献后，Discussion 也留下了一处明确的引文支持缺口。

本次只依据当前目录可见文件审核：[英文稿](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md)、两份 DOCX、构建脚本及 `figures/`。目录中**没有**稿件所称的 `05_Supplementary_Tables.xlsx`、`06_Supplementary_Figures.docx`、原始分析数据、分析代码或修订前稿件。因此，下面区分“正文可确认的问题”和“缺少文件，无法核实的问题”。

## 一、方法学与统计问题

1. **事后功效不能证明患者样本量充分。** [方法部分第 63 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称，在观察到的 OR 为 1.59–3.05 时，8 个 Fisher 检验的事后功效均超过 99%，由此认定队列规模对富集检验“statistically sufficient”。基因数是构成富集列联表的单位，不是 24 或 44 名患者的替代样本量。患者数影响差异表达检出的精度和稳定性，进而影响进入富集分析的基因集合；基因间相关性也没有被两比例 z 近似解决。用观察效应量计算的事后功效主要重复已有显著性信息，不能独立证明样本充分。

2. **功效计算的对象和推断范围表述矛盾。** 方法中“8 个”及 OR 1.59–3.05 对应的是两队列中 XYT、XKC 各两个背景的检验；全文同时还有 ZBM 检验。[Discussion 第 121 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)却写“each candidate-set test”均有超过 99% 的功效，紧接着又说小型 ZBM 集合功效较有限。两句范围不一致。报告也未提供逐检验输入、计算代码、单侧方向及多重校正如何纳入功效计算，无法复核“>99%”。

3. **差异表达和富集结果的不确定性无法仅靠富集 P 值概括。** 稿件先按 BH 校正 P 值及 `|log2FC| ≥1` 筛选差异基因，再以筛选结果作 Fisher 检验。该检验条件于已经得到的基因名单，未传播表达估计和阈值筛选的不确定性；基因相关性和不同基因的检出概率也可能影响结果。稿件第 119 行已承认部分限制，但不应在第 63、121 行用高功效结论抵消这些限制。应保留 OR、精确置信区间和两队列结果，并明确这是模型下的探索性重叠证据。

4. **候选集与疾病注释背景造成选择偏倚。** 三个候选集先与 12,987 个 GeneCards“Thyroid tumor”基因取交集，再开展 GO/KEGG 富集；例如 XYT 为 1,595 个疾病交集基因，随后报告甲状腺癌通路显著。该结果部分受事先按甲状腺肿瘤注释选基因的过程影响，不能作为独立机制验证。疾病限制背景改善了表达富集比较，但不能消除数据库覆盖、研究热度及基因相关性偏倚。正文已有提醒，结论应持续维持这一边界。

5. **XYT、XKC、ZBM 的结果不代表独立的药物效应。** 报告称 1,595 个 XYT 候选基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT 与 XKC 的显著结果因此有共享基因；这不是两次独立的药物效应验证，也不能推断方药协同或单味药贡献。两队列是独立患者数据，但使用相同数据库候选集和同一平台，可能共享系统偏倚。

6. **ZBM 未显著不等于无富集或与其他药物不同。** 两队列分别为 4/77 和 2/77 个差异基因，信息有限。稿件结论使用“inconclusive”是恰当的；摘要的“not significantly enriched”也可以保留，但不应改写为“无效”或“无关联”。

7. **表达复制有明确条件，但不能解释为治疗验证。** 536/666 指第一队列差异基因在第二队列同方向且再次达到相同阈值；83/111 是其中的 XYT 候选基因。它们支持表达结果的跨队列一致性，不证明这些基因受到中药调控。DIO1、TPO 等是查看结果后选出的示例，存在选择性展示风险；正文已披露，建议保持这一说明。

8. **药材与靶点定义限制可解释性和可重复性。** XYT 的历史名称匹配误纳入白毛夏枯草；剔除后 2,131 降为 2,128，疾病交集仍为 1,595。这个敏感性分析说明所报告的疾病交集未变，但不能替代方剂的准确药材、剂量、炮制和制剂定义。BindingDB 未按物种或亲和力限制，且纳入预测关联，故候选基因不应称为已验证的人体药物靶点。原始数据库版本与检索日期缺失、代码不公开，也妨碍完整复现。

9. **对接结果不能支持结合结论。** CYP3A4 受体缺少血红素，自动搜索区域亦未验证；−9.12 和 −9.68 kcal/mol 是对应设置下的评分，不是实测结合能。报告已承认这些问题，并将对接定位为探索性；这一限制必须保留。原筛选的 4P5A 也并非人 POLB，不能作为人靶点证据。

10. **分层结果不能证明辐射暴露效应。** GSE33630 两个暴露层各 22 对，XYT、XKC 层内富集均报告为校正后 P <0.001；但“两个分层均显著”不能证明暴露组之间相同或不同。稿件已明确未检验暴露与组织类型的交互作用，这一限定正确。

## 二、引文、摘要和版本核查

- **编号覆盖：通过；逐条文献元数据及旧版本残留：不能完全确认。** 正文使用了 1–27 全部编号，参考文献表也恰有 1–27，各编号均有正文对应，未发现超出 27 的数字引文。首次出现顺序为 26、27、25，与参考文献表顺序不一致；若期刊要求按首次引用顺序编号，必须整体重排。没有旧稿，不能据此证明所有旧编号语义均已清除。

- **新文献 25–27 的引用位置基本恰当。** [25] 用于 BH 多重检验校正，[26] 用于 fRMA，[27] 用于 R 软件，正文用途与各自题名相符。稿中 [25]、[26] 的 DOI 与题目中给定的 DOI 一致；[27] 是软件机构及版本年份式引文。由于本次按要求未查外部来源，不能独立确认三条的全部作者、页码、DOI 元数据，也不能确认 GSE60542 提交矩阵实际采用的归一化方法。

- **删除 Cao 等后，Discussion 有明确缺口。** [第 115 行](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)称既往 β-sitosterol 研究包括“非小细胞肺癌模型和桥本病炎症甲状腺细胞模型”，但唯一所引 [21] 的题名是夏枯草活性成分与桥本病甲状腺细胞研究；从当前可见参考文献信息，不能支持非小细胞肺癌模型这一分支，也不能仅凭题名确认其中所有 β-sitosterol 细节。应删除无支持的肺癌分句，或补入实际支持该分句的文献并重新核对编号。

- **摘要 Discussion 与正文结论基本一致。** 两者均将 XYT/XKC 结果限定为表达关联及后续功能研究线索，并否认已证明治疗效果。摘要“DIO1、TPO 加另外 81 个”与正文 83 个 XYT 复制候选在算术上相符。前提是附表 T39 确实包含这两个基因及另外 81 个；该表当前不可见，无法核验。

- **编辑要求的引文比例在当前列表中算术成立，但文献完整性未获外部验证。** 现有 27 条中，作者名含 Liu T 的 [6]、[17] 为 2/27＝7.4%；刊名为 *Nucleic Acids Research* 的 [5]–[8]、[12] 为 5/27＝18.5%。这只能确认当前列表的可见计数，不能确认删除前的比例或“同作者群”的完整判定。机构作者 [24] 也需要按期刊规则确认是否接受，不宜直接认定满足“所有文献完整作者列表”。

- **表格引用和附属文件尚未满足可核查条件。** 正文方法及结果部分引用了 T01–T33、T36–T39；T34、T35 只出现在文末 Supportive/Supplementary Material 清单，未见于相关方法或结果叙述。若编辑要求“所有表格在正文引用”，应将 T34、T35 加到对应分析段落，并请编辑确认文末清单是否足够。更关键的是，所称 T01–T39 工作簿和补充图 DOCX 均不在当前目录；仅有补充图 PNG，无法核查表格、图例、配对、2×2 列联表和 T39 名单。

- **与前版是否矛盾：无法判定。** 当前目录没有修订前稿及原始结果。正文内部可核算的 347＋319＝666、407＋338＝745、83＝2＋81，以及疾病集差值等数字一致；但这不等于已证明与前版或原始数据一致。

## 三、投稿前必须修复：按重要性排序

1. **删除或彻底重写两处“>99% 功效证明样本量充分”的表述。** 向编辑如实说明无先验功效计算、样本量由可用配对决定；报告效应量及置信区间，并承认患者样本量对差异表达检出和富集稳定性的限制。若保留任何事后近似计算，必须明确检验对象、参数、假设与局限，且不得据此宣称患者样本充分。

2. **补齐并核对实际投稿附件。** 提供 T01–T39 工作簿、补充图及图例；逐项复核患者配对、20,848 个基因、666/745 个差异基因、富集列联表和 OR、83 个复制候选，以及分层结果。当前缺件使这些核心数值无法独立核实。

3. **修复第 115 行的引文缺口。** 删除无可见文献支持的非小细胞肺癌表述，或补充准确文献；同步核对 [21] 对桥本病及 β-sitosterol 表述的实际支持范围。

4. **处理 T34、T35 的正文引用，并复核所有附件交叉引用。** 将其放入对应方法或结果段，确保编辑能在正文找到每张表的用途。

5. **核对参考文献的首次出现顺序及完整元数据。** 特别核实 25–27、机构作者 [24]、PDB 条目的引用格式；如按首次出现顺序编号，则全文和文献表一并重排。

6. **保留并强化解释边界。** 将结果限定为数据库候选集与 PTC 组织表达差异的探索性关联；不得将对接评分、通路富集或跨队列复制表述为中药疗效、直接结合或临床获益。

7. **用修订前稿、原始分析及附件做版本对照。** 核查样本数、筛选阈值、基因数、效应量、图表和声明；在这些材料不可见的情况下，不能宣称“与之前版本无矛盾”。
```

exec
/bin/bash -lc "rg -n -i 'power|sitosterol|mandatory|cannot be replaced|portal|title page|supplementary|availability|code' 01_Manuscript_EN_revised.md" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
exec
/bin/bash -lc "python - <<'PY'
import re
s=open('01_Manuscript_EN_revised.md').read().split('# References')[0]
seen=[]
for x in re.findall(r'\\[([\\d,\\s–-]+)\\]',s):
 for part in x.split(','):
  m=re.fullmatch(r'\\s*(\\d+)\\s*[-–]\\s*(\\d+)\\s*',part)
  ns=range(int(m[1]),int(m[2])+1) if m else [int(part.strip())]
  for n in ns:
   if n not in seen: seen.append(n)
print('First citations:',seen)
PY" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
exec
/bin/bash -lc "nl -ba 01_Manuscript_EN_revised.md | sed -n '95,180p'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1090ms:
    95	
    96	GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.
    97	
    98	Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.
    99	
   100	β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.
   101	
   102	Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.
   103	
   104	
   105	# 4. Discussion
   106	
   107	XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.
   108	
   109	Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.
   110	
   111	The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [21]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [22]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.
   112	
   113	The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [23], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.
   114	
   115	Earlier work on bioactive components of Prunella vulgaris (the plant source of Xia Ku Cao) offers useful context but was conducted in inflammatory thyrocyte models of Hashimoto's disease rather than in thyroid cancer [24]; it does not establish the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [25, 26], but whether the selected herbs modulate them was not measured here.
   116	
   117	Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [27]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.
   118	
   119	The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.
   120	
   121	Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; the post hoc description above indicates that the gene-count-based enrichment tests for the XYT and XKC sets were well powered conditional on the observed differential-expression counts, but this does not by itself establish patient-level power, and power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.
   122	
   123	Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.
   124	
   125	# 5. Conclusion
   126	
   127	XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.
   128	
   129	# List of Abbreviations
   130	
   131	CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.
   132	
   133	# Ethics Approval and Consent to Participate
   134	
   135	This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.
   136	
   137	# Human and Animal Rights
   138	
   139	No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.
   140	
   141	# Consent for Publication
   142	
   143	Not applicable.
   144	
   145	# Availability of Data and Materials
   146	
   147	Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.
   148	
   149	# Funding
   150	
   151	This work was supported by the Shanghai Clinical Research Center of Traditional Chinese Medicine Oncology, Science and Technology Commission of Shanghai Municipality (21MC1930500). Additional support was provided by the 2025 Research Project of the Shanghai Research Center for the Theory of Education for Older Adults (ZX0551-25) and the 2025 project “Policies and Pathways for Training Interdisciplinary Digital Health Professionals in Shanghai in the Context of the Digital and Intelligent Transformation of Healthcare” (2025JZ02). The listed funding sources provided support for this work.
   152	
   153	# Conflict of Interest
   154	
   155	Zhiyu Luo is an employee of Jiangsu Sanshu Biotechnology Co., Ltd. The remaining authors declare no conflicts of interest related to this work.
   156	
   157	# Acknowledgements
   158	
   159	Declared none.
   160	
   161	# Author Contributions
   162	
   163	Tao Li: Data collection; data curation; formal analysis. Jiacai Li: Supervision; writing – review and editing. Yajie Ding: Data curation; writing – review and editing. Zhiyu Luo: Formal analysis. Xing Zhang: Data curation; writing – review and editing. All authors have reviewed and approved the final manuscript.
   164	
   165	# Supportive/Supplementary Material
   166	
   167	Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.
   168	
   169	# References
   170	
   171	[1] Cabanillas ME, McFadden DG, Durante C. Thyroid cancer. Lancet 2016; 388(10061): 2783-2795. doi: 10.1016/s0140-6736(16)30172-6. [PMID: 27240885]
   172	
   173	[2] Haugen BR, Alexander EK, Bible KC, Doherty GM, Mandel SJ, Nikiforov YE, Pacini F, Randolph GW, Sawka AM, Schlumberger M, Schuff KG, Sherman SI, Sosa JA, Steward DL, Tuttle RM, Wartofsky L. 2015 American Thyroid Association Management Guidelines for Adult Patients with Thyroid Nodules and Differentiated Thyroid Cancer: The American Thyroid Association Guidelines Task Force on Thyroid Nodules and Differentiated Thyroid Cancer. Thyroid 2016; 26(1): 1-133. doi: 10.1089/thy.2015.0020. [PMID: 26462967]
   174	
   175	[3] Xing M. Molecular pathogenesis and mechanisms of thyroid cancer. Nat Rev Cancer 2013; 13(3): 184-199. doi: 10.1038/nrc3431. [PMID: 23429735]
   176	
   177	[4] Ru J, Li P, Wang J, Zhou W, Li B, Huang C, Li P, Guo Z, Tao W, Yang Y, Xu X, Li Y, Wang Y, Yang L. TCMSP: a database of systems pharmacology for drug discovery from herbal medicines. J Cheminform 2014; 6: 13. doi: 10.1186/1758-2946-6-13. [PMID: 24735618]
   178	
   179	[5] Kim S, Chen J, Cheng T, Gindulyte A, He J, He S, Li Q, Shoemaker BA, Thiessen PA, Yu B, Zaslavsky L, Zhang J, Bolton EE. PubChem 2023 update. Nucleic Acids Res 2023; 51(D1): D1373-D1380. doi: 10.1093/nar/gkac956. [PMID: 36305812]
   180	

 succeeded in 1091ms:
First citations: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27]

 succeeded in 1093ms:
37:**Keywords:** Xiao Ying Tang; network pharmacology; papillary thyroid carcinoma; transcriptome; molecular docking; traditional Chinese medicine; differential expression; beta-sitosterol.
45:We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.
53:**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).
55:Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).
57:The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.
61:Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [12] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T34–T38).
63:Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [13] with limma 3.58.1 and robust empirical Bayes moderation [14]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [15] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight Fisher tests for the XYT and XKC sets (the two backgrounds in each cohort) had statistical power above 99% at α = 0.05 across the observed odds-ratio range (1.59–3.05); this describes the power of the gene-count-based over-representation tests as analysed, not a justification of the patient sample size by prior design, and power for the small ZBM set is lower.
69:Ligands were prepared with Open Babel [17], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [18, 19]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [20]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.
71:OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.
75:The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.
78:GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.
84:KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).
90:**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.
96:GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.
100:β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.
102:Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.
111:The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [21]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [22]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.
121:Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; the post hoc description above indicates that the gene-count-based enrichment tests for the XYT and XKC sets were well powered conditional on the observed differential-expression counts, but this does not by itself establish patient-level power, and power for the small ZBM set and for the exposure-stratum subsets is more limited. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.
145:# Availability of Data and Materials
147:Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.
165:# Supportive/Supplementary Material
167:Supplementary Tables T01–T39 are supplied in `05_Supplementary_Tables.xlsx`; Supplementary Figures S1–S3 and their legends are supplied in `06_Supplementary_Figures.docx`; the graphical abstract is provided separately. The tables are cited in the text as follows: Supplementary Table T01 reports candidate-set sizes and disease-list overlap counts; T02 the herb inventory and stage-wise compound counts; T03 the complete GO and KEGG enrichment results; T04 and T05 the source data for Figures 2 and 3; T06 the docking audit; T07–T09 the disease-overlapping gene lists for ZBM, XKC and XYT; T10 the gene-set reconstruction checks; T11 the retained compound–gene record counts by target resource; T12–T13 the GSE60542 sample manifest and paired patient–tissue observations; T14–T17 the GSE60542 all-gene and candidate differential-expression results, candidate coverage and enrichment tests; T18–T19 the GSE60542 probe-mapping and probe-count summaries; T20 the GSE60542 enrichment odds ratios with exact 95% confidence intervals; T21–T22 the GSE33630 sample manifest and verified matched pairs; T23–T24 the GSE33630 all-gene differential-expression results and enrichment tests; T25–T26 the cross-cohort per-gene comparison and replication summary; T27 the exposure-stratified enrichment sensitivity analysis; T28–T29 the exposure-stratum differential-expression results; T30–T31 the GSE33630 probe and model quality control; T32–T33 the GSE33630 candidate coverage and candidate differential-expression results; T34–T38 the GSE33630 patient groups, averaged expression matrix, probe-averaging check, design matrix and expression-distribution summary; and T39 the 83 replicated XYT candidate genes.
197:[14] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]
199:[15] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

codex
**最终判定：FAIL（当前材料尚不能确认可投稿）。** 第一轮的六项问题中，稿件内的四项修改可以确认；投稿系统标题和回复信两项因相关材料不在当前目录，无法核实。稿件声明已提供的补充表和补充图文件也不在目录中，核心统计结果因此无法独立复核。

**结论判定：需修正后通过。** 如果补充数据能够证实所报告的数字，稿件将结果限定为数据库候选基因集与 PTC 组织表达差异的探索性关联，这一结论与报告结果基本一致；数据不支持中药治疗效果、直接结合或临床获益。

### 第一轮六项问题的复核

| 问题 | 复核结果 |
|---|---|
| 事后功效被用来证明患者样本量充分 | **主要措辞已修正。** [方法部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)明确为事后、基于基因计数、以观察到的差异基因数为条件，范围限于 XYT/XKC 的八次检验；[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)说明不能据此确定患者层面的功效。但“>99%”的计算仍不可复核，见下。 |
| β-sitosterol 与非小细胞肺癌的无支持表述 | **已修正。** [讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)已删除肺癌分句。剩余文献的全文支持范围不能仅凭目录材料确认。 |
| T34–T35 缺少正文引用 | **已修正。** 方法段现引用 T34–T38；但表格文件缺失，无法核对引用内容与表格是否相符。 |
| 参考文献首次出现顺序 | **已修正。** 对正文数字引文展开范围后，首次出现顺序为 1–27。此检查不等于核实每条文献的元数据及其对具体论断的支持。 |
| 投稿系统与标题页标题不一致 | **无法核实。** 当前目录无投稿系统记录或回复信；仅能看到稿件标题，不能确认系统是否已改正或回复信第 9 点的内容。 |
| 回复信中的绝对化措辞 | **无法核实。** 当前目录无回复信，不能确认“mandatory”“cannot be replaced”等是否均已修改。 |

### 方法学与统计问题

1. **事后功效的计算依据不足。** 方法称 XYT/XKC 八次检验在观察到的 OR 1.59–3.05 下功效均超过 99%，但当前材料没有逐检验输入、计算代码或足以复现近似计算的细节，也未说明多重检验如何影响该计算。观察效应量驱动的事后功效并不能独立证明结果稳健；基因层面的计算也不能替代 24 对和 44 对患者的功效评价。建议删除“>99%”及“well powered”的表述，重点报告效应量、置信区间和样本限制；若保留，应提供可复核的计算与假设。

2. **富集检验的 P 值有模型边界。** 稿件先以校正后 P <0.05 且 |log2FC| ≥1 筛选差异基因，再对选出的基因作 Fisher 检验。该检验以所得基因名单为条件，不能传播表达估计和筛选的不确定性；基因相关性也会影响解释。[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:119)已承认这一限制，应保留。

3. **候选集选择和重叠限制推断。** XYT 的 1,595 个疾病交集基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT、XKC 的显著结果不是独立的药物效应证据；先按甲状腺肿瘤基因筛选后再报告甲状腺癌通路富集，也不能作为独立机制验证。稿件已作相应限定。

4. **非显著结果和分层结果不能作组间结论。** ZBM 在两队列分别只有 4/77、2/77 个差异基因，未显著不等于没有关联。辐射暴露两层各 22 对，层内均显著也不能证明层间效应相同；稿件明确没有检验暴露与组织类型的交互作用。

5. **对接不能证明结合。** CYP3A4 制备缺少血红素，对接搜索区域未验证；报告的 −9.12 和 −9.68 kcal/mol 是计算评分，不能作为实测结合能或跨受体亲和力排序。稿件已正确限制解释。

6. **可重复性及数据核查受限。** 原始数据库检索日期和版本未记录，分析代码不公开。更直接的问题是当前目录缺少稿件所称的 `05_Supplementary_Tables.xlsx` 和 `06_Supplementary_Figures.docx`。因此无法核查配对、列联表、OR、83 个复制候选及分层结果；目录中虽有补充图 PNG，但不能替代所声明的完整附件和图例。

### 投稿前必须完成，按重要性排序

1. **补齐并核对实际投稿附件。** 提供 T01–T39 和补充图及图例，核实患者配对、666/745 个差异基因、富集列联表及 OR、83 个复制候选和分层结果。
2. **删除或完整复核事后功效表述。** 优先删除“>99%”和“well powered”；若保留，提供逐检验计算、假设和代码，不能据此声称患者样本充分。
3. **核对实际回复信和投稿系统。** 确认系统标题与标题页一致，回复信第 9 点准确反映实际状态，并检查绝对化措辞是否已全部修改。
4. **核对引文内容和附件交叉引用。** 首次引用编号已通过，但仍需凭原文核实文献支持范围，并检查 T34–T38 的内容与正文引用一致。

上述 FAIL 是基于**当前可见材料不足以完成投稿前确认**，不等于已经证明报告的主要数值错误。
tokens used
30,911
**最终判定：FAIL（当前材料尚不能确认可投稿）。** 第一轮的六项问题中，稿件内的四项修改可以确认；投稿系统标题和回复信两项因相关材料不在当前目录，无法核实。稿件声明已提供的补充表和补充图文件也不在目录中，核心统计结果因此无法独立复核。

**结论判定：需修正后通过。** 如果补充数据能够证实所报告的数字，稿件将结果限定为数据库候选基因集与 PTC 组织表达差异的探索性关联，这一结论与报告结果基本一致；数据不支持中药治疗效果、直接结合或临床获益。

### 第一轮六项问题的复核

| 问题 | 复核结果 |
|---|---|
| 事后功效被用来证明患者样本量充分 | **主要措辞已修正。** [方法部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)明确为事后、基于基因计数、以观察到的差异基因数为条件，范围限于 XYT/XKC 的八次检验；[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)说明不能据此确定患者层面的功效。但“>99%”的计算仍不可复核，见下。 |
| β-sitosterol 与非小细胞肺癌的无支持表述 | **已修正。** [讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:115)已删除肺癌分句。剩余文献的全文支持范围不能仅凭目录材料确认。 |
| T34–T35 缺少正文引用 | **已修正。** 方法段现引用 T34–T38；但表格文件缺失，无法核对引用内容与表格是否相符。 |
| 参考文献首次出现顺序 | **已修正。** 对正文数字引文展开范围后，首次出现顺序为 1–27。此检查不等于核实每条文献的元数据及其对具体论断的支持。 |
| 投稿系统与标题页标题不一致 | **无法核实。** 当前目录无投稿系统记录或回复信；仅能看到稿件标题，不能确认系统是否已改正或回复信第 9 点的内容。 |
| 回复信中的绝对化措辞 | **无法核实。** 当前目录无回复信，不能确认“mandatory”“cannot be replaced”等是否均已修改。 |

### 方法学与统计问题

1. **事后功效的计算依据不足。** 方法称 XYT/XKC 八次检验在观察到的 OR 1.59–3.05 下功效均超过 99%，但当前材料没有逐检验输入、计算代码或足以复现近似计算的细节，也未说明多重检验如何影响该计算。观察效应量驱动的事后功效并不能独立证明结果稳健；基因层面的计算也不能替代 24 对和 44 对患者的功效评价。建议删除“>99%”及“well powered”的表述，重点报告效应量、置信区间和样本限制；若保留，应提供可复核的计算与假设。

2. **富集检验的 P 值有模型边界。** 稿件先以校正后 P <0.05 且 |log2FC| ≥1 筛选差异基因，再对选出的基因作 Fisher 检验。该检验以所得基因名单为条件，不能传播表达估计和筛选的不确定性；基因相关性也会影响解释。[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:119)已承认这一限制，应保留。

3. **候选集选择和重叠限制推断。** XYT 的 1,595 个疾病交集基因包含全部 842 个 XKC 和 78 个 ZBM 疾病交集基因。XYT、XKC 的显著结果不是独立的药物效应证据；先按甲状腺肿瘤基因筛选后再报告甲状腺癌通路富集，也不能作为独立机制验证。稿件已作相应限定。

4. **非显著结果和分层结果不能作组间结论。** ZBM 在两队列分别只有 4/77、2/77 个差异基因，未显著不等于没有关联。辐射暴露两层各 22 对，层内均显著也不能证明层间效应相同；稿件明确没有检验暴露与组织类型的交互作用。

5. **对接不能证明结合。** CYP3A4 制备缺少血红素，对接搜索区域未验证；报告的 −9.12 和 −9.68 kcal/mol 是计算评分，不能作为实测结合能或跨受体亲和力排序。稿件已正确限制解释。

6. **可重复性及数据核查受限。** 原始数据库检索日期和版本未记录，分析代码不公开。更直接的问题是当前目录缺少稿件所称的 `05_Supplementary_Tables.xlsx` 和 `06_Supplementary_Figures.docx`。因此无法核查配对、列联表、OR、83 个复制候选及分层结果；目录中虽有补充图 PNG，但不能替代所声明的完整附件和图例。

### 投稿前必须完成，按重要性排序

1. **补齐并核对实际投稿附件。** 提供 T01–T39 和补充图及图例，核实患者配对、666/745 个差异基因、富集列联表及 OR、83 个复制候选和分层结果。
2. **删除或完整复核事后功效表述。** 优先删除“>99%”和“well powered”；若保留，提供逐检验计算、假设和代码，不能据此声称患者样本充分。
3. **核对实际回复信和投稿系统。** 确认系统标题与标题页一致，回复信第 9 点准确反映实际状态，并检查绝对化措辞是否已全部修改。
4. **核对引文内容和附件交叉引用。** 首次引用编号已通过，但仍需凭原文核实文献支持范围，并检查 T34–T38 的内容与正文引用一致。

上述 FAIL 是基于**当前可见材料不足以完成投稿前确认**，不等于已经证明报告的主要数值错误。
```
# Codex 评审意见（2026-11-13 19:50:07）

对象: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md

```
Reading additional input from stdin...
OpenAI Codex v0.167.0
--------
workdir: /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
model: gpt-6.1-terra
provider: openai
approval: on-request
sandbox: workspace-write [workdir, /tmp, $TMPDIR]
reasoning effort: medium
reasoning summaries: none
session id: 01a1d4bb-a3b1-7ba3-bf56-a08d1076b8ec
--------
user
你是一位严格的中医数据挖掘审稿人兼统计审查专家。请阅读当前目录下的报告文件 01_Manuscript_EN_revised.md，给出：
1) 方法学/统计问题（逐条，指出具体数字或表述）；
2) 结论是否被数据支持（判定：通过/需修正后通过/不通过）；
3) 必须在投稿前修复的问题清单（按重要性排序）。
要求：只依据报告与当前目录可见的附属文件，不臆测；措辞直接。Third-round review of this revised manuscript for Bentham CCHTS (initial-scrutiny revision, MPS-CCHTS-2026-18). Two prior rounds were completed; all flagged issues fixed. Current state: references renumbered to first-appearance order 1..27 (script-verified); abstract has Discussion section; all supplementary tables T01-T39 cited in text; power wording is conditional post hoc (XYT/XKC eight tests >98%, range 98.7-100%; ZBM <31%), not an a priori patient sample-size claim; unsupported NSCLC clause deleted. Review the FULL text fresh for any remaining factual, numerical, logical, citation-consistency or language problems that could trigger another editorial return. Focus on the body text (Introduction, Methods, Results, Discussion), cross-check numbers within the text for internal consistency, and check every in-text citation number against the reference list. Give PASS or FAIL with a short, specific fix list (only real, actionable issues; note that supplementary files are submitted separately and are out of scope).
codex
我会通读正文和参考文献，逐项核对文内数字、统计表述及引文对应关系，并以当前目录可见材料为依据给出投稿前结论。
exec
/bin/bash -lc 'ls -la && wc -l 01_Manuscript_EN_revised.md && cat 01_Manuscript_EN_revised.md' in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 1273ms:
total 2928
drwxrwxr-x 7 zhiyu zhiyu    4096 Nov 13 19:49 .
drwxrwxr-x 9 zhiyu zhiyu    4096 Nov 13 09:17 ..
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:49 .agents
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:49 .aws
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:49 .codex
dr-xr-xr-x 2 zhiyu zhiyu      40 Nov 13 19:49 .git
-rw-rw-r-- 1 zhiyu zhiyu 1330093 Nov 13 19:34 01_Manuscript_EN_revised.docx
-rw-rw-r-- 1 zhiyu zhiyu   39472 Nov 13 19:33 01_Manuscript_EN_revised.md
-rw-rw-r-- 1 zhiyu zhiyu  274197 Nov 13 19:31 01_Manuscript_EN_revised.md.codex_review.md
-rw-rw-r-- 1 zhiyu zhiyu 1329893 Nov 13 19:34 02_Manuscript_EN_revised_highlighted.docx
-rw-rw-r-- 1 zhiyu zhiyu    3056 Nov 13 19:26 10_build_manuscript.py
-rw-rw-r-- 1 zhiyu zhiyu    2961 Nov 13 19:33 11_posthoc_power_check.py
drwxrwxr-x 2 zhiyu zhiyu    4096 Nov 13 09:07 figures
223 01_Manuscript_EN_revised.md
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

Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [12] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T34–T38).

Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [13] with limma 3.58.1 and robust empirical Bayes moderation [14]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [15] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight Fisher tests for the XYT and XKC sets (the two backgrounds in each cohort) had statistical power above 98% at α = 0.05 (range 98.7–100%); this describes the power of the gene-count-based over-representation tests as analysed, conditional on the observed effect sizes, not a justification of the patient sample size by prior design, and the four tests for the small ZBM set had power below 31%.

Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [16]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [15] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.

The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.

Ligands were prepared with Open Babel [17], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [18, 19]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [20]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.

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

The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [21]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [22]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.

The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [23], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.

Earlier work on bioactive components of Prunella vulgaris (the plant source of Xia Ku Cao) offers useful context but was conducted in inflammatory thyrocyte models of Hashimoto's disease rather than in thyroid cancer [24]; it does not establish the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [25, 26], but whether the selected herbs modulate them was not measured here.

Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [27]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.

The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.

Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; the post hoc description above indicates that the gene-count-based enrichment tests for the XYT and XKC sets had power above 98% conditional on the observed differential-expression counts, but this does not by itself establish patient-level power; the four ZBM tests had power below 31%, and the exposure-stratum analyses are based on still smaller counts. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.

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

[12] McCall MN, Bolstad BM, Irizarry RA. Frozen robust multiarray analysis (fRMA). Biostatistics 2010; 11(2): 242-253. doi: 10.1093/biostatistics/kxp059. [PMID: 20097884]

[13] R Core Team. R: A language and environment for statistical computing. Vienna, Austria: R Foundation for Statistical Computing; 2023. https://www.R-project.org/.

[14] Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res 2015; 43(7): e47. doi: 10.1093/nar/gkv007. [PMID: 25605792]

[15] Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol 1995; 57(1): 289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x.

[16] Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS 2012; 16(5): 284-287. doi: 10.1089/omi.2011.0118. [PMID: 22455463]

[17] O'Boyle NM, Banck M, James CA, Morley C, Vandermeersch T, Hutchison GR. Open Babel: An open chemical toolbox. J Cheminform 2011; 3: 33. doi: 10.1186/1758-2946-3-33. [PMID: 21982300]

[18] Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. J Comput Chem 2010; 31(2): 455-461. doi: 10.1002/jcc.21334. [PMID: 19499576]

[19] Koes DR, Baumgartner MP, Camacho CJ. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. J Chem Inf Model 2013; 53(8): 1893-1904. doi: 10.1021/ci300604z. [PMID: 23379370]

[20] Huang J, Fan X, Jin X, Lyu C, Guo Q, Liu T, Chen J, Davakan A, Lory P, Yan N. Structural basis for human Cav3.2 inhibition by selective antagonists. Cell Res 2024; 34(6): 440-450. doi: 10.1038/s41422-024-00959-8. [PMID: 38605177]

[21] Cazarin J, Dupuy C, Pires de Carvalho D. Redox Homeostasis in Thyroid Cancer: Implications in Na+/I− Symporter (NIS) Regulation. Int J Mol Sci 2022; 23(11): 6129. doi: 10.3390/ijms23116129. [PMID: 35682803]

[22] Asghar MY, Magnusson M, Kemppainen K, Sukumaran P, Löf C, Pulli I, Kalhori V, Törnquist K. Transient Receptor Potential Canonical 1 (TRPC1) Channels as Regulators of Sphingolipid and VEGF Receptor Expression: IMPLICATIONS FOR THYROID CANCER CELL MIGRATION AND PROLIFERATION. J Biol Chem 2015; 290(26): 16116-16131. doi: 10.1074/jbc.m115.643668. [PMID: 25971967]

[23] Indra R, Pompach P, Martínek V, Takácsová P, Vavrová K, Heger Z, Adam V, Eckschlager T, Kopečková K, Arlt VM, Stiborová M. Identification of Human Enzymes Oxidizing the Anti-Thyroid-Cancer Drug Vandetanib and Explanation of the High Efficiency of Cytochrome P450 3A4 in its Oxidation. Int J Mol Sci 2019; 20(14): 3392. doi: 10.3390/ijms20143392. [PMID: 31295928]

[24] Chen Y, Jiang B, Qu C, Jiang C, Zhang C, Wang Y, Chen F, Sun X, Su L, Luo Y. Bioactive components in prunella vulgaris for treating Hashimoto's disease via regulation of innate immune response in human thyrocytes. Heliyon 2024; 10(16): e36103. doi: 10.1016/j.heliyon.2024.e36103. [PMID: 39253271]

[25] Sastre-Perona A, Santisteban P. Role of the wnt pathway in thyroid cancer. Front Endocrinol (Lausanne) 2012; 3: 31. doi: 10.3389/fendo.2012.00031. [PMID: 22645520]

[26] Renaud CO, Ziros PG, Chartoumpekis DV, Bongiovanni M, Sykiotis GP. Keap1/Nrf2 Signaling: A New Player in Thyroid Pathophysiology and Thyroid Cancer. Front Endocrinol (Lausanne) 2019; 10: 510. doi: 10.3389/fendo.2019.00510. [PMID: 31428048]

[27] Cancer Genome Atlas Research Network. Integrated genomic characterization of papillary thyroid carcinoma. Cell 2014; 159(3): 676-690. doi: 10.1016/j.cell.2014.09.050. [PMID: 25417114]

exec
/bin/bash -lc "cat 11_posthoc_power_check.py && nl -ba 01_Manuscript_EN_revised.md | sed -n '42,147p'" in /home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript
 succeeded in 2453ms:
#!/usr/bin/env python3
"""Reproducible post hoc power check for the candidate-set Fisher enrichment tests.

Recomputes the two-proportion z-approximation power reported in Materials and Methods
of the revised manuscript (MPS-CCHTS-2026-18) directly from the archived per-test
enrichment results:

  output/20261024_25_transcriptome_validation/20261024_04_candidate_set_enrichment.csv  (GSE60542)
  output/20261025_25_independent_cohort/GSE33630_04_candidate_set_enrichment.csv        (GSE33630)

Columns used: background_n, set_n, DE_in_set, odds_ratio. The background
differential-expression proportion p1 is back-solved from the reported odds ratio
(OR = [p2/(1-p2)] / [p1/(1-p1)]), so no other analysis output is needed. Power is the
one-sided a = 0.05 two-proportion z test computed at the observed proportions.
"""
import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]  # edit.Paper/
SOURCES = {
    'GSE60542': ROOT / 'output/20261024_25_transcriptome_validation/20261024_04_candidate_set_enrichment.csv',
    'GSE33630': ROOT / 'output/20261025_25_independent_cohort/GSE33630_04_candidate_set_enrichment.csv',
}


def phi(z):
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def power_one_sided(n1, p1, n2, p2, alpha=0.05):
    z_a = 1.6448536269514722  # one-sided
    p_pool = (n1 * p1 + n2 * p2) / (n1 + n2)
    se0 = math.sqrt(p_pool * (1 - p_pool) * (1 / n1 + 1 / n2))
    se1 = math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2)
    return 1 - phi((z_a * se0 - (p2 - p1)) / se1)


def main():
    rows = []
    for cohort, path in SOURCES.items():
        with open(path, newline='', encoding='utf-8') as f:
            for r in csv.DictReader(f):
                bg_n, set_n, de_set, odds = (int(r['background_n']), int(r['set_n']),
                                             int(r['DE_in_set']), float(r['odds_ratio']))
                n1 = bg_n - set_n
                p2 = de_set / set_n
                p1 = p2 / (odds * (1 - p2) + p2)  # back-solve from reported OR
                de_bg = round(p1 * n1)
                p1 = de_bg / n1
                pw = power_one_sided(n1, p1, set_n, p2)
                rows.append((cohort, r['set'], r['background'], n1, set_n, de_bg, de_set, odds, pw))
    print(f"{'cohort':10s} {'set':4s} {'background':18s} {'n_bg':>6s} {'n_set':>6s} "
          f"{'DE_bg':>6s} {'DE_set':>6s} {'OR':>7s} {'power':>8s}")
    for c, s, bg, n1, n2, deb, des, odds, pw in rows:
        print(f"{c:10s} {s:4s} {bg:18s} {n1:6d} {n2:6d} {deb:6d} {des:6d} {odds:7.2f} {pw * 100:7.1f}%")
    xyt_xkc = [pw for c, s, bg, *_ , pw in [(r[0], r[1], r[2], *r[3:], r[8]) for r in rows] if s in ('XYT', 'XKC')]
    zbm = [r[8] for r in rows if r[1] == 'ZBM']
    print()
    print(f"XYT/XKC eight tests: min={min(xyt_xkc)*100:.1f}%  max={max(xyt_xkc)*100:.1f}%")
    print(f"ZBM four tests:      min={min(zbm)*100:.1f}%  max={max(zbm)*100:.1f}%")


if __name__ == '__main__':
    main()
    42	
    43	Network pharmacology offers a way to connect herbal constituents with genes and biological processes. The approach is most useful for generating testable hypotheses, although the gene sets it produces are sensitive to database coverage and to how predicted interactions are handled. An external tumour-expression dataset can then show whether those genes are actually altered in disease tissue, even though it cannot say whether they respond to herbal treatment.
    44	
    45	We examined the database-derived herb set labelled Xiao Ying Tang (XYT) in the source analysis. XYT refers to this selected set throughout, rather than a chemically characterised preparation. Zhe Bei Mu (ZBM; Fritillariae Thunbergii Bulbus) and Xia Ku Cao (XKC; Prunellae Spica) were analysed separately to describe their contributions to the combined gene set. We compared compound-associated genes and functional annotations, then assessed the fixed candidate sets in paired papillary thyroid carcinoma (PTC) and non-tumoral thyroid samples from two independent cohorts. Existing β-sitosterol docking outputs were reviewed for structural plausibility and technical limitations.
    46	
    47	# 2. Materials and Methods
    48	
    49	The analysis brought together herb–compound and compound–gene data, functional enrichment, paired tumour-expression profiles and exploratory molecular docking; Figure 1 summarises the overall workflow.
    50	
    51	![](figures/Figure_1_workflow.png)
    52	
    53	**Figure 1:** Technical route of the study. TCMSP herb–ingredient records were mapped to PubChem compound identifiers (CIDs); compound-associated genes from BindingDB, BATMAN-TCM and the IUPHAR/BPS Guide to PHARMACOLOGY were then intersected with 12,987 GeneCards thyroid-tumour-associated genes, giving the ZBM, XKC and XYT candidate sets. Downstream analyses covered GO/KEGG enrichment, paired limma differential-expression analysis in two independent PTC cohorts (GSE60542 and GSE33630) together with candidate-set enrichment tests and cross-cohort validation, and exploratory docking of β-sitosterol to CYP3A4 (6UNI) and CaV3.2 (9AYG).
    54	
    55	Herb–ingredient records came from TCMSP and were linked to PubChem compound identifiers (CIDs) by matching lower-case compound names against a synonym table [4, 5]. For compound-associated genes we drew on BindingDB, the known and predicted interactions in BATMAN-TCM, and the IUPHAR/BPS Guide to PHARMACOLOGY [6-8]. UniProt protein identifiers in BindingDB were converted to gene symbols. All recorded associations were retained; BATMAN-TCM predictions were added only when the prediction score exceeded 0.80. CID–gene records were then merged and gene symbols deduplicated within each CID, so that TCMSP supplied the herb–ingredient inventory while the retained gene associations came from the three target resources above (Supplementary Tables T10–T11).
    56	
    57	The retained XYT inventory comprised E Zhu, Bai Shao, Dang Gui, Chai Hu, Qing Pi, Huang Yao Zi, Xia Ku Cao, Zao Jiao Ci, Mu Dan Pi, Bai Zhu, Fu Ling, Bai Mao Xia Ku Cao, Xuan Shen, and Zhe Bei Mu (Supplementary Table T02). The historical extraction used Chinese-name pattern matching; the Xia Ku Cao pattern also matched Bai Mao Xia Ku Cao (Ajugae Decumbentis Herba), a distinct herb. We therefore checked whether excluding those records changed the disease-intersecting gene set. ZBM and XKC records were extracted by exact Chinese herb names and processed using the same target-association workflow. Duplicate herb–compound records were collapsed, and distinct CIDs were counted at three stages: all mapped ingredients, ingredients linked to retained genes, and ingredients linked to disease-overlapping genes (Supplementary Table T02). No oral-bioavailability or drug-likeness threshold was applied. Herb doses, preparation chemistry and constituent concentrations were not modelled.
    58	
    59	Thyroid-tumour-associated genes came from the archived GeneCards export for the query “Thyroid tumor”, containing 12,987 unique gene symbols [9]. The complete export was used without an additional relevance-score threshold. Ingredient-associated symbols were split on semicolons, deduplicated and intersected with that list to define the ZBM, XKC and XYT candidate sets. Analyses used the archived database exports; exact original retrieval dates and database release versions were not recorded in the available analysis files.
    60	
    61	Expression analyses used two Affymetrix GPL570 cohorts: GSE60542 from Belgium and France [10], and GSE33630 from the Ukrainian Chernobyl Tissue Bank [11]. The submitted fRMA-normalised [12] GSE60542 and RMA-normalised GSE33630 log2 matrices were analysed separately, without further log transformation or between-cohort normalisation. All eligible matched primary PTC and non-tumoral thyroid samples were included; sample size was determined by their availability. Repeated GSE60542 tissue blocks were averaged within patient and tissue type (Supplementary Tables T12–T13). Title-based pairing in GSE33630 was confirmed against clinical bank identifiers, with five unpaired tumours, one unpaired normal sample and 11 anaplastic cancers excluded (Supplementary Tables T21–T22). The cohorts had distinct recruitment sources and no shared GEO sample identifiers. Probes with missing or ambiguous gene annotation were dropped, and probes mapping to a single gene were averaged on the log2 scale, leaving 20,848 genes per cohort (Supplementary Tables T18–T19, T30–T31, T34–T38).
    62	
    63	Paired limma models (`~ patient_id + tissue_group`) were fitted in R 4.3.1 [13] with limma 3.58.1 and robust empirical Bayes moderation [14]; positive log2 fold changes indicate higher tumour expression. Differential expression required Benjamini–Hochberg-adjusted [15] P <0.05 across all measured genes and |log2FC| ≥1. The unchanged XYT, XKC and ZBM sets were tested with one-sided Fisher tests against all measured genes and against the 10,655 disease-associated measured genes. Within each background, candidate membership and differential-expression status formed a 2 × 2 table; the comparator was the background excluding the candidate set. Six enrichment P values were adjusted together within each cohort. Conditional odds ratios are reported with two-sided exact 95% confidence intervals. Cross-cohort replication required both differential-expression criteria and the same direction of change; Spearman correlation and direction alone were also reported descriptively. Exposure-stratified analyses in GSE33630 used the same paired model and thresholds, with 12 enrichment P values adjusted together. POLB, CACNA1H and CYP3A4, highlighted in the original structural screen, were examined individually without changing the genome-wide adjustment. Replicated candidate genes were listed in Supplementary Table T39 in descending order of mean absolute log2 fold change across cohorts; examples discussed in the text were selected after this analysis. Both cohorts are fixed public datasets, so the number of patients was determined by the availability of eligible matched pairs rather than by a prospective power calculation. As a post hoc description, a two-proportion z approximation shows that, conditional on the numbers of differentially expressed genes actually observed, the eight Fisher tests for the XYT and XKC sets (the two backgrounds in each cohort) had statistical power above 98% at α = 0.05 (range 98.7–100%); this describes the power of the gene-count-based over-representation tests as analysed, conditional on the observed effect sizes, not a justification of the patient sample size by prior design, and the four tests for the small ZBM set had power below 31%.
    64	
    65	Unique gene symbols were converted to Entrez identifiers with `bitr` and org.Hs.eg.db, and every returned identifier went into the clusterProfiler enrichment analysis [16]. GO covered biological process (BP), molecular function (MF) and cellular component (CC); KEGG used the human annotations. Enrichment was tested with upper-tail hypergeometric tests under Benjamini–Hochberg correction [15] (`pvalueCutoff = 0.05`, `qvalueCutoff = 0.2`), against the default backgrounds of 18,888 (BP), 18,522 (MF), 19,894 (CC) and 8,859 (KEGG) genes. Terms reaching adjusted P <0.05 are reported.
    66	
    67	The GO figures show the union of the three lowest-adjusted-P terms per set within each ontology, and the KEGG figures the union of the five lowest-adjusted-P pathways per set, with the thyroid cancer pathway (hsa05216) added because of the study question. GeneRatio is based on the annotated input size recorded for each analysis, which can differ between ontologies; a missing bar means the term did not appear in that significant-result table. These figures are meant as a descriptive comparison of annotation profiles.
    68	
    69	Ligands were prepared with Open Babel [17], and receptor structures were retrieved from the RCSB Protein Data Bank (entries 6UNI for CYP3A4 and 9AYG for CaV3.2/CACNA1H). AutoDock Vina served for initial screening and smina for the supplementary β-sitosterol docking [18, 19]. Structural assessment concentrated on human CYP3A4 (6UNI) and apo CaV3.2/CACNA1H (9AYG) [20]. The original screen also included 4P5A, a bacterial UMP/dUMP methylase named PolB, which is not human DNA polymerase β; it was excluded from human-target interpretation. The initial Vina protocol used a 20 × 20 × 20 Å search box centred on the mean receptor ATOM coordinates rounded to whole angstroms, with exhaustiveness 32 and five CPU threads. Supplementary smina runs used exhaustiveness 8, nine output modes and one CPU thread, with `--autobox_add 4` applied to the extracted reference structure (Supplementary Table T06). We reviewed minimum-score poses alongside receptor identity, cofactor retention and the residues defining the search region. These unvalidated docking calculations were not used to establish binding affinity or target engagement.
    70	
    71	OpenAI Codex (GPT-6) assisted with manuscript revision, reference-metadata checks, verification scripts and figure-layout code during final preparation. Its outputs require author review; the authors retain responsibility for the submitted text, analyses and interpretations.
    72	
    73	# 3. Results
    74	
    75	The ingredient tables yielded 16, 68 and 803 distinct non-missing PubChem CIDs for ZBM, XKC and XYT. Gene associations were retained for 8, 57 and 501 of these, and 8, 57 and 492 were linked to at least one gene in the disease intersection. In total the three sets comprised 107, 1,094 and 2,131 unique ingredient-associated genes, of which 78/107 (72.9%), 842/1,094 (77.0%) and 1,595/2,131 (74.8%) overlapped the common disease list; 12,909, 12,145 and 11,392 genes were disease-only, and 29, 252 and 536 ingredient-only (Supplementary Figure S1; Supplementary Tables T01, T07–T09). The 1,595-gene XYT intersection contained all 78 ZBM and all 842 XKC disease-overlapping genes. XYT thus covered the largest gene set, although the fraction overlapping the disease list was much the same across the three sets.
    76	
    77	
    78	GO analysis returned 1,026, 3,925 and 4,782 terms at adjusted P <0.05 for ZBM, XKC and XYT, based on annotated inputs of 78/78/78, 835/840/839 and 1,582/1,588/1,587 genes in BP/MF/CC order (Supplementary Tables T03–T04). These input sizes are annotation-specific and therefore differ from the initial disease-intersection totals. Oxidative-stress response (GO:0006979) was represented by 9/78 ZBM genes (adjusted P =5.98 × 10^-4^), 106/835 XKC genes (6.35 × 10^-50^) and 149/1,582 XYT genes (7.06 × 10^-57^). Calcium homeostasis and the voltage-gated calcium channel complex also appeared; for the latter (GO:0005891) the GeneRatio was 15/78, 15/839 and 19/1,587. Figure 2 shows the annotation profiles.
    79	
    80	![](figures/Figure_2_GO.png){height=8.4in}
    81	
    82	**Figure 2:** Selected GO annotations. The three panels show biological process (BP), molecular function (MF) and cellular component (CC), with terms taken as the union of the three lowest-adjusted-P terms per group within each ontology. Bar length gives the GeneRatio; colours denote ZBM (orange), XKC (teal) and XYT (purple). A missing bar means the term was absent from that group's exported significant-result table. The selected terms and their statistics are given in the accompanying source table.
    83	
    84	KEGG analysis gave 83, 221 and 239 significant pathways (adjusted P <0.05) for ZBM, XKC and XYT from 74, 724 and 1,346 annotated input genes (Supplementary Tables T03, T05). Calcium signalling, MAPK signalling and apoptosis appeared in all three sets. The thyroid cancer pathway was enriched for XKC (16/724 genes; adjusted P =2.56 × 10^-8^) and XYT (20/1,346; 1.16 × 10^-7^) but did not reach significance for ZBM. Lipid and atherosclerosis carried the lowest adjusted P for XKC and XYT, while nicotine addiction ranked first for ZBM (Figure 3).
    85	
    86	![](figures/Figure_3_KEGG.png)
    87	
    88	**Figure 3:** Selected KEGG pathways, taken as the union of the five lowest-adjusted-P pathways per group plus hsa05216 (thyroid cancer). Bars show GeneRatio; colours and the missing-bar interpretation follow Figure 2. Full enrichment results and figure source data accompany the manuscript.
    89	
    90	**Paired PTC transcriptome analysis.** The GSE60542 dataset comprised 24 patients contributing 28 primary-tumour and 27 non-tumoral thyroid blocks, averaged into 48 patient–tissue observations. Of the 20,848 measured genes, 666 met the differential-expression criteria, 347 higher and 319 lower in tumour tissue (Figure 4; Supplementary Tables T14–T17, T20). Among 1,518 measured XYT candidates, 111 were differentially expressed, giving odds ratios of 2.67 against all measured genes (adjusted P =6.08 × 10^-16^) and 1.80 against the disease-restricted background (adjusted P =5.31 × 10^-7^). For XKC the counts were 69/805 with odds ratios of 3.05 and 2.08 (adjusted P =2.44 × 10^-13^ and 5.31 × 10^-7^). ZBM contributed only 4/77 differentially expressed genes and was not significant under either background (adjusted P =0.278 and 0.482). POLB decreased slightly (log2FC =−0.070; adjusted P =0.00271) but fell short of the fold-change threshold, whereas CACNA1H and CYP3A4 showed small, non-significant changes (log2FC =−0.053 and −0.031; adjusted P =0.273 and 0.338); none of the three genes met both criteria.
    91	
    92	![](figures/Figure_4_GSE60542.png)
    93	
    94	**Figure 4:** Paired PTC transcriptome analysis in GSE60542 (24 patients). (A) Paired-limma volcano plot of the 20,848 measured genes; dashed lines mark adjusted P =0.05 and |log2FC| =1. Because the candidate sets overlap, XYT points (purple) were drawn first, then XKC (teal) and ZBM (orange); the visible colour therefore does not imply exclusive membership. (B) Conditional odds ratios with two-sided exact 95% confidence intervals for over-representation among differentially expressed genes, using either all measured genes or the disease-listed measured genes as background. FDR labels give Benjamini–Hochberg-adjusted P values from the six one-sided Fisher tests.
    95	
    96	GSE33630 contributed 44 matched pairs and 745 differentially expressed genes (407 higher, 338 lower in tumour tissue). Among the measured candidates, 112/1,518 XYT and 68/805 XKC genes were differentially expressed, with odds ratios of 2.35 and 2.64 against all measured genes and 1.59 (95% CI 1.27–1.97) and 1.80 (1.36–2.35) against disease-associated genes (adjusted P =4.99 × 10^-5^ for both disease-restricted tests) (Supplementary Tables T23–T27, T32–T33). ZBM (2/77 genes) again showed no enrichment (adjusted P =0.913 for both backgrounds). Log2 fold changes correlated across the 20,848 genes between cohorts (Spearman ρ =0.786) (Supplementary Tables T25–T26). Of the 666 initial findings, 664 agreed in direction and 536 met the same criteria with concordant direction in GSE33630, including 83/111 XYT and 51/69 XKC genes (Supplementary Figure S3). Examples of replicated candidates were DIO1 (log2FC =−4.86 and −3.24 in the two cohorts), TPO (−4.61 and −3.24), LRRK2 (3.59 and 4.29), DPP4 (3.45 and 3.60) and FN1 (3.02 and 2.51). These are illustrative examples; all 83 candidates are listed in Supplementary Table T39. POLB, CACNA1H and CYP3A4 again failed the combined criteria. XYT and XKC enrichment persisted in both exposure strata (22 pairs each; all adjusted P <0.001; Supplementary Tables T27–T29), whereas ZBM remained non-significant. This stratified analysis did not test an exposure-by-tissue interaction.
    97	
    98	Excluding Bai Mao Xia Ku Cao from the herb inventory reduced the ingredient-associated gene count from 2,131 to 2,128. The three excluded symbols (EcR, MICAL1 and usp) were absent from the disease list, so the 1,595-gene XYT candidate set and all downstream analyses based on that set were unchanged.
    99	
   100	β-Sitosterol (CID 222284), a compound shared by all three ingredient sets, was chosen for structural exploration; repeated CID–receptor combinations under different herb labels represented the same compound–protein pair.
   101	
   102	Minimum smina scores were −9.12 kcal/mol for CYP3A4 (6UNI) and −9.68 kcal/mol for CaV3.2 (9AYG) (Supplementary Figure S2; Supplementary Table T06). CYP3A4 was prepared without its haem cofactor, whereas the automatic box reference still contained both the haem and the crystallographic inhibitor; for 9AYG the box reference held several non-protein residue types. These preparation and search-region problems prevent the displayed poses from supporting a claim of specific binding.
   103	
   104	
   105	# 4. Discussion
   106	
   107	XYT and XKC candidate genes were over-represented among genes altered in paired PTC tissue in both cohorts. The association remained when the comparison was restricted to measured genes already on the disease list, although the odds ratios were smaller. This reduction indicates that broad thyroid-disease annotation accounts for part of the enrichment. The replicated candidates included DIO1 and TPO, both down-regulated in tumour tissue. Their expression differences provide a reproducible disease context for selecting experiments, but do not establish that the herbs act on these genes.
   108	
   109	Both single-herb candidate sets are subsets of XYT, but neither is a subset of the other. Their tests therefore overlap and do not constitute independent evidence for separate herbal effects. Broader XYT coverage is expected from combining ingredient records and does not establish synergy. ZBM contributed only 77 measured genes, with four differentially expressed in GSE60542 and two in GSE33630, yielding wide confidence intervals. Its non-significant enrichment does not establish a difference from XYT or XKC; that would require a direct comparison. Overlap percentages and GeneRatios likewise do not measure treatment effects.
   110	
   111	The oxidative-stress annotations fit with the established place of redox regulation in thyroid cancer [21]. The calcium-related annotations also merit follow-up, given experimental work linking TRPC1 to thyroid cancer cell migration and proliferation [22]. TRPC1 and CACNA1H, however, encode different channel types, and a shared calcium annotation does not tie them together mechanistically. The transcriptome analysis also assessed whole candidate sets rather than the independent activity of each GO or KEGG pathway, and enrichment of the KEGG thyroid cancer pathway is partly conditioned on having used a thyroid-tumour gene list to select the inputs.
   112	
   113	The three genes highlighted by the original structural screen were not supported by the combined expression criteria. POLB decreased modestly (log2FC =−0.070 in GSE60542 and −0.116 in GSE33630), whereas CACNA1H and CYP3A4 did not differ significantly. Expression alone cannot confirm or exclude protein binding. CYP3A4 may be relevant through drug metabolism, including vandetanib oxidation [23], rather than through altered transcript abundance. The docking outputs do not resolve this question: CYP3A4 lacked its haem cofactor, and the automatic search regions were not validated binding sites. Their scores should not be interpreted as measured binding energies or used to rank affinity across the two receptors.
   114	
   115	Earlier work on bioactive components of Prunella vulgaris (the plant source of Xia Ku Cao) offers useful context but was conducted in inflammatory thyrocyte models of Hashimoto's disease rather than in thyroid cancer [24]; it does not establish the proposed interactions in PTC. Wnt and Keap1/Nrf2 signalling are both relevant to thyroid cancer biology [25, 26], but whether the selected herbs modulate them was not measured here.
   116	
   117	Thyroid differentiation is a useful context for interpreting DIO1 and TPO: both contribute to the thyroid differentiation score described in the Cancer Genome Atlas analysis of PTC [27]. Their repeated down-regulation is consistent with altered thyroid differentiation, but this interpretation remains distinct from pharmacological target validation. The highlighted genes were selected after examining the expression results and should be treated as exploratory priorities.
   118	
   119	The target assignments combine recorded and predicted associations of differing evidentiary strength. BindingDB records were integrated without organism- or affinity-based restriction; matching a gene symbol to a human disease list does not establish a human compound–protein interaction. The broad disease list and annotation-wide GO/KEGG backgrounds may favour well-studied genes. Fisher tests also treat genes as exchangeable units and do not account for expression correlation, so their P values describe overlap under that model rather than independent biological effects. The disease-restricted analysis addresses background selection but not these dependencies. Shared database and platform biases remain possible despite replication in separate patient cohorts.
   120	
   121	Both cohorts represent PTC, and the non-tumoral samples were obtained from patients with cancer rather than healthy donors. Tissue composition may contribute to the expression differences. GSE33630 involved young patients (median age 16.82 years; range 12.38–24.55), evenly divided between radiation-exposed and unexposed groups; transferability to older or other thyroid-cancer populations is uncertain. The cohort sizes were fixed by dataset availability rather than by prospective power calculation; the post hoc description above indicates that the gene-count-based enrichment tests for the XYT and XKC sets had power above 98% conditional on the observed differential-expression counts, but this does not by itself establish patient-level power; the four ZBM tests had power below 31%, and the exposure-stratum analyses are based on still smaller counts. The archived herb inventory does not specify dose, preparation or achievable constituent exposure, and name matching included two distinct herbs containing Xia Ku Cao in their Chinese names. Excluding Bai Mao Xia Ku Cao left the disease candidate set unchanged, but the inventory still requires botanical and preparation-level definition before experimental use. Missing database retrieval dates further limit exact reconstruction from live resources.
   122	
   123	Further work should bring together concentration–response experiments, non-malignant controls and target perturbation with binding or functional assays; structural follow-up should retain essential cofactors, define the binding site explicitly and benchmark the docking protocol against a reference ligand.
   124	
   125	# 5. Conclusion
   126	
   127	XYT and XKC candidate genes were over-represented among the genes altered in paired PTC tissue in two independent cohorts, including against disease-restricted backgrounds. Eighty-three XYT candidates, including the thyroid-differentiation markers DIO1 and TPO, met the differential-expression criteria in both cohorts. ZBM enrichment was inconclusive, and none of the three individually examined genes met the combined differential-expression criteria. These findings prioritise disease-associated genes for functional study of the selected herbs.
   128	
   129	# List of Abbreviations
   130	
   131	CID: PubChem compound identifier; DE: differential expression; GO: Gene Ontology; KEGG: Kyoto Encyclopedia of Genes and Genomes; log2FC: log2 fold change; PTC: papillary thyroid carcinoma; TCMSP: Traditional Chinese Medicine Systems Pharmacology; XKC: Xia Ku Cao; XYT: Xiao Ying Tang; ZBM: Zhe Bei Mu.
   132	
   133	# Ethics Approval and Consent to Participate
   134	
   135	This study used database records, molecular structures, and publicly available, de-identified GEO expression data. It involved no new participant recruitment, intervention, or animal experiments.
   136	
   137	# Human and Animal Rights
   138	
   139	No new experiments involving human participants or animals were performed. The study reanalysed publicly available, de-identified human tissue-expression data.
   140	
   141	# Consent for Publication
   142	
   143	Not applicable.
   144	
   145	# Availability of Data and Materials
   146	
   147	Gene lists, sample and pairing manifests, differential-expression results, enrichment tests, and quality-control summaries are included in the supplementary material. Expression data and platform annotations are available from GEO under GSE60542, GSE33630 and GPL570. Cross-cohort comparisons and exposure-stratified results are included in the supplementary material. The underlying network-pharmacology data are available from the corresponding author upon reasonable request. Analysis code is not publicly available.

codex
**审稿结论：FAIL；论文结论判定：需修正后通过。** 两个队列中 XYT 和 XKC 候选基因的富集及 XYT 中 83 个基因的跨队列重复，在稿件自身报告的数据范围内支持描述性结论；但功效表述和一处讨论中的因果解释需要在投稿前修正。现有结果不能证明药物作用、靶点结合或临床疗效，稿件对此已有明确限定。

以下审查仅依据当前目录的稿件及可见脚本。补充文件按要求不纳入审查；因此，无法独立核验原始表达数据、配对关系和补充表中的结果。

**方法学与统计问题**

1. **事后功效被写成了所报告 Fisher 检验的功效。** [方法部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称 XYT/XKC 的 8 项 Fisher 检验功效为 **98.7%–100%**、ZBM 的 4 项低于 **31%**。但可见的[功效脚本](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/11_posthoc_power_check.py)实际计算的是基于观察比例和效应量、未作多重校正的单侧双比例 *z* 近似；正文主要结果则使用 Fisher 检验并对每队列 6 个 P 值进行 BH 校正。该计算也不能确定患者层面的功效。即使正文已注明其为条件性事后描述，仍不宜称为这些已报告检验“实际分析”的功效。建议删除方法和讨论中的这些百分比，保留样本量由可用配对样本决定、ZBM 结果精度有限的说明。

2. **背景限制后的 OR 下降被解释得过于确定。** [讨论部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:107)称 OR 降低“indicates that broad thyroid-disease annotation accounts for part of the enrichment”。两个背景下比较对象不同，OR 下降本身不能定量或因果地证明疾病注释解释了多少富集。应改为“与疾病注释及背景选择可能影响富集结果一致”。

3. **基因层面的显著性应保持模型限定。** Fisher 检验将基因作为可交换单位，未处理基因间表达相关性；XYT 与 XKC 集合还存在重叠。因此，两队列的富集支持候选集合与疾病表达谱的关联，不等同于独立的药物效应证据。稿件[讨论部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:119)已披露这一限制，无须据此否定当前谨慎结论。

**投稿前必须修复，按重要性排序**

1. 删除两处事后功效百分比及其对 Fisher 检验功效的归属：[方法](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)和[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)。
2. 将[讨论中关于 OR 下降原因的确定性表述](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:107)改为可能性解释。

**其余核查结果：** 正文报告的基本计数和比例内部一致，包括 347＋319＝666、407＋338＝745、24 对＝48 个患者–组织观测，以及 83/111 和 51/69 的跨队列候选基因计数。文内引文编号与参考文献表的主题对应关系未见明显错配，编号覆盖 1–27；仅凭目录内文稿，不能独立确认每篇原始文献的全文内容或书目信息。未发现需要另列的明确语言错误。
tokens used
23,567
**审稿结论：FAIL；论文结论判定：需修正后通过。** 两个队列中 XYT 和 XKC 候选基因的富集及 XYT 中 83 个基因的跨队列重复，在稿件自身报告的数据范围内支持描述性结论；但功效表述和一处讨论中的因果解释需要在投稿前修正。现有结果不能证明药物作用、靶点结合或临床疗效，稿件对此已有明确限定。

以下审查仅依据当前目录的稿件及可见脚本。补充文件按要求不纳入审查；因此，无法独立核验原始表达数据、配对关系和补充表中的结果。

**方法学与统计问题**

1. **事后功效被写成了所报告 Fisher 检验的功效。** [方法部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)称 XYT/XKC 的 8 项 Fisher 检验功效为 **98.7%–100%**、ZBM 的 4 项低于 **31%**。但可见的[功效脚本](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/11_posthoc_power_check.py)实际计算的是基于观察比例和效应量、未作多重校正的单侧双比例 *z* 近似；正文主要结果则使用 Fisher 检验并对每队列 6 个 P 值进行 BH 校正。该计算也不能确定患者层面的功效。即使正文已注明其为条件性事后描述，仍不宜称为这些已报告检验“实际分析”的功效。建议删除方法和讨论中的这些百分比，保留样本量由可用配对样本决定、ZBM 结果精度有限的说明。

2. **背景限制后的 OR 下降被解释得过于确定。** [讨论部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:107)称 OR 降低“indicates that broad thyroid-disease annotation accounts for part of the enrichment”。两个背景下比较对象不同，OR 下降本身不能定量或因果地证明疾病注释解释了多少富集。应改为“与疾病注释及背景选择可能影响富集结果一致”。

3. **基因层面的显著性应保持模型限定。** Fisher 检验将基因作为可交换单位，未处理基因间表达相关性；XYT 与 XKC 集合还存在重叠。因此，两队列的富集支持候选集合与疾病表达谱的关联，不等同于独立的药物效应证据。稿件[讨论部分](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:119)已披露这一限制，无须据此否定当前谨慎结论。

**投稿前必须修复，按重要性排序**

1. 删除两处事后功效百分比及其对 Fisher 检验功效的归属：[方法](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:63)和[讨论](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:121)。
2. 将[讨论中关于 OR 下降原因的确定性表述](/home/data1/zhiyu/data/Github/Li_Project/Thyroid_TCM/edit.Paper/output/20261113_28_CCHTS_revision/01_revised_manuscript/01_Manuscript_EN_revised.md:107)改为可能性解释。

**其余核查结果：** 正文报告的基本计数和比例内部一致，包括 347＋319＝666、407＋338＝745、24 对＝48 个患者–组织观测，以及 83/111 和 51/69 的跨队列候选基因计数。文内引文编号与参考文献表的主题对应关系未见明显错配，编号覆盖 1–27；仅凭目录内文稿，不能独立确认每篇原始文献的全文内容或书目信息。未发现需要另列的明确语言错误。
```
