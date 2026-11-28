#!/usr/bin/env python3
"""Generate author CVs following the editor's enclosed CV specimen (input/CV Specimen.docx):
General Information / Academic Background (Education) / Employment (Work History) / Publications.
Blank cells are fields the editors' specimen requires but no source data exists for;
authors fill them in Word before returning the file."""
from pathlib import Path
from docx import Document
from docx.shared import Pt

REV = Path(__file__).parent

GENERAL = [  # (label, key)
    ('Name', 'name'),
    ('Date of Birth', 'dob'),
    ('Place of birth', 'pob'),
    ('Nationality', 'nationality'),
    ('Highest Qualification', 'degree'),
    ('Email ID (current, working)', 'email'),
    ('Email ID (closed / previous)', 'email_prev'),
    ('Present Employment Status', 'emp_status'),
    ('Present Post', 'post'),
    ('Faculty / Department', 'faculty'),
    ('Address', 'address'),
    ('ORCID iD', 'orcid'),
    ('Role in this manuscript', 'role'),
]

AUTHORS = [
    dict(name='Tao Li', dob='18 October 1993', pob='Gansu Province, China', nationality='Chinese',
         degree='MS (Master of Medicine, Acupuncture-Moxibustion and Tuina, Shanghai University of Traditional Chinese Medicine, 2019)',
         email='litaoacu@163.com', email_prev='1277713209@qq.com (closed)',
         emp_status='Employed', post='Physician',
         faculty='Department of Acupuncture and Moxibustion',
         address='Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China',
         orcid='0009-0005-0690-8524', role='Co-first author: data collection; data curation; formal analysis',
         education=[('Master of Medicine (MS), Acupuncture-Moxibustion and Tuina', '2016-2019',
                     'Shanghai University of Traditional Chinese Medicine (Yueyang Hospital of Integrated Traditional Chinese and Western Medicine)', 'Degree conferred (full-time)')],
         work=[('Resident Physician', '2019-09', '2022-05', 'Hangzhou Municipal Hospital of Traditional Chinese Medicine', '2 years 8 months'),
               ('Physician, Department of Acupuncture and Moxibustion', '2022', 'present',
                'Affiliated Hospital of Hangzhou Normal University, Hangzhou, Zhejiang, China', '4 years (ongoing)')],
         publications=[
            'Li T, Luo Z, Ding Y. Analysis of gut microbiota characteristics of thyroid cancer patients based on machine learning. Journal of Hangzhou Normal University (Natural Science Edition) 2026; 2026(2). doi: 10.19926/j.cnki.issn.1674-232X.2026.02.111. (in Chinese)',
            'Shi Y, Li T, Zhou J, et al. Herbs-partitioned moxibustion combined with acupuncture inhibits TGF-beta1-Smad-Snail-induced intestinal epithelial mesenchymal transition in Crohn\'s disease model rats. Evid Based Complement Alternat Med 2019; 2019: 8320250.',
            'Li T, Zhou J, Guo Y, et al. The rules of acupoint-selection of acupuncture for polycystic ovary syndrome based on data mining. J Acupunct Tuina Sci 2018; 16(6): 416-424.',
            'Li T, Zhou J, Wu H, Shi Y. Role of Smad proteins in epithelial-mesenchymal transition mediated by the TGF-beta1/Smads pathway. World Chinese Journal of Digestology 2017; 25(17): 1572-1578. (in Chinese)',
            '[Patent] Shi Y, Wu H, Li T, et al. Traditional Chinese medicine composition for treating primary dysmenorrhea and its preparation method and use. Chinese patent CN201610802757.1, granted 2019-12-06.',
            '[Patent] Wu H, Zhou C, Liu H, Zhu X, Li T, Wang Z, Qi Q. Anesthesia device. Chinese patent ZL201920797873.8, granted 2020-07-28.',
         ]),
    dict(name='Jiacai Li', dob='September 1990', pob='Shandong Province, China', nationality='Chinese',
         degree='MD (Doctor of Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         email='lijc@sumhs.edu.cn', email_prev='None',
         emp_status='Employed', post='Lecturer and Attending Physician',
         faculty='Practical Teaching Center',
         address='Shanghai University of Medicine & Health Sciences, Shanghai, China',
         orcid='0000-0002-1617-1176', role='Co-first author: supervision; writing - review and editing',
         education=[('Doctor of Medicine (MD, professional doctorate), research on objectification of TCM facial-complexion diagnosis', '2021',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time, professional doctorate)')],
         work=[('Lecturer and Attending Physician, Practical Teaching Center (course lead: Clinical Skills / Medical Practice Skills)', '2021', 'present',
                'Shanghai University of Medicine & Health Sciences, Shanghai, China', '5 years (ongoing)')],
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
    dict(name='Yajie Ding', dob='February 1992', pob='Xinjiang, China', nationality='Chinese',
         degree='PhD (Clinical Integrative Chinese and Western Medicine, Shanghai University of Traditional Chinese Medicine, 2019)',
         email='dingyajie2018@163.com', email_prev='None',
         emp_status='Employed', post='Oncology Department',
         faculty='Department of Oncology',
         address='Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China',
         orcid='0000-0002-1376-7636', role='Co-first author: data curation; writing - review and editing',
         education=[('Seven-year programme in Traditional Chinese Medicine (integrated bachelor and master degree)', '2009-2016',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time)'),
                    ('Doctor of Philosophy (PhD), Clinical Integrative Chinese and Western Medicine', '2016-2019 (graduated June 2019)',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time)')],
         work=[('Department of Oncology', '2019', 'present',
                'Longhua Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 200030, China', '7 years (ongoing)')],
         publications=[
            'Yajie D, Feng L, Zhaoyan LI, Yan X, Nida C, Guangao Z, Rui W, Aiguang Z. Efficacy of luteolin on the human gastric cancer cell line MKN45 and underlying mechanism. J Tradit Chin Med 2023; 43(1): 34-41. doi: 10.19852/j.cnki.jtcm.2023.01.005.',
         ]),
    dict(name='Zhiyu Luo', dob='August 1990', pob='Xinjiang, China', nationality='Chinese',
         degree='PhD (Doctor of Philosophy, Traditional Chinese Medicine Diagnostics, Shanghai University of Traditional Chinese Medicine, 2019)',
         email='luozhy88@gmail.com', email_prev='479321347@qq.com (closed)',
         emp_status='Employed', post='Bioinformatics Researcher',
         faculty='Bioinformatics Department',
         address='Jiangsu Sanshu Biotechnology Co., Ltd., No. 259 Shibei Gaoxin Road, Tangzha Town Subdistrict, Chongchuan District, Nantong, Jiangsu, China',
         orcid='0000-0002-5816-9349', role='Formal analysis',
         education=[('Doctor of Philosophy (PhD), Traditional Chinese Medicine Diagnostics', '2016-2019',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time)'),
                    ('Postdoctoral Fellow, Pharmacy (joint training program)', '2019-2021',
                     'Shanghai Institute of Materia Medica, Chinese Academy of Sciences / Green Valley Pharmaceutical Co., Ltd.', 'Postdoctoral training completed')],
         work=[('Bioinformatics Engineer', '2015-09', '2016-09', 'Beijing Maijino Gene Technology Co., Ltd. (Megeno Biotechnology), Beijing, China', '1 year'),
               ('Postdoctoral Fellow (joint training program), Bioinformatics', '2019-07', '2021-05',
                'Shanghai Institute of Materia Medica, Chinese Academy of Sciences / Green Valley Pharmaceutical Co., Ltd.', '1 year 10 months'),
               ('Senior Bioinformatics Researcher (Level B)', '2021-05', '2022-12',
                'Green Valley Pharmaceutical Co., Ltd., Shanghai, China', '1 year 7 months'),
               ('Bioinformatics, Jiangsu Sanshu Biotechnology Co., Ltd.', '2023-01', 'present',
                'Nantong, Jiangsu, China', '3 years (ongoing)')],
         publications=[
            'Luo ZY, Dai XL, Ran XQ, et al. Identification and profile of microRNAs in Xiang pig testes in four different ages detected by Solexa sequencing. Theriogenology 2018; 117: 61-71.',
            'Qi Z, Tu L, Luo Z, et al. Tongue Image Database Construction Based on the Expert Opinions: Assessment for Individual Agreement and Methods for Expert Selection. Evid Based Complement Alternat Med 2018; 2018. (co-first author)',
            'Luo ZY, Cui J, Hu XJ, Tu LP, Liu HD, Jiao W, Zeng LZ, Jing CC, Qiao LJ, Ma XX, Wang Y, Wang J, Pai CH, Qi Z, Zhang ZF, Xu JT. A study of machine-learning classifiers for hypertension based on radial pulse wave. Biomed Res Int 2018; 2018: 2964816. doi: 10.1155/2018/2964816.',
            'Xie Z, Huang J, Sun G, He S, Luo Z, Zhang L, Li L, Yao M, Du C, Yu W, Feng Y, Yang D, Zhang J, Ge C, Li H, Geng M. Integrated multi-omics analysis reveals gut microbiota dysbiosis and systemic disturbance in major depressive disorder. Psychiatry Research 2024; 334: 115804.',
            'Zhang Y, Pang N, Huang X, Meng W, Meng L, Zhang B, Jiang Z, Zhang J, Yi Z, Luo Z, Wang Z, Niu L. Ultrasound deep brain stimulation decelerates telomere shortening in Alzheimer\'s disease and aging mice. Fundamental Research 2023; 3(3): 469-478.',
            'Yang X, Zhangyi Z, Yu A, Zhou Q, Xia A, Qiu J, Cai M, Chu X, Li L, Feng Z, Luo Z, Sun G, Zhang J, Geng M, Chen S, Xie Z. GV-971 attenuates the progression of neuromyelitis optica in murine models and reverses alterations in gut microbiota and associated peripheral abnormalities. CNS Neurosci Ther 2024; 30(7).',
            '[Patent] Xu J, Luo Z, Li J, Tu L, Cui J, Hu X, Cui L, Huang J, Jiang T, Ma X. Pulse-quality detection method for pulse graphs based on deep learning. Chinese patent CN202110735237.4, granted 2023-12-08.',
         ]),
    dict(name='Xing Zhang', dob='October 1989', pob='Liaoning Province, China', nationality='Chinese',
         degree='PhD (Internal Medicine of Traditional Chinese Medicine, Shanghai University of Traditional Chinese Medicine, 2021)',
         email='zhangxing2012@shutcm.edu.cn', email_prev='None',
         emp_status='Employed', post='Department of Pulmonary Disease',
         faculty='Department of Pulmonary Disease; Pulmonary Research Institute of Traditional Chinese Medicine',
         address='Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China',
         orcid='0000-0003-1643-6362', role='Corresponding author: data curation; writing - review and editing',
         education=[('Seven-year programme in Traditional Chinese Medicine (integrated bachelor and master degree)', '2008-2015',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time)'),
                    ('Doctor of Philosophy (PhD), Internal Medicine of Traditional Chinese Medicine', '2018-2021 (graduated June 2021)',
                     'Shanghai University of Traditional Chinese Medicine, Shanghai, China', 'Degree conferred (full-time)')],
         work=[('Department of Pulmonary Disease', '2015', 'present',
                'Shuguang Hospital Affiliated to Shanghai University of Traditional Chinese Medicine, Shanghai 201203, China', '11 years (ongoing)')],
         publications=[
            'Zhang X, Duan N, Xue Y, Chen F, Zhou Z, Lin J, Zhang W. Salvia miltiorrhiza Bunge alleviates pulmonary fibrosis by promoting fibroblast mitophagy. J Ethnopharmacol 2026; 371: 122095. doi: 10.1016/j.jep.2026.122095.',
            'Zhang X, Su J, Lin J, Liu L, Wu J, Yuan W, Zhang Y, Chen Q, Su ZJ, Xu G, Sun M, Zhang Y, Chen X, Zhang W. Fu-Zheng-Tong-Luo formula promotes autophagy and alleviates idiopathic pulmonary fibrosis by controlling the Janus kinase 2/signal transducer and activator of transcription 3 pathway. J Ethnopharmacol 2023; 314: 116633. doi: 10.1016/j.jep.2023.116633.',
            'Zhang X, Lin J, Zuo D, Chen X, Xu G, Su J, Zhang W. The Tan-Re-Qing Capsule mitigates acute lung injury by suppressing the NLRP3 inflammasome and MAPK/NF-kappaB signaling pathways. Gene 2025; 933: 149001. doi: 10.1016/j.gene.2024.149001.',
            'Wu F, He Q, Zhang F, Zhang X, Zhang W. MicroRNA regulation in pulmonary fibrosis: a bibliometric analysis of global research trends, collaborative networks, and emerging frontiers. Front Med (Lausanne) 2026; 13: 1914903. doi: 10.3389/fmed.2026.1914903.',
            'Shen Q, Zhang F, Wu F, Wang Y, Su Z, Xu G, Zhang X, Zhang W. Toward precision host-directed immunomodulation in community-acquired pneumonia: a proposed endotype-target-natural-product framework and a roadmap for validation in human lung organoids. Front Med (Lausanne) 2026; 13: 1941520. doi: 10.3389/fmed.2026.1941520.',
            'Zhang X, Xue Y, Chen X, Wu JM, Su ZJ, Sun M, Liu LJ, Zhang YB, Zhang YL, Xu GH, Shi MY, Song XM, Lu YF, Chen XR, Zhang W, Chen Q. Effects of Tanreqing Capsule on the negative conversion time of nucleic acid in patients with COVID-19: A retrospective cohort study. J Integr Med 2021; 19(1): 36-41. doi: 10.1016/j.joim.2020.10.002.',
            'Shi MY, Sun SQ, Zhang W, Zhang X, Xu GH, Chen X, Su ZJ, Song XM, Liu LJ, Zhang YB, Zhang YL, Sun M, Chen Q, Xue Y, Lü H, Yuan WA, Chen XR, Lu YF. Early therapeutic interventions of traditional Chinese medicine in COVID-19 patients: A retrospective cohort study. J Integr Med 2021; 19(3): 226-231. doi: 10.1016/j.joim.2021.01.002.',
         ]),
]

doc = Document()
doc.add_heading('Author CVs and Academic Degrees', 0)
p = doc.add_paragraph('Manuscript: MPS-CCHTS-2026-18 - "Network Pharmacology and Independent Transcriptome '
                      'Validation of Xiao Ying Tang Core Herbs in Papillary Thyroid Carcinoma" '
                      '(Combinatorial Chemistry & High Throughput Screening).')
p.runs[0].font.size = Pt(10)
doc.add_paragraph('Each curriculum vitae below follows the structure of the specimen enclosed with the editorial '
                  'notice (General Information; Academic Background/Education; Employment/Work History; Publications), '
                  'with current and closed email addresses and ORCID iDs added as requested. Blank cells mark '
                  'specimen fields for which no source information was available; they are left for the author to '
                  'complete in Word. "Closed/previous email" lists any earlier email address previously used for '
                  'scholarly correspondence ("None" if not applicable).')

doc.add_heading('Summary of Authors and Highest Academic Degrees', 1)
t = doc.add_table(rows=1, cols=5)
t.style = 'Table Grid'
for i, htxt in enumerate(['Author', 'Affiliation', 'Email (current)', 'Highest academic degree', 'ORCID iD']):
    c = t.rows[0].cells[i]
    c.text = htxt
    c.paragraphs[0].runs[0].font.bold = True
for a in AUTHORS:
    row = t.add_row().cells
    row[0].text = a['name']
    row[1].text = a['address']
    row[2].text = a['email']
    row[3].text = a['degree']
    row[4].text = a['orcid']

doc.add_page_break()
for ai, a in enumerate(AUTHORS):
    doc.add_heading('Curriculum Vitae', 1)
    gt = doc.add_table(rows=0, cols=2)
    gt.style = 'Table Grid'
    for label, key in GENERAL:
        cells = gt.add_row().cells
        cells[0].text = label
        cells[0].paragraphs[0].runs[0].font.bold = True
        cells[1].text = a.get(key) or ''

    doc.add_heading('Academic Background/ Education', 2)
    et = doc.add_table(rows=1, cols=4)
    et.style = 'Table Grid'
    for i, htxt in enumerate(['Academic Qualification', 'Year', 'University / Institution', 'Recognition status']):
        c = et.rows[0].cells[i]
        c.text = htxt
        c.paragraphs[0].runs[0].font.bold = True
    for qual, year, inst, recog in a['education']:
        cells = et.add_row().cells
        cells[0].text, cells[1].text, cells[2].text, cells[3].text = qual, year, inst, recog

    doc.add_heading('Employment/ Work History', 2)
    wt = doc.add_table(rows=1, cols=5)
    wt.style = 'Table Grid'
    for i, htxt in enumerate(['Post occupied', 'From', 'To', 'Institution/College', 'Total duration']):
        c = wt.rows[0].cells[i]
        c.text = htxt
        c.paragraphs[0].runs[0].font.bold = True
    for post, frm, to, inst, dur in a['work']:
        cells = wt.add_row().cells
        cells[0].text, cells[1].text, cells[2].text, cells[3].text, cells[4].text = post, frm, to, inst, dur

    doc.add_heading('Publications', 2)
    for i, pub in enumerate(a['publications'], 1):
        doc.add_paragraph(f'{i}. {pub}')
    if a.get('projects'):
        doc.add_heading('Research Projects', 2)
        for i, prj in enumerate(a['projects'], 1):
            doc.add_paragraph(f'{i}. {prj}')
    if ai < len(AUTHORS) - 1:
        doc.add_page_break()

doc.save(REV / 'Authors_CV_and_degrees.docx')
print('CV document written (specimen format)')
