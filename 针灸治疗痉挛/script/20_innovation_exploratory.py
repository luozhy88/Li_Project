import json,csv,re,collections
from pathlib import Path
src=Path('output/09_审稿后重分析/screened_records.json'); out=Path('output/14_创新分析初步结果'); out.mkdir(parents=True,exist_ok=True)
records=[r for r in json.loads(src.read_text()) if r['decision']=='include']
manual={'34777214':('Stroke','Randomized clinical study'),'25780676':('Facial spasm/synkinesis','Other human research'),'37667737':('Cerebral palsy','Other human research'),'34219954':('Multiple sclerosis','Other human research')}
rows=[]
for r in records:
 m=re.search(r'研究对象：(.+?)；设计：(.+?)；范围：',r['decision_note'])
 disease,design=(m.group(1),m.group(2)) if m else manual.get(r['pmid'],('未分类','未分类'))
 rows.append({'PMID':r['pmid'],'题名':r['title'],'年份':r['year'],'检索来源':r['retrieval_group'],'疾病类别':disease,'研究设计':design,'分类依据':r['decision_note'],'有作者关键词':int(bool(r['keywords']))})
with (out/'01_逐篇分类与依据.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
diseases=collections.Counter(r['疾病类别'] for r in rows); designs=collections.Counter(r['研究设计'] for r in rows)
cols=list(designs); groups=collections.Counter((r['疾病类别'],r['研究设计']) for r in rows)
with (out/'02_疾病与研究设计交叉表.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['疾病类别','总数']+cols)
 for d,n in diseases.most_common():w.writerow([d,n]+[groups[d,c] for c in cols])
with (out/'03_检索来源与年度.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['年份','原式','扩展新增','合计'])
 for y in sorted({r['年份'] for r in rows}):
  w.writerow([y]+[sum(r['年份']==y and r['检索来源']==g for r in rows) for g in ['original','additional']]+[sum(r['年份']==y for r in rows)])
lines=['# 创新分析初步结果','', '## 数据与限制','',f'本分析使用既往604条PubMed记录中旧筛选纳入的{len(rows)}篇；不是双库结果，也不是新书目完整性标准下的最终样本。疾病和设计沿用既有逐篇筛选判断，对4条特殊复核记录依据原判定说明单独编码；未重新阅读全文或独立复核。扩展新增组为旧检索来源标记，不等同新检索的敏感性分析。2026年为不完整年度。','', '## 疾病与研究设计','', '| 疾病类别 | 文献数 | 随机临床研究 | 综述/证据综合 | 动物实验 |','|---|---:|---:|---:|---:|']
for d,n in diseases.most_common(): lines.append(f'| {d} | {n} | {groups[d,"Randomized clinical study"]} | {groups[d,"Review/evidence synthesis"]} | {groups[d,"Animal experiment"]} |')
lines += ['', '研究设计总体：'+ '；'.join(f'{k} {v}篇' for k,v in designs.most_common())+'。','',f'旧记录中原式来源{sum(r["检索来源"]=="original" for r in rows)}篇，扩展新增来源{sum(r["检索来源"]=="additional" for r in rows)}篇。两组来源反映旧检索，不能替代正式双库检索比较。', '',f'作者关键词非空 {sum(r["有作者关键词"] for r in rows)} 篇；有无关键词仅为记录字段覆盖，不能当作研究资格或质量判断。','', '## 解读和下一步','', '疾病和设计的交叉分布可以提示现有记录中的研究集中与潜在空白，但文献数量不反映疗效，也不能判定临床证据质量。疾病分组依据既往筛选标签，其中部分研究可能为混合或不明确分类，需核查原文。随机研究数量来自旧设计判定，不等于偏倚风险低。','', '干预方式、临床结局、随访及不良事件尚未逐篇可靠提取，不能据此报告三维证据地图或结局差距；需补全全文、逐篇编码和复核。完成WoS检索、去重、重新筛选后重跑；按完整年度和统一截止日重新比较主式与扩展式。']
(out/'04_初步分析报告.md').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines[:15]))
