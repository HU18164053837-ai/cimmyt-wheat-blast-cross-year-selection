from stage1_archive import *
def table(x):
 return '| '+' | '.join(x.columns)+' |\n|'+'---|'*len(x.columns)+'\n'+'\n'.join('| '+' | '.join((f'{i:.5g}' if isinstance(i,float) else str(i)).replace('|',' / ') for i in row)+' |' for row in x.fillna('').itertuples(index=False,name=None))
variants=m[m.GID.isin(hit.index)].groupby(['GID','Cross','Sel_Hist'],dropna=False).size().reset_index(name='records')
print(variants.to_string())
assert hashes()==orig
report=f"""# 小麦病圃历史档案大修补算

全库 30,475 条。层内描述含 126 条空 GID，身份连接、配对与候选评价排除空 GID。按至少两年、两个圃、四条记录重建的 104 个 GID 与源表完全一致。比例采用 0–1，病害单位为 %，差值为百分点。

## 1 共享材料

4,088 个 GID 中，1 年、2 年、3–4 年、5–7 年分别为 2144、1929、6、9 个。3941 个仅在一个圃出现。01 主表列全部频数及占比。矩阵按唯一 GID 计数，含对照，对角线为自身 GID 数，摘要仅取上三角。

|单位|对数|无共享|不足5个|中位数|Q1–Q3|IQR|
|---|---|---|---|---|---|---|
|圃×环境|10878|9.57%|91.34%|1|1–2|1|
|地点×年×播期|703|0%|20.48%|7|5–51|46|

合并病圃后共享度增加，不能据此推断不同圃内有足够共同材料。

## 2 零病害并列

148 层均有零值。若零值数为 z，最低百分位为 (z+1)/(2n)。blocked 指该值严格大于 0.40。

{table(Y.reset_index())}

2020–2021 合计 33/46 层（71.74%）连零值都超过单层 0.40。Strong 使用跨观测中位数，因此单层受限并不自动淘汰 GID。2023–2024 也存在同类现象。

## 3 高病压

LOCAL CHECK 按 304660 层内中位数，缺失不入选。HP1 为对照≥50 且 IQR≥10，共 28 层。HP2 为对照≥70 且均值≥10，共 32 层。两组可重叠。分别覆盖 {(c.hp1_n>0).sum()} 和 {(c.hp2_n>0).sum()} 个合格 GID。优势为逐观测对照减材料后取中位数。零覆盖统计量留空。03 保留全部材料及核心标记。

### Cross 未出现指定九词且 HP1 至少两条、最大病害≤20 的全部记录

按独立字母数字词匹配 MILAN、VPM1、KACHU、MUTUS、MUCUY、KUTZ、BORL14、NADI、NAINA，忽略大小写。无法据此判断 2NS 基因型。

{table(hit.reset_index()[['GID','Cross','n_years','robustness_tier','core14','q90_disease','worst_disease']])}

{table(hit.reset_index()[['GID']+[x for x in c if x.startswith('hp1_')]])}

主表名称与选择史复核如下。7400769 的 Cross 有两种写法，选择史一致，名称需核实。6564550 的 5 条强压观测仅涉及 3 层。

{table(variants)}

## 4 播期与反转

同 GID、圃、地点、年份内按 Entry 匹配两播期，另按每播期 GID 中位数配对。Δy 为第二减第一。双侧 Wilcoxon 删除零差，绝对差取并列平均秩，正态近似含并列方差及连续性校正。重复材料与共享环境限制独立性，p 值仅作探索。

{table(S[S.group=='all'].drop(columns=['group','label']))}

两口径中位差均为零。04 主表列各地点、年份和全部 20 对。HP1 以圃×环境为单位，同层同 GID 取中位数。每对在共享 GID 上计算 Spearman 和各自原尺度 20%、80% 分位数，含边界平局。任一方向由低端至高端计一次，分母为共享数。按共享数降序取前 15，同数按层名排序。名称中斜线分隔圃和环境。

{table(R.head(15))}

## 来源与复核

在本目录运行 stage1_report.py 可重建结果。三张输入表读取前后 SHA256 一致。

"""+'\n'.join('- '+str(p.relative_to(r.parent))+' '+s for p,s in zip(src,orig))
(o/'stage1_report.md').write_text(report,encoding='utf8')
import zipfile
with zipfile.ZipFile(o/'stage1.zip','w',zipfile.ZIP_DEFLATED) as f:
 for p in o.iterdir():
  if p.suffix in ['.csv','.md','.py']:f.write(p,p.name)
with zipfile.ZipFile(o/'stage1.zip') as f:assert f.testzip() is None
