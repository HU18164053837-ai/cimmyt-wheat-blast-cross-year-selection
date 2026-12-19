# 小麦病圃历史档案大修补算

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

| year | layers | with_zero | median | mean | blocked_n | blocked_prop | among_with_zero |
|---|---|---|---|---|---|---|---|
| 2018 | 20 | 20 | 0.38888 | 0.36331 | 10 | 0.5 | 0.5 |
| 2019 | 30 | 30 | 0.33216 | 0.32286 | 4 | 0.13333 | 0.13333 |
| 2020 | 30 | 30 | 0.42594 | 0.4213 | 24 | 0.8 | 0.8 |
| 2021 | 16 | 16 | 0.42049 | 0.39499 | 9 | 0.5625 | 0.5625 |
| 2022 | 15 | 15 | 0.23768 | 0.25137 | 3 | 0.2 | 0.2 |
| 2023 | 24 | 24 | 0.44176 | 0.34254 | 16 | 0.66667 | 0.66667 |
| 2024 | 13 | 13 | 0.47845 | 0.40773 | 9 | 0.69231 | 0.69231 |

2020–2021 合计 33/46 层（71.74%）连零值都超过单层 0.40。Strong 使用跨观测中位数，因此单层受限并不自动淘汰 GID。2023–2024 也存在同类现象。

## 3 高病压

LOCAL CHECK 按 304660 层内中位数，缺失不入选。HP1 为对照≥50 且 IQR≥10，共 28 层。HP2 为对照≥70 且均值≥10，共 32 层。两组可重叠。分别覆盖 91 和 91 个合格 GID。优势为逐观测对照减材料后取中位数。零覆盖统计量留空。03 保留全部材料及核心标记。

### Cross 未出现指定九词且 HP1 至少两条、最大病害≤20 的全部记录

按独立字母数字词匹配 MILAN、VPM1、KACHU、MUTUS、MUCUY、KUTZ、BORL14、NADI、NAINA，忽略大小写。无法据此判断 2NS 基因型。

| GID | Cross | n_years | robustness_tier | core14 | q90_disease | worst_disease |
|---|---|---|---|---|---|---|
| 7400769 | NELOKI//SOKOLL/EXCALIBUR | 6 | not_robust | False | 10.179 | 18.71 |
| 6564550 | MAYIL #1 | 2 | not_robust | False | 20 | 29.444 |

| GID | hp1_n | hp1_environments | hp1_layers | hp1_median_disease | hp1_p90 | hp1_max_disease | hp1_median_advantage |
|---|---|---|---|---|---|---|---|
| 7400769 | 8 | 6 | 8 | 10 | 11.615 | 15.385 | 78.497 |
| 6564550 | 5 | 3 | 3 | 10 | 20 | 20 | 79.219 |

主表名称与选择史复核如下。7400769 的 Cross 有两种写法，选择史一致，名称需核实。6564550 的 5 条强压观测仅涉及 3 层。

| GID | Cross | Sel_Hist | records |
|---|---|---|---|
| 6564550 | MAYIL #1 | CMSS08Y01129T-099M-099Y-3M-0Y-5M-0Y | 12 |
| 7400769 | NELOKI//SOKOLL/EXCALIBUR | CMSA11Y00507S-099Y-099M-099NJ-099NJ-19WGY-0B | 15 |
| 7400769 | NINGA #1 | CMSA11Y00507S-099Y-099M-099NJ-099NJ-19WGY-0B | 14 |

## 4 播期与反转

同 GID、圃、地点、年份内按 Entry 匹配两播期，另按每播期 GID 中位数配对。Δy 为第二减第一。双侧 Wilcoxon 删除零差，绝对差取并列平均秩，正态近似含并列方差及连续性校正。重复材料与共享环境限制独立性，p 值仅作探索。

| method | n | mean | median | positive | zero | negative | nonzero | Wplus | p |
|---|---|---|---|---|---|---|---|---|---|
| entry | 14295 | -0.60986 | 0 | 0.16041 | 0.65142 | 0.18818 | 4983 | 5.6323e+06 | 1.3386e-08 |
| gid_median | 13844 | -0.59512 | 0 | 0.15111 | 0.6709 | 0.17798 | 4556 | 4.7016e+06 | 3.5619e-08 |

两口径中位差均为零。04 主表列各地点、年份和全部 20 对。HP1 以圃×环境为单位，同层同 GID 取中位数。每对在共享 GID 上计算 Spearman 和各自原尺度 20%、80% 分位数，含边界平局。任一方向由低端至高端计一次，分母为共享数。按共享数降序取前 15，同数按层名排序。名称中斜线分隔圃和环境。

| method | left | right | n | rho | reversal_n | reversal_prop | same_nursery |
|---|---|---|---|---|---|---|---|
| HP1 | 13HZAN / Jashore_2022_1st_sowing | 13HZAN / Jashore_2022_2nd_sowing | 291 | 0.44635 | 86 | 0.29553 | True |
| HP1 | 36SAWSN / Jashore_2019_1st_sowing | 36SAWSN / Okinawa_2019_1st_sowing | 289 | 0.41691 | 35 | 0.12111 | True |
| HP1 | 51IBWSN / Jashore_2019_2nd_sowing | 51IBWSN / Okinawa_2019_1st_sowing | 289 | 0.48651 | 48 | 0.16609 | True |
| HP1 | 36SAWSN / Jashore_2019_1st_sowing | 36SAWSN / Okinawa_2019_2nd_sowing | 288 | 0.50409 | 26 | 0.090278 | True |
| HP1 | 36SAWSN / Okinawa_2019_1st_sowing | 36SAWSN / Okinawa_2019_2nd_sowing | 288 | 0.75089 | 4 | 0.013889 | True |
| HP1 | 53IBWSN / Jashore_2021_1st_sowing | 53IBWSN / Jashore_2022_1st_sowing | 274 | 0.43995 | 44 | 0.16058 | True |
| HP1 | 53IBWSN / Jashore_2021_1st_sowing | 53IBWSN / Jashore_2022_2nd_sowing | 274 | 0.42699 | 31 | 0.11314 | True |
| HP1 | 53IBWSN / Jashore_2022_1st_sowing | 53IBWSN / Jashore_2022_2nd_sowing | 274 | 0.4859 | 14 | 0.051095 | True |
| HP1 | 35SAWSN / Okinawa_2019_1st_sowing | 35SAWSN / Okinawa_2019_2nd_sowing | 267 | 0.71671 | 9 | 0.033708 | True |
| HP1 | 35SAWSN / Jashore_2019_1st_sowing | 35SAWSN / Okinawa_2019_1st_sowing | 247 | 0.43995 | 31 | 0.12551 | True |
| HP1 | 35SAWSN / Jashore_2019_1st_sowing | 35SAWSN / Okinawa_2019_2nd_sowing | 247 | 0.3998 | 30 | 0.12146 | True |
| HP1 | 54IBWSN / Jashore_2022_1st_sowing | 54IBWSN / Jashore_2022_2nd_sowing | 247 | 0.62989 | 53 | 0.21457 | True |
| HP1 | 35SAWSN / Jashore_2019_1st_sowing | 35SAWSN / Jashore_2019_2nd_sowing | 234 | 0.3799 | 24 | 0.10256 | True |
| HP1 | 35SAWSN / Jashore_2019_2nd_sowing | 35SAWSN / Okinawa_2019_1st_sowing | 234 | 0.48608 | 18 | 0.076923 | True |
| HP1 | 35SAWSN / Jashore_2019_2nd_sowing | 35SAWSN / Okinawa_2019_2nd_sowing | 234 | 0.47246 | 16 | 0.068376 | True |

## 来源与复核

在本目录运行 stage1_report.py 可重建结果。三张输入表读取前后 SHA256 一致。

- history\standardized\historical_long_primary_observed.csv d4e3c5dde4fdc7adaaa57a9742bc55dbc140c11efbdbc0748937dffd61bfacc7
- history\cross_year_analysis\tables\06_eligible_cross_year_gid_candidates.csv cf2046d1c2293de89074be472441fa6dc7ea4aea3eaafc680a7f47d4260177d8
- history\validation_portfolio_analysis\tables\01_nonredundant_validation_portfolio.csv 3dc0327a8edcab89eec80f37396c186fd0c9c9347a14a5c50239c7030b0e7134