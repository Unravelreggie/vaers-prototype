# VAERS 工具技术说明

本文档描述数据生成路径、数据库表结构、可视化口径和数据挖掘公式，目标是让公式验证和结果复核没有歧义。

## 1. 数据来源与生成路径

### 1.1 原始数据

原始 VAERS 数据目录：

```text
AllVAERSDataCSVS/
```

每个年份包含三类 CSV：

```text
YYYYVAERSDATA.csv
YYYYVAERSVAX.csv
YYYYVAERSSYMPTOMS.csv
```

另有：

```text
NonDomesticVAERSDATA.csv
NonDomesticVAERSVAX.csv
NonDomesticVAERSSYMPTOMS.csv
```

### 1.2 三张大表生成

脚本：

```text
merge_vaers_three_tables.py
```

输出：

```text
merged_vaers_tables/VAERS_DATA_all.csv
merged_vaers_tables/VAERS_VAX_all.csv
merged_vaers_tables/VAERS_SYMPTOMS_all.csv
```

合并方式：

```text
同类型表按表头纵向合并
不进行 DATA/VAX/SYMPTOMS 宽表 join
```

每行追加来源字段：

```text
SOURCE_FILE
SOURCE_GROUP
SOURCE_YEAR
```

### 1.3 DuckDB 生成

脚本：

```text
build_vaers_duckdb.py
```

核心表：

```text
vaers_data
vaers_vax
vaers_symptoms
symptoms_long
symptoms_report
vax_report
vax_type_symptom_counts
meddra_pt_map
```

### 1.4 MedDRA 中英映射

来源 Excel：

```text
meddra_cache.xlsx
```

原始路径：

```text
E:\PV_Pf\platform\shared_data\meddra\meddra_cache.xlsx
```

复制后路径：

```text
D:\PV工作文件\信号分析与真实世界\VAERS\meddra_cache.xlsx
```

导入脚本：

```text
import_meddra_pt_map.py
```

输出 CSV：

```text
meddra_pt_map.csv
```

DuckDB 表：

```text
meddra_pt_map
```

字段：

```text
PT_EN
PT_ZH
PT_CODE
SOC_EN
SOC_ZH
SOC_CODE
PRIMARY_SOC
```

## 2. 数据表关系

三张 VAERS 原始逻辑表通过 `VAERS_ID` 关联：

```text
vaers_data.VAERS_ID
vaers_vax.VAERS_ID
vaers_symptoms.VAERS_ID
```

关系性质：

```text
vaers_data       报告级主表，通常一个 VAERS_ID 一行
vaers_vax        疫苗表，一个 VAERS_ID 可有多个疫苗
vaers_symptoms   症状表，一个 VAERS_ID 可有多个 PT，每行最多 5 个 PT 字段
```

## 3. MedDRA PT 去重口径

`vaers_symptoms` 中 PT 原始字段：

```text
SYMPTOM1
SYMPTOM2
SYMPTOM3
SYMPTOM4
SYMPTOM5
```

首先展开为长表：

```sql
symptoms_long(VAERS_ID, SYMPTOM, SYMPTOM_VERSION, SOURCE_GROUP, SOURCE_YEAR)
```

然后去重为报告级 PT 表：

```sql
CREATE TABLE symptoms_report AS
SELECT DISTINCT VAERS_ID, SYMPTOM
FROM symptoms_long;
```

所有 PT 统计、可视化和数据挖掘默认使用：

```text
symptoms_report
```

因此统计单位为：

```text
DISTINCT VAERS_ID + MedDRA PT
```

同一报告中重复出现的同一 PT 只计一次。

## 4. 疫苗去重口径

疫苗报告表：

```sql
CREATE TABLE vax_report AS
SELECT DISTINCT
    VAERS_ID,
    VAX_TYPE,
    VAX_NAME,
    VAX_MANU,
    SOURCE_GROUP,
    SOURCE_YEAR
FROM vaers_vax;
```

目标疫苗集合通过 `vax_report` 筛选得到，避免同一报告内重复疫苗行造成报告数膨胀。

## 5. 筛选条件定义

### 5.1 疫苗筛选

用户可筛选：

```text
VAX_TYPE 多选
VAX_NAME 多选
VAX_NAME 文本包含
VAX_MANU 多选
VAX_MANU 文本包含
```

生成目标疫苗报告集合：

```sql
target_vaccine_reports =
SELECT DISTINCT v.VAERS_ID
FROM vax_report v
WHERE vaccine_filter
```

### 5.2 人群筛选

人群筛选来自 `vaers_data`：

```text
SOURCE_GROUP
SOURCE_YEAR_NUM
SEX
AGE_YRS_NUM
SERIOUS
```

`SERIOUS` 派生规则：

```sql
CASE
    WHEN DIED = 'Y'
      OR L_THREAT = 'Y'
      OR HOSPITAL = 'Y'
      OR X_STAY = 'Y'
      OR DISABLE = 'Y'
      OR BIRTH_DEFECT = 'Y'
    THEN 'Y'
    ELSE ''
END AS SERIOUS
```

## 6. 可视化口径

### 6.1 数据概览

报告数：

```sql
COUNT(DISTINCT d.VAERS_ID)
```

疫苗记录数：

```sql
COUNT(*)
FROM vaers_vax
JOIN selected_ids
```

PT 术语数：

```sql
COUNT(*)
FROM symptoms_report
JOIN selected_ids
```

严重报告数：

```sql
COUNT(DISTINCT d.VAERS_ID)
WHERE d.SERIOUS = 'Y'
```

### 6.2 PT Top 统计

```sql
SELECT
    s.SYMPTOM,
    COUNT(DISTINCT s.VAERS_ID) AS reports
FROM symptoms_report s
JOIN selected_ids ids ON ids.VAERS_ID = s.VAERS_ID
GROUP BY s.SYMPTOM
ORDER BY reports DESC
```

PT 双语展示：

```sql
LEFT JOIN meddra_pt_map m
ON m.PT_EN = s.SYMPTOM
```

显示：

```text
PT_ZH / PT_EN
SOC_ZH / SOC_EN
```

### 6.3 年龄组

年龄组定义：

```sql
CASE
    WHEN AGE_YRS_NUM < 18 THEN '<18'
    WHEN AGE_YRS_NUM < 30 THEN '18-29'
    WHEN AGE_YRS_NUM < 45 THEN '30-44'
    WHEN AGE_YRS_NUM < 65 THEN '45-64'
    WHEN AGE_YRS_NUM >= 65 THEN '65+'
    ELSE 'Unknown'
END
```

排序：

```text
<18
18-29
30-44
45-64
65+
Unknown
```

### 6.4 年龄组性别堆叠直方图

分组：

```sql
age_group
sex_group
```

性别分组：

```sql
CASE
    WHEN SEX = 'M' THEN '男性'
    WHEN SEX = 'F' THEN '女性'
    ELSE '未知'
END
```

报告数：

```sql
reports = COUNT(DISTINCT VAERS_ID)
```

年龄组总数：

```text
age_total = SUM(reports) within age_group
```

组内比例：

```text
proportion = reports / age_total
```

图形规则：

```text
x 轴：年龄组
y 轴：报告数
颜色：性别
柱顶标签：age_total
柱内标签：proportion
```

### 6.5 地域分布

地域字段：

```text
vaers_data.STATE
```

显示规则：

```sql
CASE
    WHEN STATE is blank AND SOURCE_GROUP = 'NonDomestic'
        THEN 'NonDomestic/境外'
    WHEN STATE is blank
        THEN 'Unknown/未知'
    ELSE STATE
END
```

美国州地图仅使用：

```text
region matches [A-Z]{2}
```

## 7. 数据挖掘定义

### 7.1 目标疫苗集合

目标疫苗集合由左侧疫苗筛选得到：

```sql
target =
SELECT DISTINCT d.VAERS_ID
FROM (
    SELECT DISTINCT v.VAERS_ID
    FROM vax_report v
    WHERE vaccine_filter
) target_vax
JOIN vaers_data d ON d.VAERS_ID = target_vax.VAERS_ID
WHERE data_filter
```

### 7.2 背景集合

背景集合由人群筛选和数据挖掘页的对照背景共同决定：

```sql
universe =
SELECT DISTINCT d.VAERS_ID
FROM vaers_data d
WHERE data_filter
  AND background_filter
```

背景模式：

```text
全部 VAERS 背景：background_filter = 1=1
所选疫苗类型内对照：universe 中必须存在所选 VAX_TYPE
自定义背景疫苗类型：universe 中必须存在自定义 VAX_TYPE
```

### 7.3 2x2 表定义

对每个 PT：

```text
a = target 中报告了该 PT 的 VAERS_ID 数
b = target 中未报告该 PT 的 VAERS_ID 数
c = universe 非 target 中报告了该 PT 的 VAERS_ID 数
d = universe 非 target 中未报告该 PT 的 VAERS_ID 数
```

SQL 等价定义：

```text
target_total = COUNT(target)
all_total = COUNT(universe)
symptom_total = universe 中报告该 PT 的报告数
a = target 中报告该 PT 的报告数
b = target_total - a
c = symptom_total - a
d = all_total - target_total - c
```

要求：

```text
a >= 最小 a 值
all_total > target_total
target_total > a
```

如果目标集合等于背景集合，则没有有效“其他疫苗”对照，信号表为空。

## 8. 数据挖掘公式

以下公式在 `vaers_streamlit_app.py` 的 `add_signal_statistics()` 中实现。

### 8.1 连续性校正

为了避免 0 计数导致除零，ROR 和 PRR 使用 0.5 校正：

```text
eps = 0.5
```

### 8.2 ROR

```text
ROR = ((a + eps) * (d + eps)) / ((b + eps) * (c + eps))
```

### 8.3 ROR 95% CI

标准误：

```text
SE_log_ROR = sqrt(
    1/(a + eps)
  + 1/(b + eps)
  + 1/(c + eps)
  + 1/(d + eps)
)
```

下限：

```text
ROR_L95 = ROR * exp(-1.96 * SE_log_ROR)
```

上限：

```text
ROR_U95 = ROR * exp( 1.96 * SE_log_ROR)
```

### 8.4 PRR

```text
PRR =
    ((a + eps) / (a + b + 2 * eps))
    /
    ((c + eps) / (c + d + 2 * eps))
```

### 8.5 Chi-square

```text
N = a + b + c + d

Chi-square =
    N * (a*d - b*c)^2
    /
    ((a+b) * (c+d) * (a+c) * (b+d))
```

若分母为 0，则记为 0。

### 8.6 EBGM / MGPS-style 经验贝叶斯

当前实现为单 Gamma 经验贝叶斯收缩近似，用于探索性信号筛查，不是 FDA 完整双 Gamma MGPS 复刻。

期望值：

```text
E = ((a + c) * (a + b)) / (a + b + c + d)
```

原始报告比：

```text
R = a / E
```

在候选 PT 集合中，对有效 `R` 用矩估计 Gamma 先验：

```text
mean_R = mean(R)
var_R = var(R)
```

若：

```text
var_R > mean_R
```

则：

```text
alpha = max(mean_R^2 / (var_R - mean_R), 0.2)
beta  = max(mean_R   / (var_R - mean_R), 0.2)
```

否则：

```text
alpha = 1
beta = 1
```

后验：

```text
posterior_alpha = a + alpha
posterior_beta  = E + beta
```

对数后验均值近似：

```text
log_EBGM = digamma(posterior_alpha) - log(posterior_beta)
```

对数后验标准差近似：

```text
log_sd = sqrt(trigamma(posterior_alpha))
```

EBGM：

```text
EBGM = exp(log_EBGM)
```

90% 经验贝叶斯区间：

```text
EB05 = exp(log_EBGM - 1.645 * log_sd)
EB95 = exp(log_EBGM + 1.645 * log_sd)
```

### 8.7 信号标记规则

PRR 信号：

```text
a >= 3
PRR >= 2
Chi-square >= 4
```

ROR 信号：

```text
a >= 3
ROR_L95 > 1
```

EBGM 信号：

```text
a >= 3
EB05 > 1
```

## 9. 分层信号分析

### 9.1 性别、年龄、年份分层

每个分层内重新构造 2x2 表：

```text
group_value = 性别 / 年龄组 / 年份
```

公式仍使用第 7-8 节。

### 9.2 生产厂家和批号维度

生产厂家和批号维度用于目标疫苗集合内部比较。

即：

```text
某厂家或批号
vs
目标疫苗集合内其他厂家或批号
```

这不同于全 VAERS 背景，目的是帮助排查目标疫苗集合内部差异。

## 10. 复核建议

### 10.1 检查 PT 是否重复计数

```sql
SELECT COUNT(*)
FROM (
    SELECT VAERS_ID, SYMPTOM
    FROM symptoms_report
    GROUP BY VAERS_ID, SYMPTOM
    HAVING COUNT(*) > 1
);
```

期望结果：

```text
0
```

### 10.2 手工复核某个 PT 的 2x2 表

以某个目标疫苗和 PT 为例：

```sql
WITH
target AS (...),
universe AS (...),
pt_reports AS (
    SELECT DISTINCT VAERS_ID
    FROM symptoms_report
    WHERE SYMPTOM = 'Myocarditis'
)
SELECT
    COUNT(DISTINCT CASE WHEN t.VAERS_ID IS NOT NULL AND p.VAERS_ID IS NOT NULL THEN u.VAERS_ID END) AS a,
    COUNT(DISTINCT CASE WHEN t.VAERS_ID IS NOT NULL AND p.VAERS_ID IS NULL THEN u.VAERS_ID END) AS b,
    COUNT(DISTINCT CASE WHEN t.VAERS_ID IS NULL AND p.VAERS_ID IS NOT NULL THEN u.VAERS_ID END) AS c,
    COUNT(DISTINCT CASE WHEN t.VAERS_ID IS NULL AND p.VAERS_ID IS NULL THEN u.VAERS_ID END) AS d
FROM universe u
LEFT JOIN target t ON t.VAERS_ID = u.VAERS_ID
LEFT JOIN pt_reports p ON p.VAERS_ID = u.VAERS_ID;
```

将得到的 a/b/c/d 代入第 8 节公式，应与前端数据挖掘表一致。

## 11. 机器学习技术口径

### 11.1 页面目标

机器学习页面实现 Random Forest 分类模型，用于探索 VAERS 报告数据中的关联模式。

它不用于：

```text
因果推断
真实风险预测
发生率估计
疫苗安全结论判定
```

### 11.2 数据抽样

训练数据来自当前左侧筛选条件。

目标报告集合：

```sql
SELECT DISTINCT d.VAERS_ID
FROM (
    SELECT DISTINCT v.VAERS_ID
    FROM vax_report v
    WHERE vaccine_filter
) target
JOIN vaers_data d ON d.VAERS_ID = target.VAERS_ID
WHERE data_filter
```

为了保证前端交互速度，训练时按 hash 随机排序后限制最大样本量：

```sql
ORDER BY hash(VAERS_ID, random_seed)
LIMIT max_rows
```

### 11.3 支持任务

#### 11.3.1 严重报告预测

目标变量：

```text
TARGET = 1 if SERIOUS = 'Y'
TARGET = 0 otherwise
```

其中 `SERIOUS` 在构建数据库时派生：

```sql
CASE
    WHEN DIED = 'Y'
      OR L_THREAT = 'Y'
      OR HOSPITAL = 'Y'
      OR X_STAY = 'Y'
      OR DISABLE = 'Y'
      OR BIRTH_DEFECT = 'Y'
    THEN 'Y'
    ELSE ''
END AS SERIOUS
```

为避免数据泄漏，模型特征不包含：

```text
DIED
L_THREAT
HOSPITAL
X_STAY
DISABLE
BIRTH_DEFECT
SERIOUS
```

#### 11.3.2 指定 MedDRA PT 预测

目标变量：

```text
TARGET = 1 if VAERS_ID exists in symptoms_report where SYMPTOM = target_pt
TARGET = 0 otherwise
```

SQL 逻辑：

```sql
LEFT JOIN (
    SELECT DISTINCT VAERS_ID
    FROM symptoms_report
    WHERE SYMPTOM = target_pt
) pt ON pt.VAERS_ID = d.VAERS_ID
```

### 11.4 特征

当前 Random Forest 使用结构化特征：

```text
AGE_YRS_NUM
AGE_GROUP
SEX
SOURCE_GROUP
SOURCE_YEAR
STATE
NUMDAYS_NUM
VAX_TYPE
VAX_NAME
VAX_MANU
VAX_DOSE_SERIES
```

数值特征：

```text
AGE_YRS_NUM
NUMDAYS_NUM
```

分类特征：

```text
AGE_GROUP
SEX
SOURCE_GROUP
SOURCE_YEAR
STATE
VAX_TYPE
VAX_NAME
VAX_MANU
VAX_DOSE_SERIES
```

### 11.5 预处理

数值特征：

```text
SimpleImputer(strategy='median')
```

分类特征：

```text
SimpleImputer(strategy='most_frequent')
OneHotEncoder(handle_unknown='ignore', max_categories=50)
```

使用 `max_categories=50` 是为了控制高基数分类变量带来的特征膨胀。

### 11.6 训练/测试拆分

使用分层拆分：

```text
train_test_split(..., stratify=y)
```

可配置：

```text
test_size
random_seed
```

如果阳性或阴性样本少于 2 条，则不训练模型。

### 11.7 模型

模型：

```text
RandomForestClassifier
```

可配置参数：

```text
n_estimators
max_depth
min_samples_leaf
class_weight
random_state
```

类别权重：

```text
balanced
none
```

### 11.8 评价指标

输出指标：

```text
ROC-AUC
PR-AUC
Accuracy
Sensitivity / Recall
Specificity
Precision
F1
```

混淆矩阵：

```text
TN FP
FN TP
```

Specificity：

```text
Specificity = TN / (TN + FP)
```

Sensitivity / Recall：

```text
Sensitivity = TP / (TP + FN)
```

Precision：

```text
Precision = TP / (TP + FP)
```

F1：

```text
F1 = 2 * Precision * Recall / (Precision + Recall)
```

### 11.9 特征重要性

特征重要性来自：

```text
RandomForestClassifier.feature_importances_
```

展示的是 one-hot 后的特征项重要性。例如：

```text
cat__VAX_TYPE_COVID19
cat__SEX_F
num__AGE_YRS_NUM
```

该重要性表示模型分类时使用该特征的相对贡献，不代表因果效应。
