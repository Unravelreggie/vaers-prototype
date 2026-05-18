# VAERS 检索、可视化与信号挖掘工具

本项目把 VAERS 全时间段公开 CSV 数据整理为三张大表，导入 DuckDB，并通过 Streamlit 提供交互式检索、描述性统计、人群分布和不成比例报告信号挖掘。

当前工作目录：

```text
D:\PV工作文件\信号分析与真实世界\VAERS
```

## 主要文件

```text
AllVAERSDataCSVS/                 原始 VAERS 年度 CSV
merged_vaers_tables/              合并后的三张大表 CSV
VAERS_DATA_all.csv                报告主表
VAERS_VAX_all.csv                 疫苗暴露表
VAERS_SYMPTOMS_all.csv            MedDRA PT 症状表

merge_vaers_three_tables.py       合并年度 CSV 为三张大表
build_vaers_duckdb.py             构建 vaers.duckdb
import_meddra_pt_map.py           导入 MedDRA PT 中英文映射
vaers_streamlit_app.py            Streamlit 前端应用

vaers.duckdb                      DuckDB 分析数据库
meddra_cache.xlsx                 MedDRA 中英层级原始 Excel
meddra_pt_map.csv                 PT/SOC 中英文映射
vaers_vaccine_type_map.csv        VAERS 疫苗类型代码映射
```

## 启动应用

推荐直接使用 `vaers` Conda 环境中的 Python 启动：

```powershell
cd "D:\PV工作文件\信号分析与真实世界\VAERS"
E:\miniconda\envs\vaers\python.exe -m streamlit run vaers_streamlit_app.py --server.port 8511 --server.address 127.0.0.1
```

访问：

```text
http://127.0.0.1:8511
```

## 数据生成路径

1. 原始年度 CSV：

```text
AllVAERSDataCSVS/
```

2. 合并为三张全量 CSV：

```powershell
python merge_vaers_three_tables.py
```

输出：

```text
merged_vaers_tables/VAERS_DATA_all.csv
merged_vaers_tables/VAERS_VAX_all.csv
merged_vaers_tables/VAERS_SYMPTOMS_all.csv
```

3. 构建 DuckDB：

```powershell
E:\miniconda\envs\vaers\python.exe build_vaers_duckdb.py
```

4. 导入 MedDRA PT/SOC 中英映射：

```powershell
E:\miniconda\envs\vaers\python.exe import_meddra_pt_map.py
```

## 数据库核心表

```text
vaers_data                  报告主表
vaers_vax                   疫苗记录表
vaers_symptoms              VAERS 原始症状宽表
symptoms_long               将 SYMPTOM1-5 展开后的长表
symptoms_report             DISTINCT VAERS_ID + PT，避免同一报告内 PT 重复计数
vax_report                  DISTINCT VAERS_ID + 疫苗字段，减少重复
vax_type_symptom_counts     VAX_TYPE × PT 预聚合表
meddra_pt_map               PT/SOC 中英文映射
```

## 重要解释

VAERS 是自发报告系统，适合做报告数统计、报告比例信号探索和数据挖掘，不适合直接推断真实发生率或因果关系。应用中的 ROR、PRR、Chi-square、EBGM 均为不成比例报告分析指标，不等于真实风险。

