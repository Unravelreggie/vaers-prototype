from __future__ import annotations

import csv
import math
import os
from pathlib import Path

import duckdb
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import plotly.io as pio
import streamlit as st
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import RandomForestClassifier
from sklearn.impute import SimpleImputer
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import train_test_split
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import OneHotEncoder


ROOT = Path(__file__).resolve().parent
DB_PATH_ENV = os.getenv("VAERS_DB_PATH")
if DB_PATH_ENV:
    DB_PATH = Path(DB_PATH_ENV)
else:
    DB_PATH = ROOT / "vaers.duckdb"
    if not DB_PATH.exists():
        DB_PATH = ROOT / "sample_vaers.duckdb"
if not DB_PATH.is_absolute():
    DB_PATH = ROOT / DB_PATH
VAX_TYPE_MAP_PATH = ROOT / "vaers_vaccine_type_map.csv"


st.set_page_config(page_title="VAERS 检索分析平台", layout="wide")
pio.json.config.default_engine = "json"


def connect_db() -> duckdb.DuckDBPyConnection:
    return duckdb.connect(str(DB_PATH), read_only=True)


@st.cache_data(show_spinner=False)
def query_df(sql: str, params: tuple = ()) -> pd.DataFrame:
    with connect_db() as con:
        return con.execute(sql, params).fetchdf()


@st.cache_data(show_spinner=False)
def load_vaccine_type_map() -> pd.DataFrame:
    if not VAX_TYPE_MAP_PATH.exists():
        return pd.DataFrame(columns=["VAX_TYPE", "VAX_DESCRIPTION_EN", "VAX_DESCRIPTION_ZH"])
    with VAX_TYPE_MAP_PATH.open("r", encoding="utf-8-sig", newline="") as file:
        return pd.DataFrame(list(csv.DictReader(file)))


def vaccine_type_label(code: str, mapping: dict[str, str]) -> str:
    if not code:
        return "全部疫苗类型"
    description = mapping.get(code)
    if description:
        return f"{code} - {description}"
    return f"{code} - 未在手册映射表中找到"


def source_group_label(value: str) -> str:
    return {
        "All": "全部来源",
        "Domestic": "美国本土",
        "NonDomestic": "非美国/境外",
    }.get(value, value)


def sex_label(value: str) -> str:
    return {
        "F": "女性",
        "M": "男性",
        "U": "未知",
    }.get(value, value)


def sql_list(values: list[str]) -> tuple[str, list[str]]:
    placeholders = ", ".join(["?"] * len(values))
    return placeholders, values


def metric_count(sql: str, params: tuple = ()) -> int:
    with connect_db() as con:
        row = con.execute(sql, params).fetchone()
    if row is None:
        return 0
    value = row[0]
    return int(value or 0)


def digamma(x: float) -> float:
    result = 0.0
    while x < 7.0:
        result -= 1.0 / x
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return result + math.log(x) - 0.5 * inv - inv2 / 12.0 + inv2 * inv2 / 120.0


def trigamma(x: float) -> float:
    result = 0.0
    while x < 7.0:
        result += 1.0 / (x * x)
        x += 1.0
    inv = 1.0 / x
    inv2 = inv * inv
    return result + inv + inv2 / 2.0 + inv2 * inv / 6.0 - inv2 * inv2 * inv / 30.0


def add_signal_statistics(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    out = df.copy()
    for col in ["a", "b", "c", "d", "target_total", "background_total", "all_total"]:
        if col in out.columns:
            out[col] = pd.to_numeric(out[col], errors="coerce").fillna(0)

    a = out["a"].astype(float)
    b = out["b"].astype(float)
    c = out["c"].astype(float)
    d = out["d"].astype(float)
    eps = 0.5

    out["ROR"] = ((a + eps) * (d + eps)) / ((b + eps) * (c + eps))
    out["PRR"] = ((a + eps) / (a + b + 2 * eps)) / ((c + eps) / (c + d + 2 * eps))
    out["Chi-square"] = (
        ((a + b + c + d) * (a * d - b * c) ** 2)
        / ((a + b) * (c + d) * (a + c) * (b + d)).replace(0, pd.NA)
    ).fillna(0)
    out["ROR_L95"] = out["ROR"] * ((-1.96 * ((1 / (a + eps) + 1 / (b + eps) + 1 / (c + eps) + 1 / (d + eps)) ** 0.5)).apply(math.exp))
    out["ROR_U95"] = out["ROR"] * ((1.96 * ((1 / (a + eps) + 1 / (b + eps) + 1 / (c + eps) + 1 / (d + eps)) ** 0.5)).apply(math.exp))

    expected = ((a + c) * (a + b) / (a + b + c + d).replace(0, pd.NA)).fillna(0).astype(float)
    ratio = (a / expected.replace(0, pd.NA)).replace([math.inf, -math.inf], pd.NA).dropna()
    mean_ratio = float(ratio.mean()) if not ratio.empty else 1.0
    var_ratio = float(ratio.var(ddof=1)) if len(ratio) > 1 else 1.0
    if var_ratio > mean_ratio:
        alpha = max(mean_ratio * mean_ratio / (var_ratio - mean_ratio), 0.2)
        beta = max(mean_ratio / (var_ratio - mean_ratio), 0.2)
    else:
        alpha = 1.0
        beta = 1.0

    ebgm = []
    eb05 = []
    eb95 = []
    for observed, exp_value in zip(a, expected):
        post_alpha = observed + alpha
        post_beta = float(exp_value) + beta
        log_mean = digamma(post_alpha) - math.log(post_beta)
        log_sd = math.sqrt(max(trigamma(post_alpha), 1e-12))
        ebgm.append(math.exp(log_mean))
        eb05.append(math.exp(log_mean - 1.645 * log_sd))
        eb95.append(math.exp(log_mean + 1.645 * log_sd))
    out["EBGM"] = ebgm
    out["EB05"] = eb05
    out["EB95"] = eb95
    out["PRR_signal"] = (out["a"] >= 3) & (out["PRR"] >= 2) & (out["Chi-square"] >= 4)
    out["ROR_signal"] = (out["a"] >= 3) & (out["ROR_L95"] > 1)
    out["EBGM_signal"] = (out["a"] >= 3) & (out["EB05"] > 1)
    return out


def format_signal_table(df: pd.DataFrame) -> pd.DataFrame:
    display = enrich_pt_columns(df.copy())
    if "SOC_ZH" in display.columns and "SOC_EN" in display.columns:
        display["SOC_LABEL"] = display.apply(
            lambda row: f"{row['SOC_ZH']} / {row['SOC_EN']}" if row["SOC_ZH"] and row["SOC_EN"] else row.get("SOC_ZH", "") or row.get("SOC_EN", ""),
            axis=1,
        )
    rename = {
        "PT_LABEL": "MedDRA PT（中英）",
        "SYMPTOM": "MedDRA PT 英文",
        "PT_ZH": "MedDRA PT 中文",
        "SOC_LABEL": "SOC（中英）",
        "SOC_ZH": "SOC 中文",
        "SOC_EN": "SOC 英文",
        "a": "a 目标疫苗+目标 PT",
        "b": "b 目标疫苗+其他 PT",
        "c": "c 其他疫苗+目标 PT",
        "d": "d 其他疫苗+其他 PT",
        "ROR_L95": "ROR 95%CI 下限",
        "ROR_U95": "ROR 95%CI 上限",
        "Chi-square": "卡方",
        "EBGM": "EBGM",
        "EB05": "EB05",
        "EB95": "EB95",
        "PRR_signal": "PRR 信号",
        "ROR_signal": "ROR 信号",
        "EBGM_signal": "EBGM 信号",
    }
    numeric_cols = ["ROR", "PRR", "Chi-square", "ROR_L95", "ROR_U95", "EBGM", "EB05", "EB95"]
    for col in numeric_cols:
        if col in display.columns:
            display[col] = display[col].astype(float).round(3)
    display = display.rename(columns=rename)
    preferred = [
        "MedDRA PT（中英）",
        "SOC（中英）",
        "MedDRA PT 英文",
        "MedDRA PT 中文",
        "SOC 英文",
        "SOC 中文",
        "性别",
        "年龄组",
        "年份",
        "生产厂家",
        "批号",
        "a 目标疫苗+目标 PT",
        "b 目标疫苗+其他 PT",
        "c 其他疫苗+目标 PT",
        "d 其他疫苗+其他 PT",
        "target_total",
        "background_total",
        "all_total",
        "ROR",
        "ROR 95%CI 下限",
        "ROR 95%CI 上限",
        "PRR",
        "卡方",
        "EBGM",
        "EB05",
        "EB95",
        "PRR 信号",
        "ROR 信号",
        "EBGM 信号",
    ]
    ordered = [col for col in preferred if col in display.columns]
    rest = [col for col in display.columns if col not in ordered]
    return display[ordered + rest]


FEATURE_GROUP_LABELS = {
    "AGE": "年龄 / Age",
    "SEX": "性别 / Sex",
    "SOURCE": "数据来源/年份 / Source",
    "STATE": "地域/州 / State",
    "NUMDAYS": "接种至发病天数 / Days to onset",
    "VAX": "疫苗信息 / Vaccine",
}


FEATURE_LABELS = {
    "AGE_YRS_NUM": "年龄（年） / Age in years",
    "AGE_GROUP": "年龄组 / Age group",
    "SEX": "性别 / Sex",
    "SOURCE_GROUP": "数据来源 / Source group",
    "SOURCE_YEAR": "来源年份 / Source year",
    "STATE": "地域/州 / State",
    "NUMDAYS_NUM": "接种至发病天数 / Days to onset",
    "VAX_TYPE": "疫苗类型 / Vaccine type",
    "VAX_NAME": "疫苗名称 / Vaccine name",
    "VAX_MANU": "生产厂家 / Manufacturer",
    "VAX_DOSE_SERIES": "剂次 / Dose series",
}


def feature_base_name(feature: str) -> str:
    name = feature.replace("num__", "").replace("cat__", "")
    for base in sorted(FEATURE_LABELS, key=len, reverse=True):
        if name == base or name.startswith(base + "_"):
            return base
    return name.split("_")[0]


def feature_value_name(feature: str, base: str) -> str:
    name = feature.replace("num__", "").replace("cat__", "")
    prefix = base + "_"
    if name.startswith(prefix):
        return name[len(prefix) :]
    return ""


def format_feature_importance(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    out = df.copy()
    out["feature_base"] = out["feature"].apply(feature_base_name)
    out["特征组（中英）"] = out["feature_base"].map(FEATURE_GROUP_LABELS).fillna(out["feature_base"])
    out["特征（中英）"] = out["feature_base"].map(FEATURE_LABELS).fillna(out["feature_base"])
    out["特征取值"] = out.apply(lambda row: feature_value_name(row["feature"], row["feature_base"]), axis=1)
    out["特征展示（中英）"] = out["特征（中英）"]
    has_value = out["特征取值"].fillna("").astype(str).str.len() > 0
    out.loc[has_value, "特征展示（中英）"] = out.loc[has_value, "特征（中英）"] + ": " + out.loc[has_value, "特征取值"]
    out["重要性"] = out["importance"].astype(float).round(6)
    return out[["特征组（中英）", "特征（中英）", "特征取值", "特征展示（中英）", "重要性", "feature", "feature_group"]]


def build_ml_summary(
    task_type: str,
    target_pt: str,
    test_size: float,
    class_weight_mode: str,
    n_estimators: int,
    max_depth: int | None,
    min_samples_leaf: int,
    metrics: dict,
    confusion: pd.DataFrame,
    importance_display: pd.DataFrame,
) -> str:
    positive = int(metrics.get("阳性样本数", 0))
    negative = int(metrics.get("阴性样本数", 0))
    total = positive + negative
    positive_rate = positive / total if total else 0
    target_label = "严重报告（SERIOUS=1）" if task_type == "严重报告预测" else f"指定 MedDRA PT：{target_pt}"
    depth_label = "不限制" if max_depth is None else str(max_depth)

    top_features = []
    if not importance_display.empty:
        for _, row in importance_display.head(5).iterrows():
            value = str(row.get("特征取值", "") or "")
            label = str(row.get("特征（中英）", ""))
            if value:
                label = f"{label}: {value}"
            top_features.append(f"{label}（重要性 {float(row.get('重要性', 0)):.4f}）")
    top_feature_text = "；".join(top_features) if top_features else "无可用特征重要性结果"

    tn = int(confusion.iloc[0, 0]) if confusion.shape == (2, 2) else 0
    fp = int(confusion.iloc[0, 1]) if confusion.shape == (2, 2) else 0
    fn = int(confusion.iloc[1, 0]) if confusion.shape == (2, 2) else 0
    tp = int(confusion.iloc[1, 1]) if confusion.shape == (2, 2) else 0

    return f"""
本次机器学习分析以 `{target_label}` 作为二分类目标变量，使用当前左侧筛选条件下抽样得到的 VAERS 报告作为建模数据。最终纳入 {total:,} 条报告，其中阳性样本 {positive:,} 条、阴性样本 {negative:,} 条，阳性比例为 {positive_rate:.2%}。数据按分层抽样拆分训练集和测试集，测试集比例为 {test_size:.0%}，以减少类别比例变化对评估结果的影响。

统计/建模方法为 Random Forest 分类模型。连续变量先用中位数填补缺失值，分类变量先用众数填补缺失值，再进行 one-hot 编码；模型参数为 `n_estimators={n_estimators}`、`max_depth={depth_label}`、`min_samples_leaf={min_samples_leaf}`、`class_weight={class_weight_mode}`。本模型用于探索报告特征与目标结局/目标 PT 的关联模式，不应解释为因果关系或真实发生风险。

测试集表现：ROC-AUC 为 {float(metrics.get("ROC-AUC", 0)):.4f}，PR-AUC 为 {float(metrics.get("PR-AUC", 0)):.4f}，F1 为 {float(metrics.get("F1", 0)):.4f}，灵敏度/召回率为 {float(metrics.get("Sensitivity/Recall", 0)):.4f}，特异度为 {float(metrics.get("Specificity", 0)):.4f}，精确率为 {float(metrics.get("Precision", 0)):.4f}。混淆矩阵显示：真阴性 {tn:,}、假阳性 {fp:,}、假阴性 {fn:,}、真阳性 {tp:,}。

按 Random Forest 的 impurity-based feature importance 排序，当前贡献最高的前 5 个特征为：{top_feature_text}。该排序反映模型分裂节点时对分类纯度改善的相对贡献，受类别编码、变量取值数量和样本分布影响，建议与数据挖掘页的 ROR/PRR/EBGM 结果及原始频数一起解释。
""".strip()


def sort_age_groups(df: pd.DataFrame, column: str) -> pd.DataFrame:
    if df.empty or column not in df.columns:
        return df
    order = {"<18": 1, "18-29": 2, "30-44": 3, "45-64": 4, "65+": 5, "Unknown": 6}
    out = df.copy()
    out["_age_order"] = out[column].map(order).fillna(99)
    out = out.sort_values(["_age_order", column]).drop(columns=["_age_order"])
    return out


def enrich_pt_columns(df: pd.DataFrame, symptom_col: str = "SYMPTOM") -> pd.DataFrame:
    if df.empty or symptom_col not in df.columns:
        return df
    if "PT_LABEL" in df.columns:
        return df
    pts = sorted({str(value) for value in df[symptom_col].dropna().unique() if str(value).strip()})
    if not pts:
        return df
    placeholders, values = sql_list(pts)
    try:
        mapping = query_df(
            f"""
            SELECT PT_EN, PT_ZH, SOC_ZH, SOC_EN
            FROM meddra_pt_map
            WHERE PT_EN IN ({placeholders})
            """,
            tuple(values),
        )
    except Exception:
        df["PT_ZH"] = ""
        df["SOC_ZH"] = ""
        df["SOC_EN"] = ""
        df["PT_LABEL"] = df[symptom_col].astype(str)
        return df
    if mapping.empty:
        df["PT_ZH"] = ""
        df["SOC_ZH"] = ""
        df["SOC_EN"] = ""
    else:
        df = df.merge(mapping, how="left", left_on=symptom_col, right_on="PT_EN")
        if "PT_EN" in df.columns:
            df = df.drop(columns=["PT_EN"])
    df["PT_ZH"] = df["PT_ZH"].fillna("")
    df["SOC_ZH"] = df["SOC_ZH"].fillna("")
    df["SOC_EN"] = df["SOC_EN"].fillna("")
    df["PT_LABEL"] = df.apply(
        lambda row: f"{row['PT_ZH']} / {row[symptom_col]}" if row["PT_ZH"] else str(row[symptom_col]),
        axis=1,
    )
    return df


def vaccine_where(
    vax_types: list[str],
    vax_names: list[str],
    manus: list[str],
    vax_name_text: str,
    manu_text: str,
) -> tuple[str, list[str]]:
    clauses = []
    params: list[str] = []
    if vax_types:
        placeholders, values = sql_list(vax_types)
        clauses.append(f"v.VAX_TYPE IN ({placeholders})")
        params.extend(values)
    if vax_names:
        placeholders, values = sql_list(vax_names)
        clauses.append(f"v.VAX_NAME IN ({placeholders})")
        params.extend(values)
    if manus:
        placeholders, values = sql_list(manus)
        clauses.append(f"v.VAX_MANU IN ({placeholders})")
        params.extend(values)
    if vax_name_text:
        clauses.append("v.VAX_NAME ILIKE ?")
        params.append(f"%{vax_name_text}%")
    if manu_text:
        clauses.append("v.VAX_MANU ILIKE ?")
        params.append(f"%{manu_text}%")
    return (" AND ".join(clauses) if clauses else "1=1"), params


def data_filters(
    source_group: str,
    year_range: tuple[int, int],
    sex_values: list[str],
    age_range: tuple[int, int],
    serious_only: bool,
) -> tuple[str, list]:
    clauses = []
    params: list = []
    if source_group != "All":
        clauses.append("d.SOURCE_GROUP = ?")
        params.append(source_group)
    if source_group == "NonDomestic":
        pass
    elif source_group == "All":
        clauses.append("(d.SOURCE_YEAR_NUM BETWEEN ? AND ? OR d.SOURCE_YEAR = 'NonDomestic')")
        params.extend([year_range[0], year_range[1]])
    else:
        clauses.append("d.SOURCE_YEAR_NUM BETWEEN ? AND ?")
        params.extend([year_range[0], year_range[1]])
    if sex_values:
        placeholders, values = sql_list(sex_values)
        clauses.append(f"d.SEX IN ({placeholders})")
        params.extend(values)
    clauses.append("(d.AGE_YRS_NUM IS NULL OR d.AGE_YRS_NUM BETWEEN ? AND ?)")
    params.extend([age_range[0], age_range[1]])
    if serious_only:
        clauses.append("d.SERIOUS = 'Y'")
    return " AND ".join(clauses), params


def background_vaccine_filter(
    mode: str,
    selected_types: list[str],
    custom_types: list[str],
) -> tuple[str, list[str]]:
    if mode == "所选疫苗类型内对照" and selected_types:
        placeholders, values = sql_list(selected_types)
        return f"EXISTS (SELECT 1 FROM vax_report bv WHERE bv.VAERS_ID = d.VAERS_ID AND bv.VAX_TYPE IN ({placeholders}))", values
    if mode == "自定义背景疫苗类型" and custom_types:
        placeholders, values = sql_list(custom_types)
        return f"EXISTS (SELECT 1 FROM vax_report bv WHERE bv.VAERS_ID = d.VAERS_ID AND bv.VAX_TYPE IN ({placeholders}))", values
    return "1=1", []


@st.cache_data(show_spinner=False)
def build_ml_dataset(
    task_type: str,
    target_pt: str,
    vaccine_clause: str,
    vaccine_params: tuple,
    data_clause: str,
    data_params: tuple,
    max_rows: int,
    random_seed: int,
) -> pd.DataFrame:
    selected_ids_sql_local = f"""
    SELECT DISTINCT d.VAERS_ID
    FROM (
        SELECT DISTINCT v.VAERS_ID
        FROM vax_report v
        WHERE {vaccine_clause}
    ) target
    JOIN vaers_data d ON d.VAERS_ID = target.VAERS_ID
    WHERE {data_clause}
    """
    target_expr = "CASE WHEN d.SERIOUS = 'Y' THEN 1 ELSE 0 END"
    target_join = ""
    target_params: tuple = ()
    if task_type == "指定 MedDRA PT 预测":
        target_expr = "CASE WHEN pt.VAERS_ID IS NOT NULL THEN 1 ELSE 0 END"
        target_join = "LEFT JOIN (SELECT DISTINCT VAERS_ID FROM symptoms_report WHERE SYMPTOM = ?) pt ON pt.VAERS_ID = d.VAERS_ID"
        target_params = (target_pt,)

    sql = f"""
    WITH selected AS (
        {selected_ids_sql_local}
    ),
    features AS (
        SELECT
            d.VAERS_ID,
            d.AGE_YRS_NUM,
            CASE
                WHEN d.AGE_YRS_NUM < 18 THEN '<18'
                WHEN d.AGE_YRS_NUM < 30 THEN '18-29'
                WHEN d.AGE_YRS_NUM < 45 THEN '30-44'
                WHEN d.AGE_YRS_NUM < 65 THEN '45-64'
                WHEN d.AGE_YRS_NUM >= 65 THEN '65+'
                ELSE 'Unknown'
            END AS AGE_GROUP,
            COALESCE(NULLIF(d.SEX, ''), 'Unknown') AS SEX,
            COALESCE(NULLIF(d.SOURCE_GROUP, ''), 'Unknown') AS SOURCE_GROUP,
            COALESCE(d.SOURCE_YEAR, 'Unknown') AS SOURCE_YEAR,
            COALESCE(NULLIF(d.STATE, ''), 'Unknown') AS STATE,
            d.NUMDAYS_NUM,
            COALESCE(NULLIF(v.VAX_TYPE, ''), 'Unknown') AS VAX_TYPE,
            COALESCE(NULLIF(v.VAX_NAME, ''), 'Unknown') AS VAX_NAME,
            COALESCE(NULLIF(v.VAX_MANU, ''), 'Unknown') AS VAX_MANU,
            COALESCE(NULLIF(v.VAX_DOSE_SERIES, ''), 'Unknown') AS VAX_DOSE_SERIES,
            {target_expr} AS TARGET
        FROM selected s
        JOIN vaers_data d ON d.VAERS_ID = s.VAERS_ID
        LEFT JOIN (
            SELECT
                VAERS_ID,
                any_value(VAX_TYPE) AS VAX_TYPE,
                any_value(VAX_NAME) AS VAX_NAME,
                any_value(VAX_MANU) AS VAX_MANU,
                any_value(VAX_DOSE_SERIES) AS VAX_DOSE_SERIES
            FROM vaers_vax
            GROUP BY VAERS_ID
        ) v ON v.VAERS_ID = d.VAERS_ID
        {target_join}
    )
    SELECT *
    FROM features
    ORDER BY hash(VAERS_ID, ?)
    LIMIT ?
    """
    params = tuple(vaccine_params) + tuple(data_params) + target_params + (random_seed, max_rows)
    return query_df(sql, params)


@st.cache_data(show_spinner=True)
def train_random_forest_model(
    df: pd.DataFrame,
    test_size: float,
    random_seed: int,
    class_weight_mode: str,
    n_estimators: int,
    max_depth: int | None,
    min_samples_leaf: int,
) -> dict:
    if df.empty or df["TARGET"].nunique() < 2:
        return {"error": "训练数据为空或目标变量只有一个类别。"}

    feature_cols = [
        "AGE_YRS_NUM",
        "AGE_GROUP",
        "SEX",
        "SOURCE_GROUP",
        "SOURCE_YEAR",
        "STATE",
        "NUMDAYS_NUM",
        "VAX_TYPE",
        "VAX_NAME",
        "VAX_MANU",
        "VAX_DOSE_SERIES",
    ]
    X = df[feature_cols].copy()
    y = df["TARGET"].astype(int)
    if y.value_counts().min() < 2:
        return {"error": "阳性或阴性样本少于 2 条，无法分层拆分训练/测试集。"}

    X_train, X_test, y_train, y_test = train_test_split(
        X,
        y,
        test_size=test_size,
        random_state=random_seed,
        stratify=y,
    )
    numeric_features = ["AGE_YRS_NUM", "NUMDAYS_NUM"]
    categorical_features = [col for col in feature_cols if col not in numeric_features]
    preprocessor = ColumnTransformer(
        transformers=[
            ("num", Pipeline([("imputer", SimpleImputer(strategy="median"))]), numeric_features),
            (
                "cat",
                Pipeline(
                    [
                        ("imputer", SimpleImputer(strategy="most_frequent")),
                        ("onehot", OneHotEncoder(handle_unknown="ignore", max_categories=50)),
                    ]
                ),
                categorical_features,
            ),
        ]
    )
    class_weight = "balanced" if class_weight_mode == "balanced" else None
    classifier = RandomForestClassifier(
        n_estimators=n_estimators,
        max_depth=max_depth,
        min_samples_leaf=min_samples_leaf,
        class_weight=class_weight,
        random_state=random_seed,
        n_jobs=-1,
    )
    model = Pipeline([("preprocessor", preprocessor), ("classifier", classifier)])
    model.fit(X_train, y_train)
    y_pred = model.predict(X_test)
    y_score = model.predict_proba(X_test)[:, 1]

    tn, fp, fn, tp = confusion_matrix(y_test, y_pred, labels=[0, 1]).ravel()
    specificity = tn / (tn + fp) if (tn + fp) else 0
    metrics = {
        "训练样本数": int(len(X_train)),
        "测试样本数": int(len(X_test)),
        "阳性样本数": int(y.sum()),
        "阴性样本数": int((1 - y).sum()),
        "ROC-AUC": float(roc_auc_score(y_test, y_score)),
        "PR-AUC": float(average_precision_score(y_test, y_score)),
        "Accuracy": float(accuracy_score(y_test, y_pred)),
        "Sensitivity/Recall": float(recall_score(y_test, y_pred, zero_division=0)),
        "Specificity": float(specificity),
        "Precision": float(precision_score(y_test, y_pred, zero_division=0)),
        "F1": float(f1_score(y_test, y_pred, zero_division=0)),
    }

    transformed_names = model.named_steps["preprocessor"].get_feature_names_out()
    importances = model.named_steps["classifier"].feature_importances_
    importance_df = pd.DataFrame({"feature": transformed_names, "importance": importances})
    importance_df["feature_group"] = importance_df["feature"].str.replace(r"^(num|cat)__", "", regex=True).str.split("_").str[0]
    importance_df = importance_df.sort_values("importance", ascending=False).head(50)
    confusion_df = pd.DataFrame(
        [[tn, fp], [fn, tp]],
        index=["实际阴性", "实际阳性"],
        columns=["预测阴性", "预测阳性"],
    )
    return {
        "metrics": metrics,
        "confusion": confusion_df,
        "importance": importance_df,
    }


if not DB_PATH.exists():
    st.error(f"未找到数据库：{DB_PATH}")
    st.stop()


st.title("VAERS 疫苗不良事件检索与描述性统计 - Prototype")
st.caption("当前版本为药物警戒与疫苗安全监测可视化原型，用于验证数据结构、分析路径和行业需求；并非完整版，仍有较大优化和扩展空间。")

vax_type_map = load_vaccine_type_map()
vax_type_labels = dict(zip(vax_type_map["VAX_TYPE"], vax_type_map["VAX_DESCRIPTION_ZH"]))
years = query_df(
    """
    SELECT MIN(SOURCE_YEAR_NUM) AS min_year, MAX(SOURCE_YEAR_NUM) AS max_year
    FROM vaers_data
    WHERE SOURCE_YEAR_NUM IS NOT NULL
    """
)
min_year = int(years.loc[0, "min_year"])
max_year = int(years.loc[0, "max_year"])

with st.sidebar:
    st.header("筛选条件")
    vax_types = query_df(
        """
        SELECT DISTINCT VAX_TYPE
        FROM vax_report
        WHERE NULLIF(TRIM(VAX_TYPE), '') IS NOT NULL
        ORDER BY VAX_TYPE
        """
    )["VAX_TYPE"].tolist()
    vax_types_selected = st.multiselect(
        "疫苗类型（可多选）",
        vax_types,
        default=[],
        format_func=lambda code: vaccine_type_label(code, vax_type_labels),
    )
    if vax_types_selected:
        selected_desc = vax_type_map.loc[
            vax_type_map["VAX_TYPE"].isin(vax_types_selected),
            ["VAX_TYPE", "VAX_DESCRIPTION_EN"],
        ]
        if not selected_desc.empty:
            st.caption(
                "；".join(
                    f"{row.VAX_TYPE}: {row.VAX_DESCRIPTION_EN}"
                    for row in selected_desc.itertuples(index=False)
                )
            )

    option_clause = "1=1"
    option_params: list[str] = []
    if vax_types_selected:
        placeholders, values = sql_list(vax_types_selected)
        option_clause = f"VAX_TYPE IN ({placeholders})"
        option_params.extend(values)

    vax_name_options = query_df(
        f"""
        SELECT VAX_NAME, COUNT(DISTINCT VAERS_ID) AS reports
        FROM vax_report
        WHERE {option_clause}
          AND NULLIF(TRIM(VAX_NAME), '') IS NOT NULL
        GROUP BY VAX_NAME
        ORDER BY reports DESC
        LIMIT 300
        """,
        tuple(option_params),
    )["VAX_NAME"].tolist()
    vax_names_selected = st.multiselect("疫苗名称（可多选，显示前 300 个常见项）", vax_name_options)
    vax_name_text = st.text_input("疫苗名称文本包含（辅助搜索）")

    manu_options = query_df(
        f"""
        SELECT VAX_MANU, COUNT(DISTINCT VAERS_ID) AS reports
        FROM vax_report
        WHERE {option_clause}
          AND NULLIF(TRIM(VAX_MANU), '') IS NOT NULL
        GROUP BY VAX_MANU
        ORDER BY reports DESC
        LIMIT 300
        """,
        tuple(option_params),
    )["VAX_MANU"].tolist()
    manus_selected = st.multiselect("生产厂家（可多选，显示前 300 个常见项）", manu_options)
    manu_text = st.text_input("生产厂家文本包含（辅助搜索）")
    source_group = st.selectbox(
        "数据来源",
        ["All", "Domestic", "NonDomestic"],
        format_func=source_group_label,
    )
    year_range = st.slider("年份", min_year, max_year, (min_year, max_year))
    sex_values = st.multiselect("性别", ["F", "M", "U"], default=[], format_func=sex_label)
    age_range = st.slider("年龄", 0, 120, (0, 120))
    serious_only = st.checkbox("仅严重报告")

vax_clause, vax_params = vaccine_where(
    vax_types_selected,
    vax_names_selected,
    manus_selected,
    vax_name_text.strip(),
    manu_text.strip(),
)
data_clause, data_params = data_filters(source_group, year_range, sex_values, age_range, serious_only)
base_params = tuple(vax_params + data_params)

base_join = f"""
FROM (
    SELECT DISTINCT v.VAERS_ID
    FROM vax_report v
    WHERE {vax_clause}
) target
JOIN vaers_data d ON d.VAERS_ID = target.VAERS_ID
WHERE {data_clause}
"""
selected_ids_sql = "SELECT DISTINCT d.VAERS_ID " + base_join
can_use_type_aggregate = (
    len(vax_types_selected) == 1
    and not vax_names_selected
    and not manus_selected
    and not vax_name_text.strip()
    and not manu_text.strip()
    and source_group == "All"
    and year_range == (min_year, max_year)
    and not sex_values
    and age_range == (0, 120)
    and not serious_only
)

tab_overview, tab_reactions, tab_population, tab_records, tab_mining, tab_ml, tab_author = st.tabs(
    ["数据概览", "MedDRA PT", "人群分布", "报告明细", "数据挖掘", "机器学习", "作者信息"]
)

with tab_author:
    st.subheader("作者信息与原型共创")
    st.markdown(
        """
**张潇远 “Reginald” - 北京科兴生物制品有限公司**  
公共卫生与生物统计方向研究者，具备公共卫生、认知科学、心理学和数据科学交叉背景。当前原型面向药物警戒（Pharmacovigilance, PV）与疫苗安全监测场景，希望把 VAERS 的自发报告、疫苗暴露相关信息、MedDRA PT、不良事件人群分布、信号检测和机器学习探索整合到一个可交互的可视化界面中，用于快速理解数据结构、提出安全性问题，并形成可复核的初筛分析路径。

**相关背景**

- 公共卫生与生物统计训练，熟悉统计建模、回归分析、纵向数据分析和机器学习。
- 熟悉 Python、R、SAS、SPSS、Excel 等数据处理与分析工具。
- 有数据清洗、质量控制、研究数据管理、可视化和临床/行为研究项目经验。
- 具备临床研究、公共卫生研究、NLP 医学案例处理和研究运营相关经历。

**这个 VAERS 原型目前希望解决的问题**

- 支持药物警戒人员按疫苗类型、疫苗名称、厂家、年份、性别、年龄、地区等条件快速检索 VAERS 报告。
- 将 VAERSDATA、VAERSVAX、VAERSSYMPTOMS 三类数据合并到可查询分析路径中，并保留可复核的报告级统计。
- 用中英双语 MedDRA PT 展示不良反应，减少术语理解成本。
- 提供人群分布、地域分布、趋势分析、信号检测和 Random Forest 探索模型，帮助用户从描述性统计进入药物警戒假设生成。
- 将自发报告数据库常见的 PV 工作流显性化：检索病例、识别高频 PT、查看严重结局、比较目标疫苗与背景报告、观察亚组差异、输出可审阅表格。
- 强调 VAERS 数据的解释边界：该系统适合安全信号初筛、模式探索和需求访谈，不直接估计真实发生率，也不单独证明因果关系。
"""
    )

    st.markdown("---")
    c1, c2 = st.columns(2)
    with c1:
        st.markdown(
            """
**希望获取的行业反馈**

- 药物警戒或疫苗安全团队在信号检测、个案审阅和定期安全性评估中最常用的筛选条件是什么？
- 对于 VAERS 这类自发报告数据，哪些图表最有助于初筛风险？
- 信号检测结果中，ROR、PRR、EBGM/MGPS 风格指标应该如何排序和解释更符合实际工作流？
- 是否需要加入 case series review、个案叙述文本检索、严重结局路径、批号聚类分析或重复报告识别？
- 机器学习页更适合预测严重结局、特定 PT，还是用于变量重要性探索？
- 是否需要支持 PV 报告常见输出：信号评估摘要、病例列表、亚组分层表、监管问询准备材料或内部安全性评审附件？
"""
        )
    with c2:
        st.markdown(
            """
**希望用户补充的信息**

- 目标使用者：监管机构、药企 PV、安全性科学、医学事务、临床研究、学术研究，还是教学场景？
- 重点疫苗范围：例如水痘、COVID-19、HPV、流感、带状疱疹等。
- 重点不良事件范围：是否有指定 SOC/PT 或医学主题。
- PV 工作流重点：更关注信号检测、个案审阅、风险沟通、PSUR/PBRER 类汇总支持，还是监管问询响应？
- 希望导出的结果格式：表格、PDF 报告、PowerPoint、可复现代码，或数据库查询语句。
- 是否需要和 FAERS、文献、说明书、真实世界数据库、暴露量数据或 MedDRA 层级结构进一步联动。
"""
        )

    st.markdown(
        """
**联系方式与项目链接**

- Email: `reggiezhang9719@gmail.com`
- GitHub: [github.com/Unravelreggie](https://github.com/Unravelreggie)
- LinkedIn: [xiaoyuan-zhang](https://www.linkedin.com/in/xiaoyuan-zhang-4a4999352)

> 说明：本工具是面向药物警戒和疫苗安全监测的 VAERS 数据探索原型，不用于直接判定因果关系或真实发生率。所有信号和模型结果都应结合医学判断、报告质量、重复报告可能性、背景发生率、暴露量和进一步验证研究解释。
"""
    )

with tab_overview:
    c1, c2, c3, c4 = st.columns(4)
    reports_sql = "SELECT COUNT(*) FROM (" + selected_ids_sql + ") ids"
    vax_rows_sql = (
        "SELECT COUNT(*) FROM vaers_vax v "
        "JOIN (" + selected_ids_sql + ") ids ON ids.VAERS_ID = v.VAERS_ID"
    )
    symptom_terms_sql = (
        "SELECT COUNT(*) FROM symptoms_report s "
        "JOIN (" + selected_ids_sql + ") ids ON ids.VAERS_ID = s.VAERS_ID"
    )
    serious_sql = "SELECT COUNT(DISTINCT d.VAERS_ID) " + base_join + " AND d.SERIOUS = 'Y'"

    c1.metric("报告数", f"{metric_count(reports_sql, base_params):,}")
    c2.metric(
        "疫苗记录数",
        f"{metric_count(vax_rows_sql, base_params):,}",
    )
    c3.metric(
        "症状术语数",
        f"{metric_count(symptom_terms_sql, base_params):,}",
    )
    c4.metric(
        "严重报告数",
        f"{metric_count(serious_sql, base_params):,}",
    )

    by_year = query_df(
        "SELECT d.SOURCE_YEAR_NUM AS year, COUNT(DISTINCT d.VAERS_ID) AS reports "
        + base_join
        + " GROUP BY year ORDER BY year",
        base_params,
    )
    if not by_year.empty:
        st.plotly_chart(
            px.line(
                by_year,
                x="year",
                y="reports",
                markers=True,
                labels={"year": "年份", "reports": "报告数"},
            ),
            use_container_width=True,
        )

    cols = st.columns(2)
    top_vax = query_df(
        """
        SELECT v.VAX_NAME, COUNT(DISTINCT v.VAERS_ID) AS reports
        FROM vaers_vax v
        JOIN ("""
        + selected_ids_sql
        + """) ids ON ids.VAERS_ID = v.VAERS_ID
        GROUP BY v.VAX_NAME
        ORDER BY reports DESC
        LIMIT 20
        """,
        base_params,
    )
    cols[0].subheader("常见疫苗名称")
    cols[0].dataframe(
        top_vax.rename(columns={"VAX_NAME": "疫苗名称", "reports": "报告数"}),
        use_container_width=True,
        hide_index=True,
    )

    top_manu = query_df(
        """
        SELECT v.VAX_MANU, COUNT(DISTINCT v.VAERS_ID) AS reports
        FROM vaers_vax v
        JOIN ("""
        + selected_ids_sql
        + """) ids ON ids.VAERS_ID = v.VAERS_ID
        GROUP BY v.VAX_MANU
        ORDER BY reports DESC
        LIMIT 20
        """,
        base_params,
    )
    cols[1].subheader("常见生产厂家")
    cols[1].dataframe(
        top_manu.rename(columns={"VAX_MANU": "生产厂家", "reports": "报告数"}),
        use_container_width=True,
        hide_index=True,
    )

with tab_reactions:
    st.caption("VAERS 症状字段为 MedDRA Preferred Term，即 PT。本页按 DISTINCT VAERS_ID + PT 统计，同一报告内同一 PT 只计一次。")
    top_n = st.slider("显示前 N 个 MedDRA PT", 10, 100, 50, 10)
    reactions = query_df(
        (
            """
            SELECT SYMPTOM, reports
            FROM vax_type_symptom_counts
            WHERE VAX_TYPE = ?
            ORDER BY reports DESC
            LIMIT ?
            """
            if can_use_type_aggregate
            else """
            SELECT s.SYMPTOM, COUNT(DISTINCT s.VAERS_ID) AS reports
            FROM symptoms_report s
            JOIN ("""
            + selected_ids_sql
            + """) ids ON ids.VAERS_ID = s.VAERS_ID
            GROUP BY s.SYMPTOM
            ORDER BY reports DESC
            LIMIT ?
            """
        ),
        (vax_types_selected[0], top_n) if can_use_type_aggregate else base_params + (top_n,),
    )
    reactions = enrich_pt_columns(reactions)
    if "SOC_ZH" in reactions.columns and "SOC_EN" in reactions.columns:
        reactions["SOC_LABEL"] = reactions.apply(
            lambda row: f"{row['SOC_ZH']} / {row['SOC_EN']}" if row["SOC_ZH"] and row["SOC_EN"] else row.get("SOC_ZH", "") or row.get("SOC_EN", ""),
            axis=1,
        )
    reactions_display = reactions.rename(
        columns={
            "PT_LABEL": "MedDRA PT（中英）",
            "SYMPTOM": "MedDRA PT 英文",
            "PT_ZH": "MedDRA PT 中文",
            "SOC_LABEL": "SOC（中英）",
            "SOC_ZH": "SOC 中文",
            "SOC_EN": "SOC 英文",
            "reports": "报告数",
        }
    )
    reaction_cols = [
        col
        for col in [
            "MedDRA PT（中英）",
            "SOC（中英）",
            "报告数",
            "MedDRA PT 英文",
            "MedDRA PT 中文",
            "SOC 英文",
            "SOC 中文",
        ]
        if col in reactions_display.columns
    ]
    st.dataframe(reactions_display[reaction_cols], use_container_width=True, hide_index=True)
    if not reactions.empty:
        chart_reactions = reactions.head(30).sort_values("reports")
        st.plotly_chart(
            px.bar(
                chart_reactions,
                x="reports",
                y="PT_LABEL",
                orientation="h",
                labels={"reports": "报告数", "PT_LABEL": "MedDRA PT（中英）"},
            ),
            use_container_width=True,
        )

with tab_population:
    symptom_options = query_df(
        (
            """
            SELECT SYMPTOM, reports
            FROM vax_type_symptom_counts
            WHERE VAX_TYPE = ?
            ORDER BY reports DESC
            LIMIT 200
            """
            if can_use_type_aggregate
            else """
            SELECT s.SYMPTOM, COUNT(DISTINCT s.VAERS_ID) AS reports
            FROM symptoms_report s
            JOIN ("""
            + selected_ids_sql
            + """) ids ON ids.VAERS_ID = s.VAERS_ID
            GROUP BY s.SYMPTOM
            ORDER BY reports DESC
            LIMIT 200
            """
        ),
        (vax_types_selected[0],) if can_use_type_aggregate else base_params,
    )
    symptom_options_display = enrich_pt_columns(symptom_options)
    symptom_label_map = dict(
        zip(symptom_options_display["SYMPTOM"], symptom_options_display.get("PT_LABEL", symptom_options_display["SYMPTOM"]))
    )
    selected_symptom = st.selectbox(
        "选择 MedDRA PT",
        [""] + symptom_options["SYMPTOM"].tolist(),
        format_func=lambda value: "全部 PT" if not value else symptom_label_map.get(value, value),
    )
    symptom_clause = ""
    symptom_params: tuple = ()
    if selected_symptom:
        symptom_clause = " JOIN symptoms_report s ON s.VAERS_ID = d.VAERS_ID AND s.SYMPTOM = ?"
        symptom_params = (selected_symptom,)

    population_from = f"""
    FROM vaers_data d
    JOIN ({selected_ids_sql}) ids ON ids.VAERS_ID = d.VAERS_ID
    {symptom_clause}
    """
    params = base_params + symptom_params

    sex_dist = query_df(
        """
        SELECT COALESCE(NULLIF(d.SEX, ''), 'Unknown') AS sex, COUNT(DISTINCT d.VAERS_ID) AS reports
        """
        + population_from
        + " GROUP BY sex ORDER BY reports DESC",
        params,
    )
    sex_dist["sex"] = sex_dist["sex"].map(
        {"F": "女性", "M": "男性", "U": "未知", "Unknown": "未知/空白"}
    ).fillna(sex_dist["sex"])
    age_dist = query_df(
        """
        SELECT
            CASE
                WHEN d.AGE_YRS_NUM < 18 THEN '<18'
                WHEN d.AGE_YRS_NUM < 30 THEN '18-29'
                WHEN d.AGE_YRS_NUM < 45 THEN '30-44'
                WHEN d.AGE_YRS_NUM < 65 THEN '45-64'
                WHEN d.AGE_YRS_NUM >= 65 THEN '65+'
                ELSE 'Unknown'
            END AS age_group,
            COUNT(DISTINCT d.VAERS_ID) AS reports
        """
        + population_from
        + """
        GROUP BY age_group
        ORDER BY CASE age_group
            WHEN '<18' THEN 1 WHEN '18-29' THEN 2 WHEN '30-44' THEN 3
            WHEN '45-64' THEN 4 WHEN '65+' THEN 5 ELSE 6 END
        """,
        params,
    )
    age_dist = sort_age_groups(age_dist, "age_group")
    age_sex_dist = query_df(
        """
        SELECT
            CASE
                WHEN d.AGE_YRS_NUM < 18 THEN '<18'
                WHEN d.AGE_YRS_NUM < 30 THEN '18-29'
                WHEN d.AGE_YRS_NUM < 45 THEN '30-44'
                WHEN d.AGE_YRS_NUM < 65 THEN '45-64'
                WHEN d.AGE_YRS_NUM >= 65 THEN '65+'
                ELSE 'Unknown'
            END AS age_group,
            CASE
                WHEN d.SEX = 'M' THEN '男性'
                WHEN d.SEX = 'F' THEN '女性'
                ELSE '未知'
            END AS sex_group,
            COUNT(DISTINCT d.VAERS_ID) AS reports
        """
        + population_from
        + """
        GROUP BY age_group, sex_group
        """,
        params,
    )
    if not age_sex_dist.empty:
        age_sex_dist = sort_age_groups(age_sex_dist, "age_group")
        age_totals = age_sex_dist.groupby("age_group", as_index=False)["reports"].sum().rename(columns={"reports": "age_total"})
        age_sex_dist = age_sex_dist.merge(age_totals, on="age_group", how="left")
        age_sex_dist["比例"] = age_sex_dist["reports"] / age_sex_dist["age_total"].replace(0, pd.NA)
        age_sex_dist["标签"] = age_sex_dist.apply(
            lambda row: f"{row['reports']:,} ({row['比例']:.1%})" if pd.notna(row["比例"]) else f"{row['reports']:,}",
            axis=1,
        )
        sex_order = {"未知": 1, "女性": 2, "男性": 3}
        age_sex_dist["_sex_order"] = age_sex_dist["sex_group"].map(sex_order).fillna(99)
        age_sex_dist = age_sex_dist.sort_values(["age_group", "_sex_order"]).drop(columns=["_sex_order"])
    outcome_counts = query_df(
        """
        SELECT
            COUNT(DISTINCT d.VAERS_ID) AS total_reports,
            COUNT(DISTINCT d.VAERS_ID) FILTER (WHERE d.DIED = 'Y') AS died,
            COUNT(DISTINCT d.VAERS_ID) FILTER (WHERE d.HOSPITAL = 'Y') AS hospitalized,
            COUNT(DISTINCT d.VAERS_ID) FILTER (WHERE d.L_THREAT = 'Y') AS life_threatening,
            COUNT(DISTINCT d.VAERS_ID) FILTER (WHERE d.DISABLE = 'Y') AS disabled
        """
        + population_from,
        params,
    )
    if outcome_counts.empty:
        total_population_reports = 0
        outcomes = pd.DataFrame(columns=["outcome", "reports"])
    else:
        total_population_reports = int(outcome_counts.loc[0, "total_reports"] or 0)
        outcomes = pd.DataFrame(
            [
                {"outcome": "死亡", "reports": int(outcome_counts.loc[0, "died"] or 0)},
                {"outcome": "住院", "reports": int(outcome_counts.loc[0, "hospitalized"] or 0)},
                {"outcome": "危及生命", "reports": int(outcome_counts.loc[0, "life_threatening"] or 0)},
                {"outcome": "残疾", "reports": int(outcome_counts.loc[0, "disabled"] or 0)},
            ]
        )

    year_dist = query_df(
        """
        SELECT d.SOURCE_YEAR_NUM AS year, COUNT(DISTINCT d.VAERS_ID) AS reports
        """
        + population_from
        + """
        WHERE d.SOURCE_YEAR_NUM IS NOT NULL
        GROUP BY year
        ORDER BY year
        """,
        params,
    )
    state_dist = query_df(
        """
        SELECT
            CASE
                WHEN NULLIF(TRIM(d.STATE), '') IS NULL THEN
                    CASE WHEN d.SOURCE_GROUP = 'NonDomestic' THEN 'NonDomestic/境外' ELSE 'Unknown/未知' END
                ELSE d.STATE
            END AS region,
            COUNT(DISTINCT d.VAERS_ID) AS reports
        """
        + population_from
        + """
        GROUP BY region
        ORDER BY reports DESC
        """,
        params,
    )

    st.metric("当前人群报告数", f"{total_population_reports:,}")
    if total_population_reports == 0:
        st.info("当前筛选条件下没有可展示的人群分布数据。")
    else:
        c1, c2 = st.columns(2)
        if not sex_dist.empty:
            c1.subheader("性别分布")
            c1.plotly_chart(
                px.pie(
                    sex_dist,
                    names="sex",
                    values="reports",
                    hole=0.35,
                    labels={"sex": "性别", "reports": "报告数"},
                ),
                use_container_width=True,
            )
            c1.dataframe(
                sex_dist.rename(columns={"sex": "性别", "reports": "报告数"}),
                use_container_width=True,
                hide_index=True,
            )
        if not age_sex_dist.empty:
            c2.subheader("年龄组性别堆叠直方图")
            age_order = ["<18", "18-29", "30-44", "45-64", "65+", "Unknown"]
            sex_order = ["未知", "女性", "男性"]
            sex_colors = {"男性": "#2f6fbb", "女性": "#d85c8a", "未知": "#9aa0a6"}
            age_sex_fig = go.Figure()
            for sex_group in sex_order:
                subset = (
                    age_sex_dist[age_sex_dist["sex_group"] == sex_group]
                    .set_index("age_group")
                    .reindex(age_order)
                    .reset_index()
                )
                reports = subset["reports"].fillna(0)
                age_total = subset["age_total"].fillna(0)
                ratio = subset["比例"].fillna(0)
                age_sex_fig.add_trace(
                    go.Bar(
                        name=sex_group,
                        x=age_order,
                        y=reports,
                        marker_color=sex_colors[sex_group],
                        text=[f"{value:.1%}" if value > 0 else "" for value in ratio],
                        textposition="inside",
                        customdata=list(zip(age_total, ratio)),
                        hovertemplate=(
                            "年龄组=%{x}<br>"
                            "性别=" + sex_group + "<br>"
                            "报告数=%{y:,}<br>"
                            "年龄组总数=%{customdata[0]:,}<br>"
                            "组内比例=%{customdata[1]:.1%}<extra></extra>"
                        ),
                    )
                )
            totals_by_age = age_totals.set_index("age_group").reindex(age_order)["age_total"].fillna(0)
            max_total = float(totals_by_age.max() or 0)
            for age_group, total in totals_by_age.items():
                if total > 0:
                    age_sex_fig.add_annotation(
                        x=age_group,
                        y=total,
                        text=f"{int(total):,}",
                        showarrow=False,
                        yshift=10,
                        font={"size": 12, "color": "#333333"},
                    )
            age_sex_fig.update_layout(
                barmode="stack",
                xaxis_title="年龄组",
                yaxis_title="报告数",
                legend_title="性别",
                uniformtext_minsize=10,
                uniformtext_mode="hide",
                yaxis_range=[0, max_total * 1.12 if max_total else 1],
            )
            c2.plotly_chart(
                age_sex_fig,
                use_container_width=True,
            )
            age_sex_table = age_sex_dist.copy()
            age_sex_table["比例"] = age_sex_table["比例"].map(lambda value: f"{value:.1%}" if pd.notna(value) else "")
            c2.dataframe(
                age_sex_table.rename(
                    columns={
                        "age_group": "年龄组",
                        "sex_group": "性别",
                        "reports": "报告数",
                        "age_total": "年龄组总数",
                    }
                )[["年龄组", "性别", "报告数", "年龄组总数", "比例"]],
                use_container_width=True,
                hide_index=True,
            )

        c3, c4 = st.columns(2)
        if not year_dist.empty:
            c3.subheader("年份趋势")
            c3.plotly_chart(
                px.line(
                    year_dist,
                    x="year",
                    y="reports",
                    markers=True,
                    labels={"year": "年份", "reports": "报告数"},
                ),
                use_container_width=True,
            )
        c4.subheader("严重结局")
        c4.plotly_chart(
            px.bar(
                outcomes,
                x="outcome",
                y="reports",
                text="reports",
                labels={"outcome": "结局", "reports": "报告数"},
            ),
            use_container_width=True,
        )
        st.subheader("结局统计表")
        st.dataframe(
            outcomes.rename(columns={"outcome": "结局", "reports": "报告数"}),
            use_container_width=True,
            hide_index=True,
        )

        st.subheader("地域分布")
        state_map = state_dist[
            state_dist["region"].astype(str).str.fullmatch(r"[A-Z]{2}", na=False)
        ].copy()
        other_regions = state_dist[
            ~state_dist["region"].astype(str).str.fullmatch(r"[A-Z]{2}", na=False)
        ].copy()
        r1, r2 = st.columns([2, 1])
        if not state_map.empty:
            r1.plotly_chart(
                px.choropleth(
                    state_map,
                    locations="region",
                    locationmode="USA-states",
                    color="reports",
                    scope="usa",
                    color_continuous_scale="Blues",
                    labels={"region": "州", "reports": "报告数"},
                ),
                use_container_width=True,
            )
        top_regions = state_dist.head(25).sort_values("reports")
        r2.plotly_chart(
            px.bar(
                top_regions,
                x="reports",
                y="region",
                orientation="h",
                labels={"reports": "报告数", "region": "地域"},
            ),
            use_container_width=True,
        )
        if not other_regions.empty:
            st.caption("非美国/境外和缺失州信息不会进入美国州地图，已在下表中单独列出。")
        st.dataframe(
            state_dist.rename(columns={"region": "地域/州", "reports": "报告数"}),
            use_container_width=True,
            hide_index=True,
        )

with tab_records:
    limit = st.slider("预览行数", 20, 500, 100, 20)
    records = query_df(
        """
        SELECT
            d.VAERS_ID, d.RECVDATE, d.SOURCE_YEAR, d.SOURCE_GROUP, d.AGE_YRS, d.SEX,
            d.DIED, d.HOSPITAL, d.L_THREAT, d.DISABLE, d.RECOVD,
            d.VAX_DATE, d.ONSET_DATE, d.NUMDAYS, d.SYMPTOM_TEXT
        """
        + base_join
        + " ORDER BY d.VAERS_ID LIMIT ?",
        base_params + (limit,),
    )
    st.dataframe(
        records.rename(
            columns={
                "VAERS_ID": "VAERS 编号",
                "RECVDATE": "接收日期",
                "SOURCE_YEAR": "来源年份",
                "SOURCE_GROUP": "来源",
                "AGE_YRS": "年龄",
                "SEX": "性别",
                "DIED": "死亡",
                "HOSPITAL": "住院",
                "L_THREAT": "危及生命",
                "DISABLE": "残疾",
                "RECOVD": "恢复情况",
                "VAX_DATE": "接种日期",
                "ONSET_DATE": "发病日期",
                "NUMDAYS": "接种至发病天数",
                "SYMPTOM_TEXT": "原始症状文本",
            }
        ),
        use_container_width=True,
        hide_index=True,
    )

with tab_mining:
    st.subheader("不成比例报告信号检测")
    st.caption(
        "该页用于 VAERS 报告比例信号探索，不代表真实发生率或因果关系。"
        "EBGM 为 MGPS 思路下的单 Gamma 经验贝叶斯收缩近似。"
    )
    st.info(
        "统计单位：不良反应使用 MedDRA PT。所有 PT 计数均来自 symptoms_report，"
        "即 DISTINCT VAERS_ID + PT；同一 VAERS 报告内重复出现的同一 PT 不会重复计数。"
        "当前 VAERS CSV 不包含 SOC 层级，如需 SOC 需外接 MedDRA 层级字典。"
    )

    has_target_vaccine = bool(
        vax_types_selected
        or vax_names_selected
        or manus_selected
        or vax_name_text.strip()
        or manu_text.strip()
    )
    if not has_target_vaccine:
        st.info("请先在左侧选择一个疫苗类型，或输入疫苗名称/生产厂家关键词。")
        st.stop()

    m1, m2, m3 = st.columns(3)
    min_a = m1.number_input("最小 a 值", min_value=1, max_value=100, value=3, step=1)
    mining_top_n = m2.slider("Top N 信号", 20, 300, 100, 20)
    sort_metric = m3.selectbox("排序指标", ["EB05", "ROR", "PRR", "Chi-square", "a"])
    background_mode = st.selectbox(
        "对照背景",
        ["全部 VAERS 背景", "所选疫苗类型内对照", "自定义背景疫苗类型"],
    )
    custom_background_types: list[str] = []
    if background_mode == "自定义背景疫苗类型":
        custom_background_types = st.multiselect(
            "自定义背景疫苗类型",
            vax_types,
            default=[],
            format_func=lambda code: vaccine_type_label(code, vax_type_labels),
        )
    if background_mode == "所选疫苗类型内对照" and not vax_types_selected:
        st.warning("使用类型内对照时，请先在左侧选择至少一个疫苗类型。")
        st.stop()
    if background_mode == "自定义背景疫苗类型" and not custom_background_types:
        st.warning("请至少选择一个自定义背景疫苗类型。")
        st.stop()

    background_clause, background_params = background_vaccine_filter(
        background_mode,
        vax_types_selected,
        custom_background_types,
    )

    universe_ids_sql = (
        "SELECT DISTINCT d.VAERS_ID FROM vaers_data d WHERE "
        + data_clause
        + " AND "
        + background_clause
    )
    mining_sql = f"""
    WITH
    universe AS (
        {universe_ids_sql}
    ),
    target AS (
        {selected_ids_sql}
    ),
    totals AS (
        SELECT
            (SELECT COUNT(*) FROM universe) AS all_total,
            (SELECT COUNT(*) FROM target) AS target_total
    ),
    symptom_totals AS (
        SELECT s.SYMPTOM, COUNT(DISTINCT s.VAERS_ID) AS symptom_total
        FROM symptoms_report s
        JOIN universe u ON u.VAERS_ID = s.VAERS_ID
        GROUP BY s.SYMPTOM
    ),
    target_symptoms AS (
        SELECT s.SYMPTOM, COUNT(DISTINCT s.VAERS_ID) AS a
        FROM symptoms_report s
        JOIN target t ON t.VAERS_ID = s.VAERS_ID
        GROUP BY s.SYMPTOM
    )
    SELECT
        ts.SYMPTOM,
        ts.a,
        totals.target_total - ts.a AS b,
        st.symptom_total - ts.a AS c,
        totals.all_total - totals.target_total - (st.symptom_total - ts.a) AS d,
        totals.target_total,
        totals.all_total - totals.target_total AS background_total,
        totals.all_total
    FROM target_symptoms ts
    JOIN symptom_totals st ON st.SYMPTOM = ts.SYMPTOM
    CROSS JOIN totals
    WHERE ts.a >= ?
      AND totals.target_total > ts.a
      AND st.symptom_total >= ts.a
      AND totals.all_total > totals.target_total
    """
    mining_params = tuple(data_params) + tuple(background_params) + base_params + (min_a,)

    signals_raw = query_df(mining_sql, mining_params)
    signals = add_signal_statistics(signals_raw)
    if signals.empty:
        st.info("当前筛选条件下没有达到最小 a 值的信号。")
        st.stop()

    signals = signals.sort_values(sort_metric, ascending=False).head(mining_top_n)
    signals = enrich_pt_columns(signals)
    st.dataframe(format_signal_table(signals), use_container_width=True, hide_index=True)

    g1, g2 = st.columns(2)
    g1.subheader("Top ROR")
    g1.plotly_chart(
        px.bar(
            signals.sort_values("ROR", ascending=False).head(20).sort_values("ROR"),
            x="ROR",
            y="PT_LABEL",
            orientation="h",
            labels={"ROR": "ROR", "PT_LABEL": "MedDRA PT（中英）"},
        ),
        use_container_width=True,
    )
    g2.subheader("Top EBGM")
    g2.plotly_chart(
        px.bar(
            signals.sort_values("EBGM", ascending=False).head(20).sort_values("EBGM"),
            x="EBGM",
            y="PT_LABEL",
            orientation="h",
            labels={"EBGM": "EBGM", "PT_LABEL": "MedDRA PT（中英）"},
        ),
        use_container_width=True,
    )

    volcano = signals.copy()
    volcano["log2_ROR"] = volcano["ROR"].apply(lambda x: math.log(x, 2) if x > 0 else 0)
    volcano["signal_score"] = volcano["Chi-square"].clip(lower=0)
    st.subheader("信号散点图")
    st.plotly_chart(
        px.scatter(
            volcano,
            x="log2_ROR",
            y="signal_score",
            size="a",
            color="EBGM_signal",
            hover_name="PT_LABEL",
            labels={
                "log2_ROR": "log2(ROR)",
                "signal_score": "Chi-square",
                "a": "a",
                "EBGM_signal": "EBGM 信号",
            },
        ),
        use_container_width=True,
    )

    selected_mining_symptom = st.selectbox(
        "选择一个 MedDRA PT 信号做分层分析",
        signals["SYMPTOM"].tolist(),
        format_func=lambda value: dict(zip(signals["SYMPTOM"], signals["PT_LABEL"])).get(value, value),
    )

    def stratified_signal(group_expr: str, group_label: str, extra_join: str = "", extra_where: str = "") -> pd.DataFrame:
        sql = f"""
        WITH
        universe AS (
            SELECT DISTINCT d.VAERS_ID, {group_expr} AS group_value
            FROM vaers_data d
            {extra_join}
            WHERE {data_clause}
            AND {background_clause}
            {extra_where}
        ),
        target AS (
            SELECT DISTINCT d.VAERS_ID, u.group_value
            FROM ({selected_ids_sql}) ids
            JOIN vaers_data d ON d.VAERS_ID = ids.VAERS_ID
            JOIN universe u ON u.VAERS_ID = d.VAERS_ID
        ),
        totals AS (
            SELECT
                u.group_value,
                COUNT(DISTINCT u.VAERS_ID) AS all_total,
                COUNT(DISTINCT t.VAERS_ID) AS target_total
            FROM universe u
            LEFT JOIN target t ON t.VAERS_ID = u.VAERS_ID AND t.group_value = u.group_value
            GROUP BY u.group_value
        ),
        symptom_totals AS (
            SELECT u.group_value, COUNT(DISTINCT s.VAERS_ID) AS symptom_total
            FROM universe u
            JOIN symptoms_report s ON s.VAERS_ID = u.VAERS_ID AND s.SYMPTOM = ?
            GROUP BY u.group_value
        ),
        target_symptoms AS (
            SELECT t.group_value, COUNT(DISTINCT s.VAERS_ID) AS a
            FROM target t
            JOIN symptoms_report s ON s.VAERS_ID = t.VAERS_ID AND s.SYMPTOM = ?
            GROUP BY t.group_value
        )
        SELECT
            CAST(totals.group_value AS VARCHAR) AS "{group_label}",
            COALESCE(ts.a, 0) AS a,
            totals.target_total - COALESCE(ts.a, 0) AS b,
            COALESCE(st.symptom_total, 0) - COALESCE(ts.a, 0) AS c,
            totals.all_total - totals.target_total - (COALESCE(st.symptom_total, 0) - COALESCE(ts.a, 0)) AS d,
            totals.target_total,
            totals.all_total - totals.target_total AS background_total,
            totals.all_total
        FROM totals
        LEFT JOIN symptom_totals st ON st.group_value = totals.group_value
        LEFT JOIN target_symptoms ts ON ts.group_value = totals.group_value
        WHERE totals.target_total > 0
        """
        raw = query_df(
            sql,
            tuple(data_params)
            + tuple(background_params)
            + base_params
            + (selected_mining_symptom, selected_mining_symptom),
        )
        return add_signal_statistics(raw)

    st.subheader("分层信号分析")
    st.caption("性别、年龄、年份分层沿用上方对照背景；生产厂家和批号维度用于目标疫苗集合内部比较。")
    s1, s2 = st.columns(2)
    sex_signal = stratified_signal(
        "COALESCE(NULLIF(d.SEX, ''), 'Unknown')",
        "性别",
    )
    if not sex_signal.empty:
        sex_signal["性别"] = sex_signal["性别"].map(
            {"F": "女性", "M": "男性", "U": "未知", "Unknown": "未知/空白"}
        ).fillna(sex_signal["性别"])
        s1.plotly_chart(
            px.bar(sex_signal, x="性别", y="ROR", text="a", labels={"ROR": "ROR"}),
            use_container_width=True,
        )
        s1.dataframe(format_signal_table(sex_signal), use_container_width=True, hide_index=True)

    age_signal = stratified_signal(
        """
        CASE
            WHEN d.AGE_YRS_NUM < 18 THEN '<18'
            WHEN d.AGE_YRS_NUM < 30 THEN '18-29'
            WHEN d.AGE_YRS_NUM < 45 THEN '30-44'
            WHEN d.AGE_YRS_NUM < 65 THEN '45-64'
            WHEN d.AGE_YRS_NUM >= 65 THEN '65+'
            ELSE 'Unknown'
        END
        """,
        "年龄组",
    )
    age_signal = sort_age_groups(age_signal, "年龄组")
    if not age_signal.empty:
        s2.plotly_chart(
            px.bar(age_signal, x="年龄组", y="ROR", text="a", labels={"ROR": "ROR"}),
            use_container_width=True,
        )
        s2.dataframe(format_signal_table(age_signal), use_container_width=True, hide_index=True)

    t1, t2 = st.columns(2)
    year_signal = stratified_signal(
        "d.SOURCE_YEAR",
        "年份",
        extra_where="AND d.SOURCE_YEAR_NUM IS NOT NULL",
    )
    if not year_signal.empty:
        t1.plotly_chart(
            px.line(
                year_signal.sort_values("年份"),
                x="年份",
                y="ROR",
                markers=True,
                hover_data=["a", "EBGM", "EB05"],
            ),
            use_container_width=True,
        )
        t1.dataframe(format_signal_table(year_signal), use_container_width=True, hide_index=True)

    manu_sql = f"""
    WITH
    target_reports AS (
        SELECT DISTINCT ids.VAERS_ID
        FROM ({selected_ids_sql}) ids
    ),
    target_total AS (
        SELECT COUNT(*) AS all_total FROM target_reports
    ),
    manu_reports AS (
        SELECT
            COALESCE(NULLIF(v.VAX_MANU, ''), 'Unknown') AS "生产厂家",
            COUNT(DISTINCT v.VAERS_ID) AS target_total
        FROM vaers_vax v
        JOIN target_reports tr ON tr.VAERS_ID = v.VAERS_ID
        GROUP BY "生产厂家"
    ),
    symptom_total AS (
        SELECT COUNT(DISTINCT s.VAERS_ID) AS symptom_total
        FROM symptoms_report s
        JOIN target_reports tr ON tr.VAERS_ID = s.VAERS_ID
        WHERE s.SYMPTOM = ?
    ),
    manu_symptom AS (
        SELECT
            COALESCE(NULLIF(v.VAX_MANU, ''), 'Unknown') AS "生产厂家",
            COUNT(DISTINCT v.VAERS_ID) AS a
        FROM vaers_vax v
        JOIN target_reports tr ON tr.VAERS_ID = v.VAERS_ID
        JOIN symptoms_report s ON s.VAERS_ID = v.VAERS_ID AND s.SYMPTOM = ?
        GROUP BY "生产厂家"
    )
    SELECT
        mr."生产厂家",
        COALESCE(ms.a, 0) AS a,
        mr.target_total - COALESCE(ms.a, 0) AS b,
        st.symptom_total - COALESCE(ms.a, 0) AS c,
        tt.all_total - mr.target_total - (st.symptom_total - COALESCE(ms.a, 0)) AS d,
        mr.target_total,
        tt.all_total - mr.target_total AS background_total,
        tt.all_total AS all_total
    FROM manu_reports mr
    CROSS JOIN target_total tt
    CROSS JOIN symptom_total st
    LEFT JOIN manu_symptom ms ON ms."生产厂家" = mr."生产厂家"
    WHERE mr.target_total >= ?
    ORDER BY a DESC
    LIMIT 50
    """
    manu_signal = add_signal_statistics(
        query_df(manu_sql, base_params + (selected_mining_symptom, selected_mining_symptom, min_a))
    )
    if not manu_signal.empty:
        t2.plotly_chart(
            px.bar(
                manu_signal.sort_values("ROR", ascending=False).head(20).sort_values("ROR"),
                x="ROR",
                y="生产厂家",
                orientation="h",
                text="a",
            ),
            use_container_width=True,
        )
        t2.dataframe(format_signal_table(manu_signal), use_container_width=True, hide_index=True)

    lot_sql = manu_sql.replace('VAX_MANU', 'VAX_LOT').replace('生产厂家', '批号')
    lot_signal = add_signal_statistics(
        query_df(lot_sql, base_params + (selected_mining_symptom, selected_mining_symptom, min_a))
    )
    if not lot_signal.empty:
        st.subheader("批号维度（Top 50）")
        st.dataframe(format_signal_table(lot_signal), use_container_width=True, hide_index=True)

with tab_ml:
    st.subheader("Random Forest 机器学习探索")
    st.caption(
        "模型基于 VAERS 报告数据学习关联模式，不代表因果关系或真实发生风险。"
        "为避免数据泄漏，严重报告预测不会使用 DIED/HOSPITAL/L_THREAT 等结局字段作为特征。"
    )

    ml_has_vaccine_filter = bool(
        vax_types_selected
        or vax_names_selected
        or manus_selected
        or vax_name_text.strip()
        or manu_text.strip()
    )
    if not ml_has_vaccine_filter:
        st.info("请先在左侧选择一个疫苗类型、疫苗名称或厂家，再训练模型。")
    else:
        ml_c1, ml_c2 = st.columns(2)
        task_type = ml_c1.selectbox("建模任务", ["严重报告预测", "指定 MedDRA PT 预测"])

        target_pt = ""
        if task_type == "指定 MedDRA PT 预测":
            ml_pt_options = query_df(
                """
                SELECT s.SYMPTOM, COUNT(DISTINCT s.VAERS_ID) AS reports
                FROM symptoms_report s
                JOIN ("""
                + selected_ids_sql
                + """) ids ON ids.VAERS_ID = s.VAERS_ID
                GROUP BY s.SYMPTOM
                ORDER BY reports DESC
                LIMIT 300
                """,
                base_params,
            )
            ml_pt_options = enrich_pt_columns(ml_pt_options)
            ml_pt_label_map = dict(zip(ml_pt_options["SYMPTOM"], ml_pt_options["PT_LABEL"]))
            target_pt = ml_c2.selectbox(
                "目标 MedDRA PT",
                ml_pt_options["SYMPTOM"].tolist(),
                format_func=lambda value: ml_pt_label_map.get(value, value),
            )
        else:
            ml_c2.info("目标变量：SERIOUS = 1/0")

        p1, p2, p3, p4 = st.columns(4)
        max_rows = p1.slider("最大样本量", 5000, 150000, 50000, 5000)
        test_size = p2.slider("测试集比例", 0.1, 0.5, 0.25, 0.05)
        random_seed = p3.number_input("随机种子", min_value=1, max_value=999999, value=42, step=1)
        class_weight_mode = p4.selectbox("类别权重", ["balanced", "none"])

        r1, r2, r3 = st.columns(3)
        n_estimators = r1.slider("n_estimators", 50, 500, 200, 50)
        max_depth_value = r2.slider("max_depth（0 表示不限制）", 0, 40, 12, 2)
        min_samples_leaf = r3.slider("min_samples_leaf", 1, 50, 5, 1)
        max_depth = None if max_depth_value == 0 else int(max_depth_value)

        if st.button("训练 Random Forest", type="primary"):
            with st.spinner("正在抽样并训练模型..."):
                ml_df = build_ml_dataset(
                    task_type,
                    target_pt,
                    vax_clause,
                    tuple(vax_params),
                    data_clause,
                    tuple(data_params),
                    int(max_rows),
                    int(random_seed),
                )
                result = train_random_forest_model(
                    ml_df,
                    float(test_size),
                    int(random_seed),
                    class_weight_mode,
                    int(n_estimators),
                    max_depth,
                    int(min_samples_leaf),
                )

            if "error" in result:
                st.error(result["error"])
            else:
                metrics_df = pd.DataFrame(
                    [{"指标": key, "值": round(value, 4) if isinstance(value, float) else value} for key, value in result["metrics"].items()]
                )
                st.subheader("模型评估")
                mcols = st.columns(4)
                for i, row in metrics_df.iterrows():
                    if row["指标"] in ["ROC-AUC", "PR-AUC", "F1", "Sensitivity/Recall"]:
                        mcols[i % 4].metric(row["指标"], row["值"])
                st.dataframe(metrics_df, use_container_width=True, hide_index=True)

                importance_display = format_feature_importance(result["importance"])
                st.subheader("简要统计分析")
                st.markdown(
                    build_ml_summary(
                        task_type,
                        target_pt,
                        float(test_size),
                        class_weight_mode,
                        int(n_estimators),
                        max_depth,
                        int(min_samples_leaf),
                        result["metrics"],
                        result["confusion"],
                        importance_display,
                    )
                )

                c1, c2 = st.columns(2)
                c1.subheader("混淆矩阵")
                c1.plotly_chart(
                    px.imshow(
                        result["confusion"],
                        text_auto=True,
                        color_continuous_scale="Blues",
                        labels={"x": "预测", "y": "实际", "color": "报告数"},
                    ),
                    use_container_width=True,
                )
                c1.dataframe(result["confusion"], use_container_width=True)

                c2.subheader("特征重要性 Top 30")
                importance = importance_display.head(30).sort_values("重要性")
                c2.plotly_chart(
                    px.bar(
                        importance,
                        x="重要性",
                        y="特征展示（中英）",
                        color="特征组（中英）",
                        orientation="h",
                        hover_data=["特征（中英）", "特征取值", "feature"],
                        labels={"重要性": "重要性", "特征展示（中英）": "特征"},
                    ),
                    use_container_width=True,
                )
                st.dataframe(importance_display, use_container_width=True, hide_index=True)
