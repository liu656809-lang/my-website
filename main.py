from __future__ import annotations

import csv
import json
import random
import socket
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

from flask import Flask, Response, jsonify, redirect, render_template_string, request, send_file, url_for


BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"
REPORT_DIR = BASE_DIR / "reports"
RANDOM_SEED = 20260505


@dataclass(frozen=True)
class Event:
    event_id: str
    sample_id: str
    hpv_type: str
    chrom: str
    position: int
    gene: str
    region: str
    distance_to_tss: int
    supporting_reads: int
    split_reads: int
    discordant_reads: int
    expression_log2fc: float
    expression_p: float
    methylation_delta: float
    atac_delta: float
    h3k27ac_delta: float
    hotspot: bool
    cancer_related: bool
    clinical_stage: str
    recurrent_ratio: float
    malignant_score: float
    immune_escape_score: float


WEIGHTS = {
    "detection": ("检测可信度", 15),
    "position": ("基因组位置", 15),
    "expression": ("表达影响", 20),
    "epigenetic": ("表观遗传影响", 15),
    "cancer": ("癌症知识证据", 15),
    "clinical": ("临床相关性", 10),
    "single_cell": ("单细胞证据", 10),
}

REGION_SCORE = {
    "promoter": 15,
    "enhancer": 14,
    "gene_body": 9,
    "near_gene": 7,
    "intergenic": 3,
}

REGION_CN = {
    "promoter": "启动子附近",
    "enhancer": "增强子附近",
    "gene_body": "基因内部",
    "near_gene": "基因附近",
    "intergenic": "基因间区",
}

MODULES = [
    ("upload", "数据上传", "准备 WGS、RNA-seq、甲基化、ATAC、ChIP、单细胞和临床数据"),
    ("qc", "数据质控", "检查测序质量、HPV reads、样本配对和缺失情况"),
    ("integration", "HPV 整合检测", "用 split reads 和 discordant reads 定位病毒插入断点"),
    ("annotation", "位点注释", "判断位点是否靠近基因、启动子、增强子或已知热点"),
    ("multiomics", "多组学整合", "联合表达、甲基化、染色质开放和增强子证据"),
    ("scoring", "智能评分", "把证据转化为 0-100 分的可解释风险等级"),
    ("visualization", "可视化展示", "用图表展示整合分布、风险等级和候选基因"),
    ("validation", "数据与实验验证", "生成候选基因、报告和后续湿实验建议"),
]


def ensure_dirs() -> None:
    DATA_DIR.mkdir(exist_ok=True)
    REPORT_DIR.mkdir(exist_ok=True)


def clamp(value: float, low: float = 0, high: float = 100) -> float:
    return max(low, min(high, value))


def build_events() -> List[Event]:
    random.seed(RANDOM_SEED)
    rows = [
        ("E001", "S01", "HPV16", "chr1", 209839112, "MIR205HG", "enhancer", 910, 42, 18, 24, 2.65, 0.0004, -0.31, 0.72, 0.81, True, True, "III", 0.72, 0.91, 0.78),
        ("E002", "S02", "HPV18", "chr3", 93567210, "PROS1", "promoter", 420, 37, 16, 21, -1.92, 0.0012, 0.28, -0.36, -0.44, True, True, "II", 0.61, 0.73, 0.62),
        ("E003", "S03", "HPV16", "chr5", 1295228, "TERT", "promoter", 160, 51, 24, 27, 3.10, 0.0001, -0.22, 0.80, 0.88, True, True, "III", 0.80, 0.95, 0.84),
        ("E004", "S04", "HPV16", "chr3", 60241910, "FHIT", "gene_body", 5340, 31, 12, 19, -1.35, 0.0180, 0.19, -0.18, -0.16, True, True, "II", 0.48, 0.64, 0.43),
        ("E005", "S05", "HPV18", "chr2", 141731880, "LRP1B", "gene_body", 12260, 28, 10, 18, -1.18, 0.0260, 0.16, -0.22, -0.20, True, True, "II", 0.44, 0.58, 0.39),
        ("E006", "S06", "HPV16", "chr13", 73001230, "KLF5", "enhancer", 1860, 29, 11, 18, 1.40, 0.0110, -0.14, 0.46, 0.50, False, True, "II", 0.41, 0.66, 0.50),
        ("E007", "S07", "HPV18", "chr8", 32184552, "NRG1", "near_gene", 7540, 24, 9, 15, 0.86, 0.0430, -0.08, 0.31, 0.26, False, True, "I", 0.25, 0.42, 0.35),
        ("E008", "S08", "HPV16", "chr12", 122603901, "LLPH", "gene_body", 2880, 25, 10, 15, 1.08, 0.0320, -0.11, 0.28, 0.35, True, False, "II", 0.33, 0.49, 0.37),
        ("E009", "S09", "HPV16", "chr7", 78610338, "LINC00486", "enhancer", 2230, 23, 8, 15, 1.55, 0.0080, -0.18, 0.42, 0.47, True, False, "II", 0.46, 0.61, 0.45),
        ("E010", "S10", "HPV18", "chr11", 65845872, "LINC02425", "near_gene", 8120, 17, 5, 12, 0.58, 0.0910, -0.06, 0.20, 0.18, True, False, "I", 0.19, 0.32, 0.28),
        ("E011", "S11", "HPV16", "chr4", 44960210, "intergenic_4q", "intergenic", 65000, 9, 2, 7, 0.13, 0.6200, -0.01, 0.05, 0.03, False, False, "I", 0.08, 0.12, 0.10),
        ("E012", "S12", "HPV18", "chr6", 119118203, "intergenic_6q", "intergenic", 41000, 7, 2, 5, -0.08, 0.7400, 0.00, 0.04, 0.02, False, False, "I", 0.05, 0.09, 0.08),
    ]
    events = [Event(*row) for row in rows]

    genes = [
        "PVT1", "MYC", "SOX2", "CDKN2A", "PTEN", "ERBB2", "LINC00392", "DCC",
        "RAD51B", "TP63", "BCL11B", "ARID1A", "SMAD4", "RUNX1", "RORA", "WNT7A",
        "intergenic_9p", "intergenic_14q", "intergenic_18p", "intergenic_21q",
    ]
    regions = ["promoter", "enhancer", "gene_body", "near_gene", "intergenic"]
    hpv_types = ["HPV16", "HPV18", "HPV33", "HPV52"]
    chroms = [f"chr{i}" for i in range(1, 23)]
    cancer_genes = {"MYC", "SOX2", "CDKN2A", "PTEN", "ERBB2", "RAD51B", "TP63", "ARID1A", "SMAD4", "RUNX1"}

    for i, gene in enumerate(genes, start=13):
        region = random.choices(regions, weights=[1.5, 2.0, 3.0, 2.0, 2.5])[0]
        hotspot = gene in {"MYC", "SOX2", "LINC00392"}
        cancer_related = gene in cancer_genes
        direction = random.choice([-1, 1])
        expression = direction * round(random.uniform(0.2, 2.0 if cancer_related or hotspot else 0.9), 2)
        if region == "intergenic":
            expression = direction * round(random.uniform(0.03, 0.45), 2)
        pvalue = round(10 ** random.uniform(-3.5, -0.6), 4) if abs(expression) > 0.8 else round(random.uniform(0.05, 0.9), 4)
        reads = random.randint(8, 38) if region != "intergenic" else random.randint(4, 18)
        split = max(1, int(reads * random.uniform(0.25, 0.55)))
        discordant = reads - split
        atac = round(max(0.02, abs(expression) / 3.0 + random.uniform(-0.08, 0.18)), 2)
        h3k = round(max(0.01, atac + random.uniform(-0.08, 0.12)), 2)
        methyl = round((-0.12 if expression > 0 else 0.12) + random.uniform(-0.08, 0.08), 2)
        stage = random.choices(["I", "II", "III"], weights=[4, 4, 2])[0]
        recurrent = round(min(0.82, max(0.04, 0.15 + abs(expression) * 0.12 + (0.18 if stage == "III" else 0))), 2)
        malignant = round(min(0.98, abs(expression) / 3.0 + (0.20 if cancer_related else 0.05) + random.uniform(0, 0.12)), 2)
        immune = round(min(0.96, 0.15 + atac * 0.55 + (0.18 if stage == "III" else 0) + random.uniform(0, 0.1)), 2)
        events.append(Event(
            f"E{i:03d}", f"S{i:02d}", random.choice(hpv_types), random.choice(chroms),
            random.randint(1_000_000, 245_000_000), gene, region, random.randint(80, 90_000),
            reads, split, discordant, expression, pvalue, methyl, atac, h3k, hotspot,
            cancer_related, stage, recurrent, malignant, immune
        ))
    return events


def event_dict(event: Event) -> Dict[str, object]:
    return {
        "event_id": event.event_id,
        "sample_id": event.sample_id,
        "hpv_type": event.hpv_type,
        "chrom": event.chrom,
        "position": event.position,
        "gene": event.gene,
        "region": event.region,
        "region_cn": REGION_CN[event.region],
        "distance_to_tss": event.distance_to_tss,
        "supporting_reads": event.supporting_reads,
        "split_reads": event.split_reads,
        "discordant_reads": event.discordant_reads,
        "expression_log2fc": event.expression_log2fc,
        "expression_p": event.expression_p,
        "methylation_delta": event.methylation_delta,
        "atac_delta": event.atac_delta,
        "h3k27ac_delta": event.h3k27ac_delta,
        "hotspot": event.hotspot,
        "cancer_related": event.cancer_related,
        "clinical_stage": event.clinical_stage,
        "recurrent_ratio": event.recurrent_ratio,
        "malignant_score": event.malignant_score,
        "immune_escape_score": event.immune_escape_score,
    }


def save_virtual_data(events: List[Event]) -> None:
    ensure_dirs()
    path = DATA_DIR / "virtual_hpv_integration_events.csv"
    if path.exists():
        return
    rows = [event_dict(event) for event in events]
    with path.open("w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def load_events() -> List[Event]:
    events = build_events()
    save_virtual_data(events)
    return events


def score_event(event: Event, weights: Dict[str, float] | None = None) -> Tuple[float, Dict[str, float], List[str]]:
    weights = weights or {key: value for key, (_, value) in WEIGHTS.items()}
    detection = clamp(event.supporting_reads / 45 * weights["detection"], 0, weights["detection"])
    position = REGION_SCORE[event.region]
    if event.distance_to_tss < 1000:
        position += 1.5
    position = clamp(position / 15 * weights["position"], 0, weights["position"])

    expression = min(abs(event.expression_log2fc) / 3.0, 1.0) * weights["expression"]
    if event.expression_p > 0.05:
        expression *= 0.45
    expression = clamp(expression, 0, weights["expression"])

    methyl = min(abs(event.methylation_delta) / 0.35, 1) * 0.34
    atac = min(abs(event.atac_delta) / 0.8, 1) * 0.33
    h3k = min(abs(event.h3k27ac_delta) / 0.9, 1) * 0.33
    epigenetic = clamp((methyl + atac + h3k) * weights["epigenetic"], 0, weights["epigenetic"])

    cancer = 0.0
    if event.hotspot:
        cancer += 0.55
    if event.cancer_related:
        cancer += 0.40
    if event.gene in {"TERT", "MIR205HG", "PROS1"}:
        cancer += 0.15
    cancer = clamp(cancer * weights["cancer"], 0, weights["cancer"])

    stage_bonus = {"I": 0.2, "II": 0.5, "III": 0.8}.get(event.clinical_stage, 0.2)
    clinical = clamp((stage_bonus * 0.45 + event.recurrent_ratio * 0.55) * weights["clinical"], 0, weights["clinical"])

    single_cell = clamp((event.malignant_score * 0.55 + event.immune_escape_score * 0.45) * weights["single_cell"], 0, weights["single_cell"])
    components = {
        "detection": round(detection, 1),
        "position": round(position, 1),
        "expression": round(expression, 1),
        "epigenetic": round(epigenetic, 1),
        "cancer": round(cancer, 1),
        "clinical": round(clinical, 1),
        "single_cell": round(single_cell, 1),
    }
    total = round(sum(components.values()), 1)
    return total, components, explain_event(event)


def explain_event(event: Event) -> List[str]:
    reasons = []
    if event.supporting_reads >= 30:
        reasons.append(f"断点有 {event.supporting_reads} 条 reads 支持，检测可信度较高。")
    if event.region in {"promoter", "enhancer"}:
        reasons.append(f"位点位于{REGION_CN[event.region]}，更可能扰动基因开关。")
    elif event.region == "gene_body":
        reasons.append("位点落在基因内部，可能影响基因结构或转录过程。")
    if abs(event.expression_log2fc) >= 1 and event.expression_p <= 0.05:
        direction = "升高" if event.expression_log2fc > 0 else "降低"
        reasons.append(f"携带该整合事件时，附近基因 {event.gene} 表达明显{direction}。")
    if abs(event.methylation_delta) >= 0.15:
        direction = "下降" if event.methylation_delta < 0 else "升高"
        reasons.append(f"附近 DNA 甲基化{direction}，提示表观调控可能被改变。")
    if event.atac_delta >= 0.35 or event.h3k27ac_delta >= 0.35:
        reasons.append("ATAC 或 H3K27ac 信号增强，提示染色质/增强子活性更高。")
    if event.hotspot or event.cancer_related:
        reasons.append("靠近已知 HPV 整合热点或癌症相关基因。")
    if event.recurrent_ratio >= 0.5:
        reasons.append("虚拟临床数据提示该事件与较高复发比例相关。")
    if event.malignant_score >= 0.7:
        reasons.append("单细胞模拟证据提示该基因更偏向恶性细胞状态。")
    if not reasons:
        reasons.append("当前证据较弱，更像普通背景整合事件。")
    return reasons


def risk_level(score: float) -> Tuple[str, str]:
    if score >= 80:
        return "高风险", "risk-high"
    if score >= 65:
        return "中高风险", "risk-mid-high"
    if score >= 45:
        return "中风险", "risk-mid"
    return "低风险", "risk-low"


def scored_rows(events: Iterable[Event]) -> List[Dict[str, object]]:
    rows = []
    for event in events:
        score, components, reasons = score_event(event)
        level, klass = risk_level(score)
        row = event_dict(event)
        row.update({
            "score": score,
            "components": components,
            "reasons": reasons,
            "risk_level": level,
            "risk_class": klass,
            "component_json": json.dumps(components, ensure_ascii=False),
        })
        rows.append(row)
    return sorted(rows, key=lambda row: float(row["score"]), reverse=True)


def rows_filtered(rows: List[Dict[str, object]], min_score: float = 0, hpv_type: str = "全部", keyword: str = "") -> List[Dict[str, object]]:
    out = []
    keyword = keyword.strip().lower()
    for row in rows:
        if float(row["score"]) < min_score:
            continue
        if hpv_type != "全部" and row["hpv_type"] != hpv_type:
            continue
        if keyword and keyword not in str(row["gene"]).lower() and keyword not in str(row["event_id"]).lower():
            continue
        out.append(row)
    return out


def stats(rows: List[Dict[str, object]]) -> Dict[str, object]:
    high = sum(1 for row in rows if float(row["score"]) >= 80)
    mid_high = sum(1 for row in rows if 65 <= float(row["score"]) < 80)
    hpv_counts: Dict[str, int] = {}
    chrom_counts: Dict[str, int] = {}
    for row in rows:
        hpv_counts[str(row["hpv_type"])] = hpv_counts.get(str(row["hpv_type"]), 0) + 1
        chrom_counts[str(row["chrom"])] = chrom_counts.get(str(row["chrom"]), 0) + 1
    return {
        "total": len(rows),
        "samples": len({row["sample_id"] for row in rows}),
        "high": high,
        "mid_high": mid_high,
        "top_gene": rows[0]["gene"] if rows else "-",
        "top_score": rows[0]["score"] if rows else 0,
        "hpv_counts": hpv_counts,
        "chrom_counts": chrom_counts,
    }


def pct(value: float, max_value: float) -> int:
    return int(clamp(value / max_value * 100 if max_value else 0))


def chrom_bars(rows: List[Dict[str, object]]) -> List[Tuple[str, int, int]]:
    counts: Dict[str, int] = {}
    for row in rows:
        counts[str(row["chrom"])] = counts.get(str(row["chrom"]), 0) + 1
    max_count = max(counts.values()) if counts else 1
    def chrom_key(item: Tuple[str, int]) -> int:
        raw = item[0].replace("chr", "")
        return int(raw) if raw.isdigit() else 99
    return [(chrom, count, pct(count, max_count)) for chrom, count in sorted(counts.items(), key=chrom_key)]


def score_component_bars(rows: List[Dict[str, object]]) -> List[Tuple[str, float, int]]:
    totals = {key: 0.0 for key in WEIGHTS}
    for row in rows:
        for key, value in row["components"].items():
            totals[key] += float(value)
    max_total = max(totals.values()) if totals else 1
    out = []
    for key, total in totals.items():
        out.append((WEIGHTS[key][0], round(total / max_total * 100, 1), pct(total, max_total)))
    return sorted(out, key=lambda item: item[1], reverse=True)


def qc_items() -> List[Dict[str, object]]:
    return [
        {"name": "WGS 原始 reads 质量", "value": 94, "status": "通过", "desc": "Q30 比例高，适合用于整合断点检测"},
        {"name": "HPV reads 捕获量", "value": 88, "status": "通过", "desc": "病毒相关 reads 充足，可以支持 HPV 类型判断"},
        {"name": "肿瘤/癌旁样本配对", "value": 82, "status": "通过", "desc": "样本编号匹配，适合做肿瘤特异性比较"},
        {"name": "RNA-seq 表达矩阵完整度", "value": 90, "status": "通过", "desc": "大部分候选基因均有表达量"},
        {"name": "ATAC/H3K27ac 信号覆盖", "value": 76, "status": "提醒", "desc": "少数位点缺失信号，评分时会降低权重"},
        {"name": "临床信息完整度", "value": 72, "status": "提醒", "desc": "复发信息为模拟字段，真实研究需补全随访"},
    ]


def build_report(rows: List[Dict[str, object]]) -> Path:
    ensure_dirs()
    path = REPORT_DIR / "hpv_platform_report.md"
    lines = [
        "# HPV 整合位点智能过滤/评分平台报告",
        "",
        f"生成时间：{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
        "",
        "## 一、平台定位",
        "本平台用于博士申请答辩展示，使用虚拟数据模拟 HPV 整合位点从检测、注释、多组学整合、评分排序到实验验证建议的完整流程。",
        "",
        "## 二、评分维度",
        "| 维度 | 满分 | 含义 |",
        "|---|---:|---|",
    ]
    desc = {
        "detection": "断点 reads 支持越强，检测越可信",
        "position": "越靠近启动子、增强子、热点区域，分数越高",
        "expression": "附近基因表达变化越明显，功能影响越大",
        "epigenetic": "甲基化、ATAC、H3K27ac 越异常，表观证据越强",
        "cancer": "靠近已知癌症基因或 HPV 整合热点",
        "clinical": "与分期、复发等临床信息相关",
        "single_cell": "在恶性细胞状态或免疫逃逸中更突出",
    }
    for key, (label, weight) in WEIGHTS.items():
        lines.append(f"| {label} | {weight} | {desc[key]} |")
    lines.extend(["", "## 三、高风险候选位点", "", "| 排名 | 事件 | HPV | 位置 | 基因 | 风险 | 分数 |", "|---:|---|---|---|---|---|---:|"])
    for rank, row in enumerate(rows[:10], start=1):
        lines.append(f"| {rank} | {row['event_id']} | {row['hpv_type']} | {row['chrom']}:{row['position']} | {row['gene']} | {row['risk_level']} | {row['score']} |")
    lines.extend(["", "## 四、优先实验验证建议", ""])
    for row in rows[:3]:
        lines.append(f"### {row['gene']}（{row['event_id']}，{row['score']} 分）")
        for reason in row["reasons"][:5]:
            lines.append(f"- {reason}")
        lines.append("- 推荐实验：qPCR、siRNA/shRNA、CCK-8、克隆形成、Transwell、双荧光素酶。")
        lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def build_candidates_csv(rows: List[Dict[str, object]]) -> Path:
    ensure_dirs()
    path = REPORT_DIR / "high_risk_candidates.csv"
    fields = [
        "event_id", "sample_id", "hpv_type", "chrom", "position", "gene", "region_cn",
        "supporting_reads", "expression_log2fc", "methylation_delta", "atac_delta",
        "h3k27ac_delta", "risk_level", "score",
    ]
    with path.open("w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row[field] for field in fields})
    return path


app = Flask(__name__)


STYLE_AND_BASE = """
<!doctype html>
<html lang="zh-CN">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{{ title or "HPV 整合位点智能评分平台" }}</title>
  <style>
    :root {
      --bg: #d9e7f4;
      --bg2: #c6d8ea;
      --panel: #ffffff;
      --panel2: #eef6fc;
      --line: #b8cce0;
      --text: #212b32;
      --muted: #506778;
      --green: #005eb8;
      --green2: #0087c7;
      --lime: #00a499;
      --orange: #ffb81c;
      --red: #d5281b;
      --blue: #003f7d;
      --purple: #4b5fd5;
      --soft-green: #d8eef8;
      --soft-blue: #d9ecfb;
      --soft-red: #f8dddb;
    }
    * { box-sizing: border-box; }
    html { scroll-behavior: smooth; }
    body {
      margin: 0;
      font-family: "Microsoft YaHei", "Segoe UI", Arial, sans-serif;
      color: var(--text);
      background:
        linear-gradient(180deg, rgba(0,94,184,.22), transparent 260px),
        radial-gradient(circle at 88% 0%, rgba(0,135,199,.18), transparent 300px),
        var(--bg);
      min-height: 100vh;
    }
    a { color: var(--green); text-decoration: none; }
    .shell { display: grid; grid-template-columns: 286px 1fr; min-height: 100vh; }
    aside {
      border-right: 1px solid var(--line);
      background: linear-gradient(180deg, #062f5f, #084f87);
      padding: 22px 16px;
      position: sticky;
      top: 0;
      height: 100vh;
      overflow-y: auto;
    }
    .brand {
      padding: 14px 14px 18px;
      border: 1px solid var(--line);
      border-radius: 14px;
      background: linear-gradient(135deg, #0b5fa5, #063b73);
      border-color: rgba(255,255,255,.18);
      margin-bottom: 16px;
    }
    .brand h1 { margin: 0 0 8px; font-size: 21px; line-height: 1.25; color: #ffffff; }
    .brand p { margin: 0; color: #d7ecff; font-size: 13px; line-height: 1.6; }
    .nav a {
      display: grid;
      grid-template-columns: 28px 1fr;
      gap: 9px;
      align-items: center;
      color: #eff8ff;
      padding: 10px 12px;
      border-radius: 10px;
      margin: 5px 0;
      border: 1px solid transparent;
      font-size: 14px;
    }
    .nav a:hover, .nav a.active {
      background: rgba(255,255,255,.14);
      border-color: rgba(255,255,255,.20);
    }
    .nav i {
      width: 24px;
      height: 24px;
      display: inline-grid;
      place-items: center;
      border-radius: 8px;
      background: rgba(255,255,255,.16);
      color: #d8f1ff;
      font-style: normal;
      font-size: 13px;
    }
    main { padding: 24px; max-width: 1520px; width: 100%; }
    .hero {
      border: 1px solid var(--line);
      border-radius: 18px;
      padding: 24px;
      background: linear-gradient(135deg, #064f9e, #0087c7 62%, #00a6d6);
      color: #ffffff;
      box-shadow: 0 16px 38px rgba(16, 70, 117, .22);
      margin-bottom: 18px;
      position: relative;
      overflow: hidden;
    }
    .hero:after {
      content: "";
      position: absolute;
      inset: auto 0 0;
      height: 2px;
      background: linear-gradient(90deg, transparent, var(--green), var(--green2), transparent);
      animation: scan 3s linear infinite;
    }
    @keyframes scan { from { transform: translateX(-100%); } to { transform: translateX(100%); } }
    .hero h2 { margin: 0 0 8px; font-size: 28px; color: #ffffff; }
    .hero p { margin: 0; max-width: 980px; color: #e0f3ff; line-height: 1.75; }
    .grid { display: grid; gap: 16px; }
    .cards { grid-template-columns: repeat(4, minmax(160px, 1fr)); margin-bottom: 18px; }
    .two { grid-template-columns: minmax(0, 1.12fr) minmax(360px, .88fr); }
    .three { grid-template-columns: repeat(3, 1fr); }
    .card, .panel {
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: 16px;
      box-shadow: 0 10px 28px rgba(24, 75, 76, .12);
    }
    .card { padding: 16px; }
    .card .label { color: var(--muted); font-size: 13px; margin-bottom: 8px; }
    .card .value { font-size: 30px; font-weight: 800; letter-spacing: 0; }
    .card .hint { color: var(--muted); font-size: 12px; margin-top: 5px; }
    .panel { padding: 18px; margin-bottom: 18px; }
    .panel h3 { margin: 0 0 14px; font-size: 18px; }
    .panel h4 { margin: 0 0 12px; font-size: 15px; color: var(--green); }
    .muted { color: var(--muted); }
    .small { font-size: 13px; }
    .flow {
      display: grid;
      grid-template-columns: repeat(4, minmax(180px, 1fr));
      gap: 12px;
    }
    .step {
      padding: 14px;
      border-radius: 14px;
      border: 1px solid var(--line);
      background: var(--panel2);
      min-height: 130px;
    }
    .step .num { color: var(--green); font-weight: 800; margin-bottom: 8px; }
    .step b { display: block; margin-bottom: 8px; }
    .step span { color: var(--muted); line-height: 1.65; font-size: 13px; }
    table { width: 100%; border-collapse: collapse; font-size: 14px; }
    th, td {
      border-bottom: 1px solid var(--line);
      padding: 10px 8px;
      text-align: left;
      vertical-align: middle;
    }
    th { color: #153a5b; font-weight: 700; background: #d7e8f6; }
    .pill {
      display: inline-block;
      padding: 4px 9px;
      border-radius: 999px;
      font-size: 12px;
      font-weight: 800;
      white-space: nowrap;
    }
    .risk-high { color: #8b1a1a; background: var(--soft-red); border: 1px solid #f4b7b3; }
    .risk-mid-high { color: #6d4900; background: #fff4d6; border: 1px solid #ffe09a; }
    .risk-mid { color: #4c6500; background: #f0f8db; border: 1px solid #d3ed97; }
    .risk-low { color: #064f9e; background: var(--soft-green); border: 1px solid #a9cae6; }
    .bar {
      height: 10px;
      background: #cbd9e6;
      border-radius: 999px;
      overflow: hidden;
    }
    .bar span {
      display: block;
      height: 100%;
      background: linear-gradient(90deg, var(--green), var(--lime));
      border-radius: inherit;
      transition: width .7s ease;
    }
    .bar-row {
      display: grid;
      grid-template-columns: 110px 1fr 48px;
      align-items: center;
      gap: 10px;
      margin: 9px 0;
      font-size: 13px;
    }
    .scorebar {
      display: inline-block;
      width: 110px;
      height: 9px;
      background: #cbd9e6;
      border-radius: 999px;
      overflow: hidden;
      margin-right: 7px;
      vertical-align: middle;
    }
    .scorebar span { display: block; height: 100%; background: linear-gradient(90deg, var(--green), var(--orange), var(--red)); }
    .btn, button {
      border: 1px solid #0d8b4a;
      background: linear-gradient(135deg, var(--green), var(--green2));
      color: #ffffff;
      font-weight: 800;
      border-radius: 10px;
      padding: 10px 13px;
      cursor: pointer;
      text-decoration: none;
      display: inline-flex;
      align-items: center;
      gap: 7px;
      font-size: 14px;
      white-space: nowrap;
    }
    .btn.secondary, button.secondary { color: var(--green); background: #ffffff; }
    .actions { display: flex; gap: 10px; flex-wrap: wrap; margin-top: 12px; }
    input, select {
      width: 100%;
      color: var(--text);
      background: #ffffff;
      border: 1px solid var(--line);
      border-radius: 10px;
      padding: 10px 11px;
      outline: none;
    }
    label { display: block; color: var(--muted); margin-bottom: 6px; font-size: 13px; }
    .filters { display: grid; grid-template-columns: 1fr 1fr 1.3fr auto; gap: 12px; align-items: end; }
    .module-grid { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }
    .module-card {
      border: 1px solid var(--line);
      border-radius: 14px;
      padding: 14px;
      background: var(--panel2);
      min-height: 132px;
    }
    .module-card strong { display: block; margin-bottom: 8px; }
    .module-card p { margin: 0; color: var(--muted); line-height: 1.6; font-size: 13px; }
    .dropzone {
      border: 1px dashed #5b9fd5;
      border-radius: 16px;
      padding: 24px;
      background: var(--soft-green);
      text-align: center;
    }
    .file-list { display: grid; gap: 9px; margin-top: 13px; }
    .file-item {
      display: grid;
      grid-template-columns: 1fr 110px 70px;
      gap: 8px;
      padding: 10px 12px;
      border: 1px solid var(--line);
      border-radius: 12px;
      background: #ffffff;
    }
    .timeline { display: grid; gap: 10px; }
    .log {
      min-height: 190px;
      padding: 12px;
      border-radius: 12px;
      background: #eaf3fb;
      border: 1px solid var(--line);
      color: #21473d;
      font-family: Consolas, monospace;
      font-size: 13px;
      line-height: 1.7;
      overflow: auto;
    }
    .status-dot {
      width: 9px;
      height: 9px;
      display: inline-block;
      border-radius: 999px;
      background: var(--green);
      box-shadow: 0 0 12px var(--green);
      margin-right: 6px;
      animation: pulse 1.5s infinite;
    }
    @keyframes pulse { 50% { opacity: .45; transform: scale(.8); } }
    .matrix {
      display: grid;
      grid-template-columns: 130px repeat(5, 1fr);
      gap: 6px;
      align-items: stretch;
      font-size: 12px;
    }
    .cell {
      border-radius: 8px;
      padding: 9px 7px;
      background: #e6f0f8;
      text-align: center;
    }
    .heat1 { background: #dcebf6; }
    .heat2 { background: #a9d3ef; }
    .heat3 { background: #ffe08a; }
    .heat4 { background: #f6aaa3; color: #5d120f; }
    .scatter {
      height: 340px;
      position: relative;
      border: 1px solid var(--line);
      border-radius: 14px;
      background:
        linear-gradient(rgba(164,214,196,.08) 1px, transparent 1px),
        linear-gradient(90deg, rgba(164,214,196,.08) 1px, transparent 1px),
        #f7fbff;
      background-size: 34px 34px;
      overflow: hidden;
    }
    .dot {
      position: absolute;
      width: 13px;
      height: 13px;
      border-radius: 50%;
      transform: translate(-50%, -50%);
      background: var(--green);
      box-shadow: 0 0 14px rgba(34,229,142,.72);
    }
    .dot.high { background: var(--red); box-shadow: 0 0 14px rgba(255,91,110,.72); }
    .dot.mid { background: var(--orange); box-shadow: 0 0 14px rgba(255,176,32,.72); }
    .tooltip-note { color: var(--muted); font-size: 12px; margin-top: 8px; }
    .range-row { display: grid; grid-template-columns: 145px 1fr 42px; gap: 10px; align-items: center; margin: 10px 0; }
    input[type="range"] { accent-color: var(--green); padding: 0; }
    .checklist { display: grid; gap: 10px; }
    .check { display: grid; grid-template-columns: 26px 1fr; gap: 9px; align-items: start; padding: 11px; border: 1px solid var(--line); border-radius: 12px; background: var(--panel2); }
    .check span:first-child { color: var(--green); font-weight: 900; }
    .viz-grid { display: grid; grid-template-columns: repeat(4, 1fr); gap: 12px; }
    .viz-tile {
      border: 1px solid var(--line);
      border-radius: 14px;
      padding: 14px;
      background: var(--panel2);
      min-height: 118px;
    }
    .viz-tile .big { font-size: 28px; font-weight: 900; color: var(--green); margin: 5px 0; }
    .viz-tile .mini { height: 42px; display: flex; align-items: end; gap: 4px; margin-top: 10px; }
    .viz-tile .mini span { flex: 1; border-radius: 5px 5px 0 0; background: linear-gradient(180deg, var(--green2), var(--green)); min-height: 6px; }
    .ring {
      --p: 70;
      width: 104px;
      height: 104px;
      border-radius: 50%;
      background: conic-gradient(var(--green) calc(var(--p) * 1%), #bdcfe2 0);
      display: grid;
      place-items: center;
      margin: 0 auto 10px;
    }
    .ring:after {
      content: attr(data-label);
      width: 72px;
      height: 72px;
      border-radius: 50%;
      background: #f6fbfa;
      display: grid;
      place-items: center;
      color: var(--green);
      font-weight: 900;
      font-size: 18px;
    }
    .track {
      height: 70px;
      border: 1px solid var(--line);
      border-radius: 14px;
      background:
        linear-gradient(90deg, transparent 0 8%, rgba(0,111,78,.16) 8% 18%, transparent 18% 32%, rgba(0,139,139,.18) 32% 47%, transparent 47% 64%, rgba(0,94,184,.14) 64% 80%, transparent 80% 100%),
        #f7fbff;
      position: relative;
      overflow: hidden;
    }
    .track-dot {
      position: absolute;
      top: 28px;
      width: 13px;
      height: 13px;
      border-radius: 50%;
      background: var(--red);
      box-shadow: 0 0 0 5px rgba(213,40,27,.10);
    }
    .pipeline-strip { display: grid; grid-template-columns: repeat(7, 1fr); gap: 8px; }
    .pipeline-node {
      text-align: center;
      padding: 12px 8px;
      border: 1px solid var(--line);
      border-radius: 14px;
      background: #f8fbfb;
      position: relative;
    }
    .pipeline-node b { display: block; color: var(--green); font-size: 18px; margin-bottom: 5px; }
    .badge-line { display: flex; gap: 8px; flex-wrap: wrap; }
    .badge-line span {
      padding: 7px 10px;
      border-radius: 999px;
      background: var(--soft-green);
      color: var(--green);
      font-weight: 800;
      font-size: 12px;
      border: 1px solid #a9cae6;
    }
    .lab-grid { display: grid; grid-template-columns: repeat(5, 1fr); gap: 10px; }
    .lab-card {
      border: 1px solid var(--line);
      border-radius: 14px;
      background: var(--panel2);
      padding: 14px;
      text-align: center;
      min-height: 118px;
    }
    .lab-card .icon { font-size: 24px; margin-bottom: 8px; color: var(--green); }
    .donut-row { display: flex; justify-content: space-around; align-items: center; gap: 12px; flex-wrap: wrap; }
    .compact-table td, .compact-table th { padding: 8px 7px; }
    @media (max-width: 1120px) {
      .shell { grid-template-columns: 1fr; }
      aside { position: relative; height: auto; }
      .cards, .two, .three, .flow, .module-grid, .filters, .viz-grid, .pipeline-strip, .lab-grid { grid-template-columns: 1fr; }
      main { padding: 16px; }
    }
  </style>
</head>
<body>
<div class="shell">
  <aside>
    <div class="brand">
      <h1>HPV Integration<br>Scoring Platform</h1>
      <p><span class="status-dot"></span>绿色主题演示版，用虚拟数据展示八大分析板块。</p>
    </div>
    <nav class="nav">
      <a class="{{ 'active' if active == 'home' else '' }}" href="{{ url_for('index') }}"><i>0</i>总览仪表盘</a>
      {% for key, label, desc in modules %}
      <a class="{{ 'active' if active == key else '' }}" href="{{ url_for('module_page', module_key=key) }}"><i>{{ loop.index }}</i>{{ label }}</a>
      {% endfor %}
    </nav>
  </aside>
  <main>
    {% block content %}{% endblock %}
  </main>
</div>
<script>
function addLog(id, line) {
  const box = document.getElementById(id);
  if (!box) return;
  const now = new Date().toLocaleTimeString();
  box.innerHTML += `<div>[${now}] ${line}</div>`;
  box.scrollTop = box.scrollHeight;
}
function animateBars(scope=document) {
  scope.querySelectorAll("[data-bar]").forEach(el => {
    const target = el.dataset.bar || "0";
    el.style.width = "0%";
    setTimeout(() => { el.style.width = target + "%"; }, 80);
  });
}
function runPipeline(button, steps, logId) {
  if (button) button.disabled = true;
  const lines = [
    "读取虚拟样本清单与多组学矩阵...",
    "检查 FASTQ 质量、HPV reads 数量和样本配对关系...",
    "扫描 split reads 与 discordant reads，定位 HPV-human 断点...",
    "注释启动子、增强子、基因内部和整合热点...",
    "合并 RNA-seq、甲基化、ATAC、H3K27ac 和单细胞证据...",
    "计算 0-100 分风险评分，并生成候选基因优先级...",
    "分析完成：报告和 CSV 可导出。"
  ];
  let i = 0;
  const timer = setInterval(() => {
    addLog(logId, lines[i]);
    const step = document.getElementById(steps[i]);
    if (step) {
      step.querySelector(".bar span").style.width = "100%";
      step.querySelector(".small").textContent = "已完成";
    }
    i++;
    if (i >= lines.length) {
      clearInterval(timer);
      if (button) button.disabled = false;
    }
  }, 650);
}
function simulateUpload() {
  const list = document.getElementById("fileList");
  const files = [
    ["tumor_wgs.fastq.gz", "WGS", "1.2 GB"],
    ["tumor_rnaseq.tsv", "RNA-seq", "8 MB"],
    ["methylation_matrix.tsv", "WGBS", "12 MB"],
    ["atac_peaks.bed", "ATAC", "4 MB"],
    ["h3k27ac_peaks.bed", "ChIP", "3 MB"],
    ["clinical_info.xlsx", "临床", "180 KB"]
  ];
  if (!list) return;
  list.innerHTML = "";
  files.forEach((file, idx) => {
    setTimeout(() => {
      list.innerHTML += `<div class="file-item"><b>${file[0]}</b><span>${file[1]}</span><span>${file[2]}</span></div>`;
      addLog("uploadLog", `已识别 ${file[1]} 数据：${file[0]}`);
    }, idx * 260);
  });
}
function bindWeightPreview() {
  const scoreBox = document.getElementById("dynamicScore");
  const ranges = document.querySelectorAll("[data-weight]");
  if (!scoreBox || ranges.length === 0) return;
  const components = JSON.parse(scoreBox.dataset.components);
  const defaults = JSON.parse(scoreBox.dataset.defaults);
  function update() {
    let total = 0;
    ranges.forEach(input => {
      const key = input.dataset.weight;
      const value = Number(input.value);
      document.getElementById("weightValue-" + key).textContent = value;
      total += components[key] / defaults[key] * value;
    });
    scoreBox.textContent = total.toFixed(1);
    const bar = document.getElementById("dynamicScoreBar");
    if (bar) bar.style.width = Math.min(total, 100) + "%";
  }
  ranges.forEach(input => input.addEventListener("input", update));
  update();
}
function tickStatus() {
  const live = document.getElementById("liveStatus");
  if (!live) return;
  fetch("{{ url_for('api_status') }}")
    .then(res => res.json())
    .then(data => {
      live.textContent = data.message;
      const stamp = document.getElementById("liveTime");
      if (stamp) stamp.textContent = data.time;
    });
}
document.addEventListener("DOMContentLoaded", () => {
  animateBars();
  bindWeightPreview();
  tickStatus();
  setInterval(tickStatus, 5000);
});
</script>
</body>
</html>
"""


HOME = """
{% extends "base" %}
{% block content %}
<section class="hero">
  <h2>HPV 整合位点智能过滤/评分平台</h2>
  <p>升级版按八大板块组织：数据上传、数据质控、整合检测、位点注释、多组学整合、智能评分、可视化展示、数据与实验验证。它不是为了处理真实大数据，而是为了在答辩 PPT 中清楚展示你的研究设计和技术路线。</p>
</section>

<section class="grid cards">
  <div class="card"><div class="label">虚拟整合事件</div><div class="value">{{ stat.total }}</div><div class="hint">用于演示，不占空间</div></div>
  <div class="card"><div class="label">高风险候选</div><div class="value">{{ stat.high }}</div><div class="hint">评分 ≥ 80</div></div>
  <div class="card"><div class="label">最高分基因</div><div class="value">{{ stat.top_gene }}</div><div class="hint">{{ stat.top_score }} 分</div></div>
  <div class="card"><div class="label">实时状态</div><div class="value small" id="liveStatus">读取中...</div><div class="hint" id="liveTime">-</div></div>
</section>

<section class="panel">
  <h3>八大板块总览</h3>
  <div class="module-grid">
    {% for key, label, desc in modules %}
    <a class="module-card" href="{{ url_for('module_page', module_key=key) }}">
      <strong>{{ loop.index }}. {{ label }}</strong>
      <p>{{ desc }}</p>
    </a>
    {% endfor %}
  </div>
</section>

<section class="grid two">
  <div class="panel">
    <h3>一键模拟完整分析流程</h3>
    <div class="flow">
      {% for step in pipeline_steps %}
      <div class="step" id="pipe{{ loop.index0 }}">
        <div class="num">STEP {{ loop.index }}</div>
        <b>{{ step }}</b>
        <div class="bar"><span style="width:0%"></span></div>
        <div class="small muted" style="margin-top:8px">等待开始</div>
      </div>
      {% endfor %}
    </div>
    <div class="actions">
      <button onclick="runPipeline(this, ['pipe0','pipe1','pipe2','pipe3','pipe4','pipe5','pipe6'], 'mainLog')">启动动态演示</button>
      <a class="btn secondary" href="{{ url_for('download_report') }}">导出报告</a>
      <a class="btn secondary" href="{{ url_for('download_candidates') }}">导出候选 CSV</a>
    </div>
  </div>
  <div class="panel">
    <h3>实时分析日志</h3>
    <div class="log" id="mainLog"><div>[系统] 平台已载入虚拟数据，等待启动流程。</div></div>
  </div>
</section>

<section class="grid two">
  <div class="panel">
    <h3>候选位点 Top 8</h3>
    <table>
      <thead><tr><th>事件</th><th>基因</th><th>HPV</th><th>风险</th><th>分数</th></tr></thead>
      <tbody>
      {% for row in rows[:8] %}
      <tr>
        <td>{{ row.event_id }}</td>
        <td><a href="{{ url_for('event_detail', event_id=row.event_id) }}">{{ row.gene }}</a></td>
        <td>{{ row.hpv_type }}</td>
        <td><span class="pill {{ row.risk_class }}">{{ row.risk_level }}</span></td>
        <td><span class="scorebar"><span style="width:{{ row.score }}%"></span></span>{{ row.score }}</td>
      </tr>
      {% endfor %}
      </tbody>
    </table>
  </div>
  <div class="panel">
    <h3>评分证据贡献</h3>
    {% for label, value, width in component_bars %}
    <div class="bar-row"><span>{{ label }}</span><div class="bar"><span data-bar="{{ width }}"></span></div><span>{{ value }}%</span></div>
    {% endfor %}
  </div>
</section>
{% endblock %}
"""


MODULE_PAGE = """
{% extends "base" %}
{% block content %}
<section class="hero">
  <h2>{{ module_title }}</h2>
  <p>{{ module_desc }}</p>
</section>
{{ module_html|safe }}
{% endblock %}
"""


DETAIL = """
{% extends "base" %}
{% block content %}
<section class="hero">
  <h2>{{ row.event_id }}：{{ row.gene }} 整合事件详情</h2>
  <p>{{ row.hpv_type }} 插入 {{ row.chrom }}:{{ row.position }}，综合评分 {{ row.score }} 分，风险等级：{{ row.risk_level }}。</p>
</section>
<section class="grid two">
  <div class="panel">
    <h3>基础信息</h3>
    <table>
      <tr><th>样本编号</th><td>{{ row.sample_id }}</td></tr>
      <tr><th>HPV 类型</th><td>{{ row.hpv_type }}</td></tr>
      <tr><th>插入位置</th><td>{{ row.chrom }}:{{ row.position }}</td></tr>
      <tr><th>候选基因</th><td>{{ row.gene }}</td></tr>
      <tr><th>位点区域</th><td>{{ row.region_cn }}</td></tr>
      <tr><th>距离 TSS</th><td>{{ row.distance_to_tss }} bp</td></tr>
      <tr><th>支持 reads</th><td>{{ row.supporting_reads }} 条</td></tr>
      <tr><th>临床分期</th><td>{{ row.clinical_stage }}</td></tr>
    </table>
  </div>
  <div class="panel">
    <h3>平台为什么认为它重要</h3>
    <div class="checklist">
      {% for reason in row.reasons %}
      <div class="check"><span>✓</span><div>{{ reason }}</div></div>
      {% endfor %}
    </div>
  </div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>评分拆解</h3>
    {% for key, value in row.components.items() %}
    <div class="bar-row"><span>{{ weights[key][0] }}</span><div class="bar"><span data-bar="{{ (value / weights[key][1] * 100)|round(0) }}"></span></div><span>{{ value }}</span></div>
    {% endfor %}
  </div>
  <div class="panel">
    <h3>多组学证据</h3>
    <table>
      <tr><th>表达 log2FC</th><td>{{ row.expression_log2fc }}</td></tr>
      <tr><th>表达 P 值</th><td>{{ row.expression_p }}</td></tr>
      <tr><th>甲基化变化</th><td>{{ row.methylation_delta }}</td></tr>
      <tr><th>ATAC 变化</th><td>{{ row.atac_delta }}</td></tr>
      <tr><th>H3K27ac 变化</th><td>{{ row.h3k27ac_delta }}</td></tr>
      <tr><th>恶性细胞状态</th><td>{{ row.malignant_score }}</td></tr>
      <tr><th>免疫逃逸状态</th><td>{{ row.immune_escape_score }}</td></tr>
    </table>
  </div>
</section>
<section class="panel">
  <h3>推荐实验验证</h3>
  <table>
    <tr><th>实验</th><th>目的</th></tr>
    <tr><td>qPCR</td><td>验证 {{ row.gene }} 在携带整合事件样本中是否表达异常。</td></tr>
    <tr><td>siRNA/shRNA</td><td>敲低 {{ row.gene }}，观察肿瘤细胞功能是否下降。</td></tr>
    <tr><td>CCK-8 / 克隆形成</td><td>检测细胞增殖。</td></tr>
    <tr><td>Transwell / 划痕</td><td>检测迁移和侵袭。</td></tr>
    <tr><td>双荧光素酶</td><td>验证启动子/增强子区域是否调控目标基因。</td></tr>
  </table>
  <div class="actions"><a class="btn secondary" href="{{ url_for('index') }}">返回首页</a></div>
</section>
{% endblock %}
"""


class DictLoader:
    def __init__(self, mapping: Dict[str, str]):
        self.mapping = mapping

    def get_source(self, environment, template):
        if template not in self.mapping:
            raise FileNotFoundError(template)
        return self.mapping[template], None, lambda: True


app.jinja_loader = DictLoader({"base": STYLE_AND_BASE, "home.html": HOME, "module.html": MODULE_PAGE, "detail.html": DETAIL})


def render_page(template: str, active: str, **context) -> str:
    return render_template_string(template, active=active, modules=MODULES, **context)


def upload_html(rows: List[Dict[str, object]]) -> str:
    return render_template_string("""
<section class="viz-grid">
  <div class="viz-tile"><div class="ring" style="--p:100" data-label="6类"></div><b>数据类型</b></div>
  <div class="viz-tile"><div class="big">32</div><span class="muted">虚拟样本</span><div class="mini"><span style="height:35%"></span><span style="height:62%"></span><span style="height:78%"></span><span style="height:48%"></span></div></div>
  <div class="viz-tile"><div class="ring" style="--p:92" data-label="92%"></div><b>自动识别率</b></div>
  <div class="viz-tile"><div class="big">0MB</div><span class="muted">真实上传占用</span><div class="mini"><span style="height:18%"></span><span style="height:28%"></span><span style="height:20%"></span><span style="height:12%"></span></div></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>数据进入队列</h3>
    <div class="dropzone">
      <h4>虚拟多组学文件</h4>
      <div class="actions" style="justify-content:center"><button onclick="simulateUpload()">模拟上传虚拟数据</button></div>
    </div>
    <div class="file-list" id="fileList">
      <div class="file-item"><b>virtual_hpv_integration_events.csv</b><span>Demo</span><span>自动生成</span></div>
    </div>
  </div>
  <div class="panel">
    <h3>上传日志</h3>
    <div class="log" id="uploadLog"><div>[系统] 等待虚拟文件进入队列。</div></div>
  </div>
</section>
<section class="panel">
  <h3>数据类型面板</h3>
  <div class="pipeline-strip">
    <div class="pipeline-node"><b>WGS</b><span class="small muted">整合定位</span></div>
    <div class="pipeline-node"><b>RNA</b><span class="small muted">表达变化</span></div>
    <div class="pipeline-node"><b>MET</b><span class="small muted">甲基化</span></div>
    <div class="pipeline-node"><b>ATAC</b><span class="small muted">开放区域</span></div>
    <div class="pipeline-node"><b>H3K27</b><span class="small muted">增强子</span></div>
    <div class="pipeline-node"><b>scRNA</b><span class="small muted">细胞状态</span></div>
    <div class="pipeline-node"><b>CLIN</b><span class="small muted">临床结局</span></div>
  </div>
</section>
""")


def qc_html(rows: List[Dict[str, object]]) -> str:
    return render_template_string("""
<section class="donut-row panel">
  {% for item in qc[:4] %}
  <div>
    <div class="ring" style="--p:{{ item.value }}" data-label="{{ item.value }}%"></div>
    <div style="text-align:center"><b>{{ item.name }}</b><br><span class="small muted">{{ item.status }}</span></div>
  </div>
  {% endfor %}
</section>
<section class="grid two">
  <div class="panel">
    <h3>质控雷达条</h3>
    {% for item in qc %}
    <div class="bar-row" style="grid-template-columns:180px 1fr 58px">
      <span>{{ item.name }}</span>
      <div class="bar"><span data-bar="{{ item.value }}"></span></div>
      <span>{{ item.status }}</span>
    </div>
    {% endfor %}
    <div class="actions"><button onclick="animateBars()">重新播放质控动画</button></div>
  </div>
  <div class="panel">
    <h3>样本质控矩阵</h3>
    <div class="matrix">
      <div class="cell"><b>样本</b></div><div class="cell"><b>WGS</b></div><div class="cell"><b>RNA</b></div><div class="cell"><b>MET</b></div><div class="cell"><b>ATAC</b></div><div class="cell"><b>CLIN</b></div>
      {% for row in rows[:6] %}
      <div class="cell">{{ row.sample_id }}</div>
      <div class="cell heat2">PASS</div><div class="cell heat2">PASS</div><div class="cell heat2">PASS</div>
      <div class="cell {{ 'heat3' if loop.index % 3 == 0 else 'heat2' }}">{{ 'WARN' if loop.index % 3 == 0 else 'PASS' }}</div>
      <div class="cell {{ 'heat3' if loop.index % 4 == 0 else 'heat2' }}">{{ 'WARN' if loop.index % 4 == 0 else 'PASS' }}</div>
      {% endfor %}
    </div>
  </div>
</section>
""", qc=qc_items(), rows=rows)


def integration_html(rows: List[Dict[str, object]]) -> str:
    return render_template_string("""
<section class="viz-grid">
  <div class="viz-tile"><div class="big">{{ rows|length }}</div><span class="muted">整合事件</span></div>
  <div class="viz-tile"><div class="big">{{ rows[:10]|sum(attribute='supporting_reads') }}</div><span class="muted">Top10 支持 reads</span></div>
  <div class="viz-tile"><div class="ring" style="--p:83" data-label="83%"></div><b>断点可信度</b></div>
  <div class="viz-tile"><div class="big">4</div><span class="muted">HPV 类型</span><div class="badge-line" style="margin-top:10px"><span>16</span><span>18</span><span>33</span><span>52</span></div></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>整合检测流水线</h3>
    <div class="timeline">
      {% for step in steps %}
      <div class="step" id="det{{ loop.index0 }}">
        <b>{{ step }}</b>
        <div class="bar"><span style="width:0%"></span></div>
        <div class="small muted" style="margin-top:8px">等待检测</div>
      </div>
      {% endfor %}
    </div>
    <div class="actions"><button onclick="runPipeline(this, ['det0','det1','det2','det3','det4','det5','det6'], 'detectLog')">模拟整合检测</button></div>
  </div>
  <div class="panel">
    <h3>检测日志</h3>
    <div class="log" id="detectLog"><div>[HIVID2-like] 等待开始扫描病毒-宿主断点。</div></div>
  </div>
</section>
<section class="panel">
  <h3>断点轨道预览</h3>
  <div class="track">
    {% for row in rows[:12] %}
    <a class="track-dot" title="{{ row.gene }} {{ row.score }}分" href="{{ url_for('event_detail', event_id=row.event_id) }}" style="left:{{ 4 + loop.index0 * 7.6 }}%; background:{{ '#d5281b' if row.score >= 80 else '#ffb81c' if row.score >= 65 else '#007f3b' }}"></a>
    {% endfor %}
  </div>
  <table class="compact-table" style="margin-top:14px">
    <thead><tr><th>事件</th><th>样本</th><th>HPV</th><th>位置</th><th>split reads</th><th>discordant reads</th><th>支持 reads</th></tr></thead>
    <tbody>
      {% for row in rows[:10] %}
      <tr><td>{{ row.event_id }}</td><td>{{ row.sample_id }}</td><td>{{ row.hpv_type }}</td><td>{{ row.chrom }}:{{ row.position }}</td><td>{{ row.split_reads }}</td><td>{{ row.discordant_reads }}</td><td>{{ row.supporting_reads }}</td></tr>
      {% endfor %}
    </tbody>
  </table>
</section>
""", rows=rows, steps=["读取 WGS 数据", "提取 HPV reads", "寻找 split reads", "寻找 discordant reads", "定位断点", "合并重复事件", "输出整合位点表"])


def annotation_html(rows: List[Dict[str, object]]) -> str:
    region_counts: Dict[str, int] = {}
    for row in rows:
        region_counts[str(row["region_cn"])] = region_counts.get(str(row["region_cn"]), 0) + 1
    max_count = max(region_counts.values()) if region_counts else 1
    hotspot_count = sum(1 for row in rows if row["hotspot"])
    cancer_count = sum(1 for row in rows if row["cancer_related"])
    hotspot_pct = round(hotspot_count / len(rows) * 100)
    cancer_pct = round(cancer_count / len(rows) * 100)
    return render_template_string("""
<section class="viz-grid">
  <div class="viz-tile"><div class="ring" style="--p:{{ hotspot_pct }}" data-label="{{ hotspot_count }}"></div><b>热点位点</b></div>
  <div class="viz-tile"><div class="ring" style="--p:{{ cancer_pct }}" data-label="{{ cancer_count }}"></div><b>癌症相关</b></div>
  <div class="viz-tile"><div class="big">{{ region_counts|length }}</div><span class="muted">区域类别</span></div>
  <div class="viz-tile"><div class="big">{{ rows[0].gene }}</div><span class="muted">最高优先级</span></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>位点区域分布</h3>
    {% for label, count in region_counts.items() %}
    <div class="bar-row"><span>{{ label }}</span><div class="bar"><span data-bar="{{ (count / max_count * 100)|round(0) }}"></span></div><span>{{ count }}</span></div>
    {% endfor %}
  </div>
  <div class="panel">
    <h3>基因组注释轨道</h3>
    <div class="track">
      {% for row in rows[:14] %}
      <a class="track-dot" title="{{ row.region_cn }} | {{ row.gene }}" href="{{ url_for('event_detail', event_id=row.event_id) }}" style="left:{{ 3 + loop.index0 * 6.7 }}%; background:{{ '#005eb8' if row.region == 'promoter' else '#00a499' if row.region == 'enhancer' else '#78be20' if row.region == 'gene_body' else '#ffb81c' }}"></a>
      {% endfor %}
    </div>
    <div class="badge-line" style="margin-top:14px">
      <span>启动子</span><span>增强子</span><span>基因内部</span><span>基因附近</span><span>基因间区</span>
    </div>
  </div>
</section>
<section class="panel">
  <h3>位点注释表</h3>
  <table>
    <thead><tr><th>事件</th><th>基因</th><th>区域</th><th>距 TSS</th><th>热点</th><th>癌症相关</th><th>详情</th></tr></thead>
    <tbody>
      {% for row in rows %}
      <tr><td>{{ row.event_id }}</td><td>{{ row.gene }}</td><td>{{ row.region_cn }}</td><td>{{ row.distance_to_tss }} bp</td><td>{{ "是" if row.hotspot else "否" }}</td><td>{{ "是" if row.cancer_related else "否" }}</td><td><a href="{{ url_for('event_detail', event_id=row.event_id) }}">查看</a></td></tr>
      {% endfor %}
    </tbody>
  </table>
</section>
""", rows=rows, region_counts=region_counts, max_count=max_count, hotspot_count=hotspot_count, cancer_count=cancer_count, hotspot_pct=hotspot_pct, cancer_pct=cancer_pct)


def multiomics_html(rows: List[Dict[str, object]]) -> str:
    top = rows[:8]
    def heat(value: float, cut1: float, cut2: float, cut3: float) -> str:
        v = abs(value)
        if v >= cut3:
            return "heat4"
        if v >= cut2:
            return "heat3"
        if v >= cut1:
            return "heat2"
        return "heat1"
    for row in top:
        row["expr_heat"] = heat(float(row["expression_log2fc"]), .5, 1.0, 2.0)
        row["meth_heat"] = heat(float(row["methylation_delta"]), .08, .15, .25)
        row["atac_heat"] = heat(float(row["atac_delta"]), .2, .4, .7)
        row["h3k_heat"] = heat(float(row["h3k27ac_delta"]), .2, .4, .7)
        row["sc_heat"] = heat(float(row["malignant_score"]), .35, .6, .85)
    expr_strong = sum(1 for row in rows if abs(float(row["expression_log2fc"])) >= 1)
    epi_strong = sum(1 for row in rows if abs(float(row["methylation_delta"])) >= .15 or float(row["atac_delta"]) >= .35 or float(row["h3k27ac_delta"]) >= .35)
    sc_strong = sum(1 for row in rows if float(row["malignant_score"]) >= .65)
    return render_template_string("""
<section class="viz-grid">
  <div class="viz-tile"><div class="ring" style="--p:{{ expr_pct }}" data-label="{{ expr_strong }}"></div><b>表达强证据</b></div>
  <div class="viz-tile"><div class="ring" style="--p:{{ epi_pct }}" data-label="{{ epi_strong }}"></div><b>表观强证据</b></div>
  <div class="viz-tile"><div class="ring" style="--p:{{ sc_pct }}" data-label="{{ sc_strong }}"></div><b>单细胞强证据</b></div>
  <div class="viz-tile"><div class="big">5</div><span class="muted">组学证据层</span><div class="mini"><span style="height:80%"></span><span style="height:68%"></span><span style="height:52%"></span><span style="height:60%"></span><span style="height:74%"></span></div></div>
</section>
<section class="panel">
  <h3>多组学证据热力矩阵</h3>
  <div class="matrix">
    <div class="cell"><b>候选基因</b></div><div class="cell"><b>表达</b></div><div class="cell"><b>甲基化</b></div><div class="cell"><b>ATAC</b></div><div class="cell"><b>H3K27ac</b></div><div class="cell"><b>单细胞</b></div>
    {% for row in top %}
      <div class="cell"><a href="{{ url_for('event_detail', event_id=row.event_id) }}">{{ row.gene }}</a></div>
      <div class="cell {{ row.expr_heat }}">{{ row.expression_log2fc }}</div>
      <div class="cell {{ row.meth_heat }}">{{ row.methylation_delta }}</div>
      <div class="cell {{ row.atac_heat }}">{{ row.atac_delta }}</div>
      <div class="cell {{ row.h3k_heat }}">{{ row.h3k27ac_delta }}</div>
      <div class="cell {{ row.sc_heat }}">{{ row.malignant_score }}</div>
    {% endfor %}
  </div>
</section>
<section class="grid three">
  <div class="panel"><h3>表达变化</h3>{% for row in top[:5] %}<div class="bar-row"><span>{{ row.gene }}</span><div class="bar"><span data-bar="{{ (row.expression_log2fc|abs / 3 * 100)|round(0) }}"></span></div><span>{{ row.expression_log2fc }}</span></div>{% endfor %}</div>
  <div class="panel"><h3>ATAC 信号</h3>{% for row in top[:5] %}<div class="bar-row"><span>{{ row.gene }}</span><div class="bar"><span data-bar="{{ (row.atac_delta / 0.8 * 100)|round(0) }}"></span></div><span>{{ row.atac_delta }}</span></div>{% endfor %}</div>
  <div class="panel"><h3>恶性细胞状态</h3>{% for row in top[:5] %}<div class="bar-row"><span>{{ row.gene }}</span><div class="bar"><span data-bar="{{ (row.malignant_score * 100)|round(0) }}"></span></div><span>{{ row.malignant_score }}</span></div>{% endfor %}</div>
</section>
""", top=top, expr_strong=expr_strong, epi_strong=epi_strong, sc_strong=sc_strong, expr_pct=round(expr_strong / len(rows) * 100), epi_pct=round(epi_strong / len(rows) * 100), sc_pct=round(sc_strong / len(rows) * 100))


def scoring_html(rows: List[Dict[str, object]]) -> str:
    top = rows[0]
    defaults = {key: weight for key, (_, weight) in WEIGHTS.items()}
    return render_template_string("""
<section class="viz-grid">
  <div class="viz-tile"><div class="ring" style="--p:{{ top.score }}" data-label="{{ top.score }}"></div><b>{{ top.gene }}</b></div>
  <div class="viz-tile"><div class="big">{{ rows|selectattr('score','ge',80)|list|length }}</div><span class="muted">高风险</span></div>
  <div class="viz-tile"><div class="big">{{ rows|selectattr('score','ge',65)|list|length }}</div><span class="muted">进入验证池</span></div>
  <div class="viz-tile"><div class="big">7</div><span class="muted">评分维度</span><div class="mini"><span style="height:70%"></span><span style="height:60%"></span><span style="height:95%"></span><span style="height:64%"></span><span style="height:72%"></span></div></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>评分维度构成</h3>
    {% for key, pair in weights.items() %}
    <div class="bar-row" style="grid-template-columns:150px 1fr 42px">
      <span>{{ pair[0] }}</span>
      <div class="bar"><span data-bar="{{ (top.components[key] / pair[1] * 100)|round(0) }}"></span></div>
      <span>{{ top.components[key] }}</span>
    </div>
    {% endfor %}
  </div>
  <div class="panel">
    <h3>动态权重演示：{{ top.gene }}</h3>
    <div class="card" style="margin-bottom:12px">
      <div class="label">重新加权后的模拟得分</div>
      <div class="value"><span id="dynamicScore" data-components='{{ top.component_json|safe }}' data-defaults='{{ defaults|tojson }}'>{{ top.score }}</span></div>
      <div class="bar"><span id="dynamicScoreBar" style="width:{{ top.score }}%"></span></div>
    </div>
    {% for key, pair in weights.items() %}
    <div class="range-row">
      <label>{{ pair[0] }}</label>
      <input type="range" min="0" max="30" value="{{ pair[1] }}" data-weight="{{ key }}">
      <span id="weightValue-{{ key }}">{{ pair[1] }}</span>
    </div>
    {% endfor %}
    <p class="small muted">答辩时可以拖动滑块，展示“不同证据权重会改变候选位点优先级”的思想。</p>
  </div>
</section>
<section class="panel">
  <h3>评分排行榜</h3>
  <table>
    <thead><tr><th>排名</th><th>事件</th><th>基因</th><th>HPV</th><th>风险</th><th>分数</th><th>详情</th></tr></thead>
    <tbody>
      {% for row in rows %}
      <tr><td>{{ loop.index }}</td><td>{{ row.event_id }}</td><td>{{ row.gene }}</td><td>{{ row.hpv_type }}</td><td><span class="pill {{ row.risk_class }}">{{ row.risk_level }}</span></td><td><span class="scorebar"><span style="width:{{ row.score }}%"></span></span>{{ row.score }}</td><td><a href="{{ url_for('event_detail', event_id=row.event_id) }}">查看</a></td></tr>
      {% endfor %}
    </tbody>
  </table>
</section>
""", rows=rows, top=top, weights=WEIGHTS, defaults=defaults)


def visualization_html(rows: List[Dict[str, object]]) -> str:
    scatter_rows = []
    for row in rows:
        x = clamp((abs(float(row["expression_log2fc"])) / 3.3) * 88 + 6)
        y = clamp(94 - (float(row["score"]) / 100) * 88)
        kind = "high" if float(row["score"]) >= 80 else "mid" if float(row["score"]) >= 65 else ""
        scatter_rows.append({**row, "x": x, "y": y, "kind": kind})
    high = sum(1 for row in rows if float(row["score"]) >= 80)
    mid_high = sum(1 for row in rows if 65 <= float(row["score"]) < 80)
    mid = sum(1 for row in rows if 45 <= float(row["score"]) < 65)
    low = len(rows) - high - mid_high - mid
    return render_template_string("""
<section class="donut-row panel">
  <div><div class="ring" style="--p:{{ (high / total * 100)|round(0) }}" data-label="{{ high }}"></div><div style="text-align:center"><b>高风险</b></div></div>
  <div><div class="ring" style="--p:{{ (mid_high / total * 100)|round(0) }}" data-label="{{ mid_high }}"></div><div style="text-align:center"><b>中高风险</b></div></div>
  <div><div class="ring" style="--p:{{ (mid / total * 100)|round(0) }}" data-label="{{ mid }}"></div><div style="text-align:center"><b>中风险</b></div></div>
  <div><div class="ring" style="--p:{{ (low / total * 100)|round(0) }}" data-label="{{ low }}"></div><div style="text-align:center"><b>低风险</b></div></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>表达变化 vs 风险评分散点图</h3>
    <div class="scatter">
      {% for row in scatter %}
      <a class="dot {{ row.kind }}" title="{{ row.gene }}: {{ row.score }}分" style="left:{{ row.x }}%; top:{{ row.y }}%" href="{{ url_for('event_detail', event_id=row.event_id) }}"></a>
      {% endfor %}
    </div>
    <p class="tooltip-note">横轴近似表示表达变化强度，纵轴越靠上表示风险评分越高。</p>
  </div>
  <div class="panel">
    <h3>染色体分布</h3>
    {% for chrom, count, width in chroms %}
    <div class="bar-row"><span>{{ chrom }}</span><div class="bar"><span data-bar="{{ width }}"></span></div><span>{{ count }}</span></div>
    {% endfor %}
  </div>
</section>
<section class="panel">
  <h3>高风险候选微型趋势</h3>
  <div class="viz-grid">
    {% for row in scatter[:4] %}
    <div class="viz-tile">
      <b>{{ row.gene }}</b><div class="big">{{ row.score }}</div>
      <div class="mini"><span style="height:{{ row.supporting_reads * 2 }}%"></span><span style="height:{{ row.malignant_score * 90 }}%"></span><span style="height:{{ row.immune_escape_score * 90 }}%"></span></div>
    </div>
    {% endfor %}
  </div>
</section>
""", scatter=scatter_rows, chroms=chrom_bars(rows), high=high, mid_high=mid_high, mid=mid, low=low, total=len(rows))


def validation_html(rows: List[Dict[str, object]]) -> str:
    return render_template_string("""
<section class="lab-grid">
  <div class="lab-card"><div class="icon">qPCR</div><b>表达验证</b><div class="bar" style="margin-top:12px"><span data-bar="92"></span></div></div>
  <div class="lab-card"><div class="icon">KD</div><b>敲低实验</b><div class="bar" style="margin-top:12px"><span data-bar="80"></span></div></div>
  <div class="lab-card"><div class="icon">CCK</div><b>增殖检测</b><div class="bar" style="margin-top:12px"><span data-bar="76"></span></div></div>
  <div class="lab-card"><div class="icon">TRW</div><b>迁移侵袭</b><div class="bar" style="margin-top:12px"><span data-bar="72"></span></div></div>
  <div class="lab-card"><div class="icon">LUC</div><b>调控验证</b><div class="bar" style="margin-top:12px"><span data-bar="68"></span></div></div>
</section>
<section class="grid two">
  <div class="panel">
    <h3>优先验证候选</h3>
    <table>
      <thead><tr><th>优先级</th><th>基因</th><th>事件</th><th>分数</th><th>建议</th></tr></thead>
      <tbody>
      {% for row in rows[:5] %}
      <tr><td>{{ loop.index }}</td><td>{{ row.gene }}</td><td>{{ row.event_id }}</td><td>{{ row.score }}</td><td>优先做 qPCR + 功能实验</td></tr>
      {% endfor %}
      </tbody>
    </table>
    <div class="actions">
      <a class="btn" href="{{ url_for('download_report') }}">导出报告</a>
      <a class="btn secondary" href="{{ url_for('download_candidates') }}">导出 CSV</a>
    </div>
  </div>
  <div class="panel">
    <h3>验证闭环</h3>
    <div class="pipeline-strip" style="grid-template-columns:repeat(5,1fr)">
      <div class="pipeline-node"><b>1</b><span class="small muted">筛选</span></div>
      <div class="pipeline-node"><b>2</b><span class="small muted">表达</span></div>
      <div class="pipeline-node"><b>3</b><span class="small muted">功能</span></div>
      <div class="pipeline-node"><b>4</b><span class="small muted">机制</span></div>
      <div class="pipeline-node"><b>5</b><span class="small muted">回填评分</span></div>
    </div>
  </div>
</section>
<section class="panel">
  <h3>导出面板</h3>
  <div class="viz-grid">
    {% for row in rows[:4] %}
    <div class="viz-tile"><b>{{ row.gene }}</b><div class="big">{{ row.score }}</div><span class="pill {{ row.risk_class }}">{{ row.risk_level }}</span></div>
    {% endfor %}
  </div>
</section>
""", rows=rows)


def module_html(module_key: str, rows: List[Dict[str, object]]) -> str:
    if module_key == "upload":
        return upload_html(rows)
    if module_key == "qc":
        return qc_html(rows)
    if module_key == "integration":
        return integration_html(rows)
    if module_key == "annotation":
        return annotation_html(rows)
    if module_key == "multiomics":
        return multiomics_html(rows)
    if module_key == "scoring":
        return scoring_html(rows)
    if module_key == "visualization":
        return visualization_html(rows)
    if module_key == "validation":
        return validation_html(rows)
    return ""


@app.route("/")
def index() -> str:
    rows = scored_rows(load_events())
    pipeline_steps = ["数据上传", "质控", "整合检测", "位点注释", "多组学整合", "智能评分", "报告输出"]
    return render_page(HOME, "home", title="HPV 整合位点智能评分平台", rows=rows, stat=stats(rows), component_bars=score_component_bars(rows), pipeline_steps=pipeline_steps)


@app.route("/module/<module_key>")
def module_page(module_key: str) -> str:
    module = next((item for item in MODULES if item[0] == module_key), None)
    if not module:
        return redirect(url_for("index"))
    rows = scored_rows(load_events())
    return render_page(MODULE_PAGE, module_key, title=module[1], module_title=module[1], module_desc=module[2], module_html=module_html(module_key, rows))


@app.route("/event/<event_id>")
def event_detail(event_id: str) -> str:
    rows = scored_rows(load_events())
    row = next((item for item in rows if item["event_id"] == event_id), None)
    if not row:
        return redirect(url_for("index"))
    return render_page(DETAIL, "scoring", title=f"{row['gene']} 详情", row=row, weights=WEIGHTS)


@app.route("/download/report")
def download_report():
    rows = scored_rows(load_events())
    path = build_report(rows)
    return send_file(path, as_attachment=True, download_name=path.name)


@app.route("/download/candidates")
def download_candidates():
    rows = [row for row in scored_rows(load_events()) if float(row["score"]) >= 65]
    path = build_candidates_csv(rows)
    return send_file(path, as_attachment=True, download_name=path.name)


@app.route("/api/status")
def api_status():
    messages = [
        "虚拟数据已载入，等待分析",
        "质控模块准备就绪",
        "HPV 整合检测队列空闲",
        "评分模型已完成初始化",
        "报告导出模块可用",
    ]
    index = int(datetime.now().timestamp()) % len(messages)
    return jsonify({"message": messages[index], "time": datetime.now().strftime("%H:%M:%S")})


@app.route("/health")
def health() -> Response:
    return Response("ok", mimetype="text/plain")


def get_lan_ip() -> str:
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as sock:
            sock.connect(("8.8.8.8", 80))
            return sock.getsockname()[0]
    except OSError:
        try:
            return socket.gethostbyname(socket.gethostname())
        except OSError:
            return "你的电脑IP"


def main() -> None:
    ensure_dirs()
    load_events()
    print("HPV 整合位点智能评分平台 2.0 已启动")
    lan_ip = get_lan_ip()
    print("本机访问：http://127.0.0.1:5001")
    print(f"局域网访问：http://{lan_ip}:5001")
    print("当前监听：0.0.0.0:5001，同一网络内其他设备可访问。")
    app.run(host="0.0.0.0", port=5001, debug=False)


if __name__ == "__main__":
    main()
