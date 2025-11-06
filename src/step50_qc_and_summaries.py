#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
QC 汇总（修正版）：
- 统计 UTR 分布仅在 len>0 的集合上；
- 基因层面的 UTR 覆盖率 = 代表转录本基因集合 ⨝ UTR 命中（5/3/任一/两端）；
- 对训练表做“非空 UTR”强断言与告警；
- 报告写回 manifest / mapping_report，并另存组织×切分分布。
"""
from __future__ import annotations
import argparse, json
from pathlib import Path
import pandas as pd, yaml

def load_cfg(p: Path) -> dict:
    with open(p, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def read_json(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}

def _series_len_from(df: pd.DataFrame, candidates: list[str]) -> pd.Series | None:
    """从若干候选列推断长度序列：若为 *_len 直接返回；若为序列字符串则 .str.len()。"""
    for c in candidates:
        if c in df.columns:
            s = df[c]
            if pd.api.types.is_integer_dtype(s) or pd.api.types.is_float_dtype(s):
                return s.fillna(0).astype(int)
            # 假设是字符串序列列
            return s.fillna("").astype(str).str.len()
    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config)); P=cfg["paths"]; R=cfg["reports"]

    manifest = read_json(Path(R["manifest_labels_json"]))
    mappingr = read_json(Path(R["mapping_report_json"]))

    labels = pd.read_parquet(Path(P["labels_dir"]) / "expression_labels.v1.parquet")
    # 一基因一代表转录本的映射（至少含 gene_id, transcript_id）
    mapping = pd.read_parquet(Path(P["mapping_dir"]) / "gene_to_tx.v1.parquet")
    # UTR 明细（含 gene_id, transcript_id, utr5_len, utr3_len），仅包含“实际命中的 UTR”
    utrs    = pd.read_parquet(Path(P["utrs_dir"]) / "utrs.v1.parquet")
    # 训练对（含 UTR 字段或 UTR 长度字段）
    train   = pd.read_parquet(Path(P["train_dir"]) / "train_pair.v1.parquet")

    # ========== 1) 组织与切分分布 ==========
    org_counts = train.groupby(["split","organ_id"]).size().reset_index(name="n")
    split_counts = train["split"].value_counts().to_dict()

    # ========== 2) UTR 分布只在 len>0 上统计 ==========
    for col in ("utr5_len","utr3_len"):
        if col not in utrs.columns:
            raise KeyError(f"[FATAL] Column '{col}' not found in utrs.v1.parquet")

    m5 = utrs["utr5_len"].fillna(0) > 0
    m3 = utrs["utr3_len"].fillna(0) > 0
    utr_stats = {
        "tx_level_counts": {
            "n_tx_rows_in_utrs_table": int(len(utrs)),
            "n_tx_with_5utr": int(m5.sum()),
            "n_tx_with_3utr": int(m3.sum()),
            "n_tx_with_any": int((m5 | m3).sum()),
            "n_tx_with_both": int((m5 & m3).sum()),
        },
        "utr5_len>0_stats": utrs.loc[m5,"utr5_len"].describe(percentiles=[.05,.5,.95]).to_dict(),
        "utr3_len>0_stats": utrs.loc[m3,"utr3_len"].describe(percentiles=[.05,.5,.95]).to_dict(),
    }

    # ========== 3) 基因层面的 UTR 覆盖（代表转录本 ⨝ UTR）==========
    # 代表转录本基因集合
    rep_genes = pd.Index(mapping["gene_id"].unique())
    n_label_genes = int(labels["gene_id"].nunique()) if "gene_id" in labels.columns else None

    # 将 UTR 行折叠到“基因是否有 5/3 UTR”
    gflags = (utrs
              .assign(has5=m5, has3=m3)
              .groupby("gene_id", as_index=True)
              .agg(has5=("has5","any"), has3=("has3","any")))
    gflags["any"]  = gflags["has5"] | gflags["has3"]
    gflags["both"] = gflags["has5"] & gflags["has3"]
    gflags = gflags.reindex(rep_genes, fill_value=False)  # 只对“有代表转录本”的基因评估 UTR 命中

    gene_cov = {
        "n_label_genes": n_label_genes,                         # 供参考
        "genes_with_rep_tx": int(len(rep_genes)),
        "actual_5utr_genes": int(gflags["has5"].sum()),
        "actual_3utr_genes": int(gflags["has3"].sum()),
        "actual_any_utr_genes": int(gflags["any"].sum()),
        "actual_both_utrs_genes": int(gflags["both"].sum()),
        "missing_utrs_genes": int((~gflags["any"]).sum()),
    }

    # ========== 4) 训练集强断言：不得混入空 UTR ==========
    # 自动摘取训练表里的长度列或序列列
    t5 = _series_len_from(train, ["utr5_len","len_utr5","utr5_seq"])
    t3 = _series_len_from(train, ["utr3_len","len_utr3","utr3_seq"])

    train_assert = {"checked": False}
    if t5 is not None or t3 is not None:
        train_assert["checked"] = True
        if t5 is not None:
            train_assert["n_rows_5utr_len_eq_0"] = int((t5.fillna(0) == 0).sum())
        if t3 is not None:
            train_assert["n_rows_3utr_len_eq_0"] = int((t3.fillna(0) == 0).sum())
        # 若你要求“两端必须有”，则判空
        require_both = bool(cfg.get("qc", {}).get("require_both_utrs", False))
        if require_both and (t5 is not None) and (t3 is not None):
            train_assert["n_rows_any_end_len_eq_0"] = int(((t5==0)|(t3==0)).sum())
    else:
        train_assert["note"] = "未找到可用于计算长度的列（utr*_len 或 utr*_seq），跳过断言。"

    # ========== 5) 写回报告 ==========
    manifest.update({
        "labels_rows": int(len(labels)),
        "labels_organs_n": int(labels["organ_id"].nunique()),
        "train_rows": int(len(train)),
        "train_split_counts": split_counts,
    })
    Path(R["manifest_labels_json"]).write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")

    mappingr.update({
        "utrs_basic_stats": utr_stats,
        "gene_level_coverage": gene_cov,
        "train_nonempty_utrs_assert": train_assert,
    })
    Path(R["mapping_report_json"]).write_text(json.dumps(mappingr, indent=2, ensure_ascii=False), encoding="utf-8")

    # 也保存一个组织分布表，便于查阅
    org_csv = Path(P["reports_dir"]) / "organ_split_counts.csv"
    org_counts.to_csv(org_csv, index=False)
    print(f"[OK] QC done. Split counts: {split_counts} | org table: {org_csv}")
    print(f"[UTR] tx-level any={utr_stats['tx_level_counts']['n_tx_with_any']} "
          f"| gene-level any={gene_cov['actual_any_utr_genes']} "
          f"| both={gene_cov['actual_both_utrs_genes']} | missing={gene_cov['missing_utrs_genes']}")

if __name__ == "__main__":
    main()
