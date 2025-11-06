#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
将 gene-level 标签对齐到代表 transcript，合成 (transcript_id, organ_id) 训练对；
生成二分类标签与分组切分(split)。
- 二分类：TPM >= median(其他组织) * K；默认用全体中位数近似（可切换为精确版本）。
- 切分：按 gene_id 哈希分桶，避免泄漏。
- 可选：根据 params.require_both_utrs / params.require_any_utr 过滤零长度 UTR，避免空序列进入训练。
"""
from __future__ import annotations
import argparse, hashlib, json, math, sys
from pathlib import Path
import numpy as np, pandas as pd, yaml

def load_cfg(p: Path) -> dict:
    with open(p, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def stable_hash01(text: str) -> float:
    h = hashlib.md5(text.encode("utf-8")).hexdigest()
    # 取前15位转整数再归一化，稳定可复现
    return (int(h[:15], 16) % (10**12)) / (10**12 - 1)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config)); P=cfg["paths"]; R=cfg["reports"]; prm=cfg["params"]

    labels = pd.read_parquet(Path(P["labels_dir"]) / "expression_labels.v1.parquet")
    mapping = pd.read_parquet(Path(P["mapping_dir"]) / "gene_to_tx.v1.parquet")
    utrs    = pd.read_parquet(Path(P["utrs_dir"]) / "utrs.v1.parquet")

    # gene→tx 对齐
    #lab = labels.merge(mapping, on="gene_id", how="inner")  # 丢弃无代表转录本的基因
    # 改为：给右表（mapping）加一个明确后缀，然后把它提升为标准列名
    lab = labels.merge(mapping, on="gene_id", how="inner", suffixes=("", "_map"))

    # 一律采用 mapping 侧的代表转录本 ID
    if "transcript_id_map" in lab.columns:
        lab["transcript_id"] = lab["transcript_id_map"]
        lab = lab.drop(
            columns=[c for c in ["transcript_id_map", "transcript_id_x", "transcript_id_y"] if c in lab.columns])

    assert "transcript_id" in lab.columns, f"lab columns: {list(lab.columns)}"

    df = lab.merge(utrs, on=["gene_id", "transcript_id"], how="inner")
    assert "transcript_id" in lab.columns, f"lab columns: {list(lab.columns)}"

    # === 新增：可选过滤零长度 UTR，避免空序列混入训练对 ===
    require_both = bool(prm.get("require_both_utrs", False))  # 默认 False
    require_any  = bool(prm.get("require_any_utr", True))     # 默认 True
    if require_both:
        df = df[(df["utr5_len"] > 0) & (df["utr3_len"] > 0)]
    elif require_any:
        df = df[(df["utr5_len"] > 0) | (df["utr3_len"] > 0)]
    # else: 不过滤，保持现有行为

    # 二分类标签
    K = float(prm.get("K", 2.0))
    use_exact = bool(prm.get("use_exact_others_median", False))

    if use_exact:
        # 逐 gene 精确计算“其他组织中位数”
        def label_block(g: pd.DataFrame) -> pd.DataFrame:
            vals = g["expr_value"].values
            organs = g["organ_id"].values
            out = []
            for i in range(len(g)):
                others = np.delete(vals, i)
                med = float(np.median(others)) if len(others) else 0.0
                out.append(med)
            g = g.copy()
            g["median_others"] = out
            g["label_cls"] = (g["expr_value"] >= (g["median_others"] * K)).astype(np.int8)
            return g
        df = (df.sort_values(["gene_id","organ_id"])
                .groupby("gene_id", group_keys=False).apply(label_block))
    else:
        # 以全体中位数近似其他中位数（55 组织场景差异极小）
        med_all = (df.groupby("gene_id", as_index=False)["expr_value"]
                     .median().rename(columns={"expr_value": "median_all"}))
        df = df.merge(med_all, on="gene_id", how="left")
        df["label_cls"] = (df["expr_value"] >= (df["median_all"] * K)).astype(np.int8)

    # 回归标签（可选）
    df["label_reg_log1p"] = np.log1p(df["expr_value"])

    # 切分：按 gene_id 哈希
    seed = int(prm.get("random_seed", 20251003))
    # （seed 不参与 md5，但保留在阈值文档）
    frac = prm.get("split", {"train":0.8, "val":0.1, "test":0.1})
    thr_train = frac["train"]
    thr_val   = thr_train + frac["val"]

    ugenes = df["gene_id"].unique()
    gid2u = {g: stable_hash01(g) for g in ugenes}
    u = df["gene_id"].map(gid2u)
    df["split"] = np.where(u < thr_train, "train",
                    np.where(u < thr_val, "val", "test"))

    # 最终字段
    keep_cols = ["transcript_id","gene_id","organ_id","expr_value",
                 "utr5_seq","utr3_seq","utr5_len","utr3_len","gc_5","gc_3",
                 "label_cls","label_reg_log1p","split"]
    out = df[keep_cols].copy()

    out_pq = Path(P["train_dir"]) / "train_pair.v1.parquet"
    Path(P["train_dir"]).mkdir(parents=True, exist_ok=True)
    out.to_parquet(out_pq, index=False)

    # thresholds.json（记录口径）
    thresholds = {
        "K": K,
        "use_exact_others_median": use_exact,
        "random_seed": seed,
        "split_fraction": frac,
        # 记录本次 UTR 过滤开关，便于审计与复现
        "require_both_utrs": require_both,
        "require_any_utr": require_any,
        "notes": (
            "若需精确“其他组织”中位数，将 config.params.use_exact_others_median 设为 true；"
            "UTR 过滤由 require_both_utrs / require_any_utr 控制。"
        )
    }
    with open(R["thresholds_json"], "w", encoding="utf-8") as f:
        json.dump(thresholds, f, indent=2, ensure_ascii=False)

    print(f"[OK] train pairs → {out_pq} | rows={len(out)} | splits={out['split'].value_counts().to_dict()}")

if __name__ == "__main__":
    main()
