#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
QC 汇总：更新 manifest/mapping 报告，输出组织/切分分布、UTR 长度分布等。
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

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config)); P=cfg["paths"]; R=cfg["reports"]

    manifest = read_json(Path(R["manifest_labels_json"]))
    mappingr = read_json(Path(R["mapping_report_json"]))

    labels = pd.read_parquet(Path(P["labels_dir"]) / "expression_labels.v1.parquet")
    mapping = pd.read_parquet(Path(P["mapping_dir"]) / "gene_to_tx.v1.parquet")
    utrs    = pd.read_parquet(Path(P["utrs_dir"]) / "utrs.v1.parquet")
    train   = pd.read_parquet(Path(P["train_dir"]) / "train_pair.v1.parquet")

    # 组织与切分分布
    org_counts = train.groupby(["split","organ_id"]).size().reset_index(name="n")
    split_counts = train["split"].value_counts().to_dict()

    # UTR 长度分布
    utr_stats = {
        "utr5_len": utrs["utr5_len"].describe(percentiles=[.05,.5,.95]).to_dict(),
        "utr3_len": utrs["utr3_len"].describe(percentiles=[.05,.5,.95]).to_dict(),
        "missing_utr5": int((utrs["utr5_len"]==0).sum()),
        "missing_utr3": int((utrs["utr3_len"]==0).sum()),
    }

    manifest.update({
        "labels_rows": int(len(labels)),
        "labels_organs_n": int(labels["organ_id"].nunique()),
        "train_rows": int(len(train)),
        "train_split_counts": split_counts,
    })
    Path(R["manifest_labels_json"]).write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")

    mappingr.update({
        "utrs_basic_stats": utr_stats,
        "n_transcripts_with_utrs": int(len(utrs)),
    })
    Path(R["mapping_report_json"]).write_text(json.dumps(mappingr, indent=2, ensure_ascii=False), encoding="utf-8")

    # 也保存一个组织分布表，便于查阅
    org_csv = Path(P["reports_dir"]) / "organ_split_counts.csv"
    org_counts.to_csv(org_csv, index=False)
    print(f"[OK] QC done. Split counts: {split_counts} | org table: {org_csv}")

if __name__ == "__main__":
    main()
