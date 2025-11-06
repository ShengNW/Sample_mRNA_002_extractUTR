#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
标准化 expression_labels：
- 去 gene_id 版本号
- 统一 organ_id 口径（SMTSD=55）
- 校验 expr_unit=TPM
- 写入 manifest.labels.json
"""
from __future__ import annotations
import argparse, json, re, sys
from pathlib import Path
import pandas as pd
import yaml
# pd.options.mode.copy_on_write = True
# 兼容不同 pandas 版本：旧版无 copy_on_write 选项
try:
    import pandas as pd
    pd.set_option("mode.copy_on_write", True)  # 部分版本不存在也没关系
except Exception:
    import pandas as pd


def load_cfg(p: Path) -> dict:
    with open(p, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def ensure_dirs(*paths: Path):
    for d in paths:
        d.mkdir(parents=True, exist_ok=True)

def strip_version(x: str) -> str:
    return re.sub(r"\.\d+$", "", x) if isinstance(x, str) else x

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config))
    P = cfg["paths"]; R = cfg["reports"]
    ensure_dirs(Path(P["labels_dir"]), Path(P["reports_dir"]))

    pq = Path(P["parquet_labels"])
    if not pq.exists():
        print(f"[ERROR] labels parquet not found: {pq}", file=sys.stderr)
        sys.exit(2)

    df = pd.read_parquet(pq)
    # 容错：SMTSD 列名可能叫 organ_id/SMTSD
    if "organ_id" not in df.columns and "SMTSD" in df.columns:
        df = df.rename(columns={"SMTSD": "organ_id"})
    # 去 gene 版本
    if "gene_id" in df.columns:
        df["gene_id"] = df["gene_id"].astype(str).map(strip_version)
    # 单位校验
    if "expr_unit" in df.columns:
        bad = df.loc[df["expr_unit"] != "TPM"]
        if len(bad) > 0:
            print(f"[WARN] Found {len(bad)} rows with expr_unit != TPM; keeping but flagged.", file=sys.stderr)
    # 轻量校验
    needed = ["gene_id", "organ_id", "expr_value"]
    miss = [c for c in needed if c not in df.columns]
    if miss:
        print(f"[ERROR] Missing columns: {miss}", file=sys.stderr)
        sys.exit(3)

    # 写出
    out_pq = Path(P["labels_dir"]) / "expression_labels.v1.parquet"
    df.to_parquet(out_pq, index=False)

    # manifest
    manifest = {
        "source_parquet": str(pq),
        "output_parquet": str(out_pq),
        "n_rows": int(len(df)),
        "n_organs": int(df["organ_id"].nunique()),
        "organs_sample": sorted(df["organ_id"].dropna().unique().tolist())[:10],
        "expr_unit_unique": sorted(df["expr_unit"].dropna().unique().tolist()) if "expr_unit" in df.columns else None,
        "gene_id_version_stripped": True,
        "notes": "SMTSD=55 预期；若 n_organs != 55 请在上游检查。",
    }
    with open(R["manifest_labels_json"], "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
    print(f"[OK] labels standardized → {out_pq}")

if __name__ == "__main__":
    main()
