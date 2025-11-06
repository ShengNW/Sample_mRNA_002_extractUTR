#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
基因→代表转录本映射（优先 MANE_Select → Ensembl_canonical → 兜底最长CDS）
并输出 coverage 报告。
GTF 可直接读取 .gz；仅解析必要字段。
"""
from __future__ import annotations
import argparse, gzip, json, re, sys
from collections import defaultdict, Counter
from pathlib import Path
import pandas as pd, yaml

TAG_PRIOR = ("MANE_Select", "Ensembl_canonical")

def load_cfg(p: Path) -> dict:
    with open(p, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def parse_attrs(attr_str: str) -> dict:
    # GTF attributes: key "value"; key "value"; ...
    out = {}
    for m in re.finditer(r'(\S+)\s+"([^"]*)"', attr_str):
        k, v = m.group(1), m.group(2)
        out.setdefault(k, [])
        out[k].append(v)
    return {k:(v[0] if len(v)==1 else v) for k,v in out.items()}

def stream_gtf(gtf_path: Path):
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line or line.startswith("#"): continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9: continue
            yield {
                "seqname": parts[0], "source": parts[1], "feature": parts[2],
                "start": int(parts[3]), "end": int(parts[4]),
                "score": parts[5], "strand": parts[6], "frame": parts[7],
                "attrs": parse_attrs(parts[8]),
            }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config)); P=cfg["paths"]; R=cfg["reports"]; prm=cfg["params"]
    Path(P["mapping_dir"]).mkdir(parents=True, exist_ok=True)
    Path(P["reports_dir"]).mkdir(parents=True, exist_ok=True)

    priority = tuple(prm.get("mapping_priority", list(TAG_PRIOR)))
    fallback = prm.get("fallback_rule", "longest_cds")

    # 1) 收集 transcript 基本信息与 tag
    tx2gene = {}
    gene2txs = defaultdict(set)
    tx_tags = defaultdict(set)
    tx_biotype = {}
    # CDS 长度累积（用于兜底）
    cds_len = Counter()

    gtf = Path(P["ref_gtf_gz"])
    if not gtf.exists():
        print(f"[ERROR] GTF not found: {gtf}", file=sys.stderr); sys.exit(2)

    for row in stream_gtf(gtf):
        feat = row["feature"]
        attrs = row["attrs"]
        gid = attrs.get("gene_id"); tid = attrs.get("transcript_id")
        if feat == "transcript" and gid and tid:
            tx2gene[tid] = gid
            gene2txs[gid].add(tid)
            # tags 可能多值
            tags = attrs.get("tag")
            if isinstance(tags, list):
                for t in tags: tx_tags[tid].add(t)
            elif isinstance(tags, str):
                tx_tags[tid].add(tags)
            tb = attrs.get("transcript_biotype") or attrs.get("gene_biotype")
            if isinstance(tb, list): tb = tb[0]
            tx_biotype[tid] = tb
        elif feat == "CDS" and tid:
            cds_len[tid] += (row["end"] - row["start"] + 1)

    # 2) 代表转录本选择
    chosen = {}
    rule_used = {}
    for gid, txs in gene2txs.items():
        # 2.1 优先标签
        selected = None
        for key in priority:
            cand = [t for t in txs if key in tx_tags.get(t, set())]
            if cand:
                # 若多个，优先 protein_coding，其次最长 CDS
                pc = [t for t in cand if (tx_biotype.get(t) == "protein_coding")]
                pool = pc if pc else cand
                selected = max(pool, key=lambda t: cds_len.get(t, 0))
                rule_used[gid] = key
                break
        # 2.2 兜底
        if not selected:
            if fallback == "longest_utr3":
                # 需要在 step30 里统计；此处暂用 CDS 近似兜底
                selected = max(txs, key=lambda t: cds_len.get(t, 0))
            else:  # longest_cds
                selected = max(txs, key=lambda t: cds_len.get(t, 0))
            rule_used[gid] = "fallback_longest_cds"
        chosen[gid] = selected

    df = pd.DataFrame({"gene_id": list(chosen.keys()), "transcript_id": list(chosen.values()),
                       "rule_used": [rule_used[g] for g in chosen.keys()]})

    # ✅ step20：将映射结果限定到 labels 基因集（写 parquet 之前）
    labels_pq = Path(P["labels_dir"]) / "expression_labels.v1.parquet"
    gset = (pd.read_parquet(labels_pq, columns=["gene_id"])["gene_id"].unique().tolist()
            if labels_pq.exists() else None)
    if gset is not None:
        df = df[df["gene_id"].isin(set(gset))].reset_index(drop=True)

    out_pq = Path(P["mapping_dir"]) / "gene_to_tx.v1.parquet"
    df.to_parquet(out_pq, index=False)

    # 覆盖率统计（与 labels 中出现的 gene_id 交叉）
    labels_pq = Path(P["labels_dir"]) / "expression_labels.v1.parquet"
    cov = {}
    if labels_pq.exists():
        gset = pd.read_parquet(labels_pq, columns=["gene_id"])["gene_id"].unique().tolist()
        covered = sum(1 for g in gset if g in chosen)
        cov = {
            "n_genes_in_labels": len(gset),
            "n_genes_mapped": covered,
            "coverage_rate": (covered / len(gset)) if gset else None
        }

    counts = Counter(df["rule_used"].tolist())
    report = {
        "mapping_priority": list(priority),
        "fallback": fallback,
        "counts_by_rule": dict(counts),
        "n_genes_mapped_total": int(len(df)),
        **({"coverage_vs_labels": cov} if cov else {})
    }
    with open(R["mapping_report_json"], "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False)

    print(f"[OK] gene→tx mapping → {out_pq} | rules: {counts}")

if __name__ == "__main__":
    main()
