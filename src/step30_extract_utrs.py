#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
针对代表转录本批量提取 5′/3′UTR 序列（大小写兼容 five_prime_UTR/three_prime_UTR），
反向互补按 strand 处理；输出序列与长度/GC。
FASTA 若为 .fa.gz，会自动解压到 tmp 并建立 .fai 索引再读取。
"""
from __future__ import annotations
import argparse, gzip, json, os, re, sys, shutil
from collections import defaultdict
from pathlib import Path
from typing import List, Tuple
import pandas as pd, yaml
from pyfaidx import Fasta  # pip install pyfaidx

def load_cfg(p: Path) -> dict:
    with open(p, "r", encoding="utf-8") as f:
        return yaml.safe_load(f)

def parse_attrs(s: str) -> dict:
    out = {}
    for k, v in re.findall(r'(\S+)\s+"([^"]*)"', s):
        out.setdefault(k, [])
        out[k].append(v)
    return {k:(v[0] if len(v)==1 else v) for k,v in out.items()}

def rc(seq: str) -> str:
    tr = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return seq.translate(tr)[::-1]

def ensure_fasta(fa_path: Path, tmp_dir: Path) -> Path:
    fa = fa_path
    if fa.suffix == ".gz":
        tmp_dir.mkdir(parents=True, exist_ok=True)
        out = tmp_dir / "reference.fa"
        if not out.exists():
            print(f"[INFO] Decompressing FASTA → {out}")
            with gzip.open(fa, "rb") as fin, open(out, "wb") as fout:
                shutil.copyfileobj(fin, fout)
        fa = out
    # 索引由 pyfaidx 自动创建 .fai
    return fa

def stream_gtf(gtf_path: Path):
    opener = gzip.open if str(gtf_path).endswith(".gz") else open
    with opener(gtf_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line or line.startswith("#"): continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9: continue
            yield parts

def gc_ratio(s: str) -> float:
    if not s: return 0.0
    s2 = s.upper()
    g = s2.count("G"); c = s2.count("C")
    return (g + c) / len(s2)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    args = ap.parse_args()
    cfg = load_cfg(Path(args.config)); P=cfg["paths"]; prm=cfg["params"]
    out_dir = Path(P["utrs_dir"]); out_dir.mkdir(parents=True, exist_ok=True)

    mapping_pq = Path(P["mapping_dir"]) / "gene_to_tx.v1.parquet"
    if not mapping_pq.exists():
        print(f"[ERROR] mapping not found: {mapping_pq}", file=sys.stderr); sys.exit(2)
    mapping = pd.read_parquet(mapping_pq)

    # 仅关注代表转录本集合
    keep_tx = set(mapping["transcript_id"].astype(str).tolist())

    # 1) 收集 UTR 片段（支持大小写变体）
    gtf = Path(P["ref_gtf_gz"])
    fcase = prm.get("feature_case_insensitive", True)
    feat5 = {"five_prime_UTR"}; feat3 = {"three_prime_UTR"}
    if fcase:
        feat5.update({"five_prime_utr", "5utr", "five_primeutr"})
        feat3.update({"three_prime_utr", "3utr", "three_primeutr"})

    utr5 = defaultdict(list)  # tid -> [(seqname, start, end, strand)]
    utr3 = defaultdict(list)
    tx2gene = {}

    for line in stream_gtf(gtf):
        seqname, source, feature, start, end, score, strand, frame, attrs_s = line
        feature_lc = feature if not fcase else feature.lower()
        attrs = parse_attrs(attrs_s)
        tid = attrs.get("transcript_id")
        gid = attrs.get("gene_id")
        if tid: tx2gene[tid] = gid
        if not tid or tid not in keep_tx: continue
        start_i, end_i = int(start), int(end)
        if (feature in feat5) or (fcase and feature_lc in feat5):
            utr5[tid].append((seqname, start_i, end_i, strand))
        elif (feature in feat3) or (fcase and feature_lc in feat3):
            utr3[tid].append((seqname, start_i, end_i, strand))

    # 2) 读取 FASTA 并抽取序列
    fa = ensure_fasta(Path(P["ref_fa_gz"]), Path(P["tmp_dir"]))
    faidx = Fasta(str(fa))  # 自动创建 .fai

    recs = []
    for tid in keep_tx:
        gid = tx2gene.get(tid)
        # 拼接 5'/3' UTR（按坐标排序）
        def build_seq(chunks: List[Tuple[str,int,int,str]]) -> str:
            if not chunks: return ""
            seqs = []
            # 保持按起止排序，随后按链向处理
            chunks_sorted = sorted(chunks, key=lambda x: (x[0], x[1], x[2]))
            # 提取并拼接
            strand = chunks_sorted[0][3] if chunks_sorted else "+"
            for chrom, s, e, _strand in chunks_sorted:
                seqs.append(str(faidx[chrom][s-1:e]))  # 1-based → 0-based
            s = "".join(seqs)
            return s if strand == "+" else rc(s)
        s5 = build_seq(utr5.get(tid, []))
        s3 = build_seq(utr3.get(tid, []))
        recs.append({
            "transcript_id": tid, "gene_id": gid,
            "utr5_seq": s5, "utr3_seq": s3,
            "utr5_len": len(s5), "utr3_len": len(s3),
            "gc_5": gc_ratio(s5), "gc_3": gc_ratio(s3),
        })

    df = pd.DataFrame.from_records(recs)
    out_pq = Path(P["utrs_dir"]) / "utrs.v1.parquet"
    df.to_parquet(out_pq, index=False)
    print(f"[OK] UTRs extracted → {out_pq} | n={len(df)}")

if __name__ == "__main__":
    main()
