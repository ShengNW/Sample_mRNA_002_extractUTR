# train_pair.v1 概览与字段说明

- 文件：`F:\CODE\social\JianZhi\mRNA\Sample_mRNA_002_extractUTR\data_intermediate\train\train_pair.v1.parquet`
- 行数：1,033,290 | 列数：13 | 估计内存：2241.24 MB（DataFrame 展开后）
- 阈值信息（thresholds.json）：{"K": 2.0, "use_exact_others_median": false, "random_seed": 20251003, "split_fraction": {"train": 0.8, "val": 0.1, "test": 0.1}, "require_both_utrs": false, "require_any_utr": true, "notes": "若需精确“其他组织”中位数，将 config.params.use_exact_others_median 设为 true；UTR 过滤由 require_both_utrs / require_any_utr 控制。"}

## 字段/类型/缺失（完整表见 CSV）

| column          | dtype    |   nonnull |   missing |   unique |   missing_rate |
|:----------------|:---------|----------:|----------:|---------:|---------------:|
| transcript_id   | object   |   1033290 |         0 |    19135 |              0 |
| gene_id         | object   |   1033290 |         0 |    19135 |              0 |
| organ_id        | category |   1033290 |         0 |       54 |              0 |
| expr_value      | float64  |   1033290 |         0 |   828027 |              0 |
| utr5_seq        | object   |   1033290 |         0 |    18929 |              0 |
| utr3_seq        | object   |   1033290 |         0 |    18733 |              0 |
| utr5_len        | int64    |   1033290 |         0 |     1086 |              0 |
| utr3_len        | int64    |   1033290 |         0 |     5348 |              0 |
| gc_5            | float64  |   1033290 |         0 |     8078 |              0 |
| gc_3            | float64  |   1033290 |         0 |    16326 |              0 |
| label_cls       | int8     |   1033290 |         0 |        2 |              0 |
| label_reg_log1p | float64  |   1033290 |         0 |   828027 |              0 |
| split           | category |   1033290 |         0 |        3 |              0 |

## 抽样（head 10）

| transcript_id   | gene_id         | organ_id                            |   expr_value | utr5_seq                                             | utr3_seq                                               |   utr5_len |   utr3_len |   gc_5 |     gc_3 |   label_cls |   label_reg_log1p | split   |
|:----------------|:----------------|:------------------------------------|-------------:|:-----------------------------------------------------|:-------------------------------------------------------|-----------:|-----------:|-------:|---------:|------------:|------------------:|:--------|
| ENST00000641515 | ENSG00000186092 | Adipose - Subcutaneous              |    0.0753986 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0726914 | train   |
| ENST00000641515 | ENSG00000186092 | Muscle - Skeletal                   |    0.111834  | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.106011  | train   |
| ENST00000641515 | ENSG00000186092 | Artery - Tibial                     |    0.0645058 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0625107 | train   |
| ENST00000641515 | ENSG00000186092 | Artery - Coronary                   |    0.0584332 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0567897 | train   |
| ENST00000641515 | ENSG00000186092 | Heart - Atrial Appendage            |    0.151019  | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.140648  | train   |
| ENST00000641515 | ENSG00000186092 | Adipose - Visceral (Omentum)        |    0.0667509 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0646175 | train   |
| ENST00000641515 | ENSG00000186092 | Uterus                              |    0.0416655 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0408209 | train   |
| ENST00000641515 | ENSG00000186092 | Vagina                              |    0.0539253 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0525216 | train   |
| ENST00000641515 | ENSG00000186092 | Breast - Mammary Tissue             |    0.0676165 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0654286 | train   |
| ENST00000641515 | ENSG00000186092 | Skin - Not Sun Exposed (Suprapubic) |    0.0825536 | CCCAGATCTCTTCAGTTTTT...TGCTGTAGTCTCTTCCAGTT (len=60) | ATCTTATATAACTGTGAGAT...AACTCTTTTTTCAAAAAAAC (len=1577) |         60 |       1577 |    0.4 | 0.316424 |           0 |         0.0793227 | train   |

## 随机抽样（10 行）

| transcript_id   | gene_id         | organ_id                         |   expr_value | utr5_seq                                              | utr3_seq                                               |   utr5_len |   utr3_len |     gc_5 |     gc_3 |   label_cls |   label_reg_log1p | split   |
|:----------------|:----------------|:---------------------------------|-------------:|:------------------------------------------------------|:-------------------------------------------------------|-----------:|-----------:|---------:|---------:|------------:|------------------:|:--------|
| ENST00000309539 | ENSG00000173391 | Cervix - Ectocervix              |     0.211642 | AGTTTGTTGAAGTTCGTGAC...TTCTTAGCTTGAATTTGGAA (len=55)  | ATTTGAAGGCTCTGGAAGAA...CTGTGAACATTTGTGTACAA (len=1579) |         55 |       1579 | 0.381818 | 0.367321 |           0 |          0.191976 | val     |
| ENST00000280886 | ENSG00000151240 | Brain - Amygdala                 |     9.01134  | CTCGGTGCGGTTCCGCCGGG...GGGCGCGGCGCCCGCGGAGC (len=90)  | TCTCGTCTCTTGGCTTCCAT...TCTAAATATATTTGTTCACA (len=3124) |         90 |       3124 | 0.788889 | 0.400448 |           0 |          2.30372  | val     |
| ENST00000612156 | ENSG00000153531 | Small Intestine - Terminal Ileum |     1.14532  | CAAAGGCCAGGACGCTCCGC...AAGAGGAGCTGCCTCCTGGG (len=51)  | GGCCCCGAGTACACACCGTG...ATAAAATACCTTTCCCATTA (len=3767) |         51 |       3767 | 0.666667 | 0.564109 |           0 |          0.763289 | train   |
| ENST00000614341 | ENSG00000182040 | Pituitary                        |     0.123665 | AGATGTCTTGGTAGTCGCGG...CCCCGTCCACTTCGGGCGCC (len=182) | CCGGGGGCTCCTCTCCCCAG...TGTTCTCTATCAGTATCGTA (len=1990) |        182 |       1990 | 0.752747 | 0.601508 |           1 |          0.116596 | train   |
| ENST00000408888 | ENSG00000188739 | Pancreas                         |     0.624819 | AGTCTGGGAGTCTTTGGAGTAAGA                              | CAACCAGGAACTGCTTTTTC...AACCTCTGCTCTTAACCTTA (len=530)  |         24 |        530 | 0.458333 | 0.462264 |           0 |          0.485396 | test    |
| ENST00000369209 | ENSG00000165868 | Brain - Cerebellar Hemisphere    |    28.1785   | AGACACGGCCCGAGCGCCGC...CGGTCCGGGGCTGCGCGACC (len=97)  | CCCTCCCGCCCCGCTGCCTG...AAGCAAAACTCTGAATCTCA (len=3589) |         97 |       3589 | 0.804124 | 0.430203 |           0 |          3.37343  | train   |
| ENST00000447146 | ENSG00000102103 | Bladder                          |    63.7676   | CAGTTACTTTCAGGCTCGGG...TGGTCTGTCTGCTATCAGCT (len=171) | AGCTTCGGCCTCCCTGGCCC...TCTGGTGATCCTGCCCACCA (len=59)   |        171 |         59 | 0.561404 | 0.542373 |           0 |          4.17081  | train   |
| ENST00000254963 | ENSG00000132622 | Adrenal Gland                    |     6.01971  | AGGGCCGGGCGCACGTCGAG...GAGCTACAGGGCCTGCAAGG (len=127) | GGGCGCGCCGGCGCGGTGCC...ACATTTATGCTCAAGGGGAA (len=945)  |        127 |        945 | 0.787402 | 0.591534 |           0 |          1.94872  | train   |
| ENST00000566780 | ENSG00000186153 | Adipose - Visceral (Omentum)     |     4.59011  | GCAGTGCGCAGGCGTGAGCG...AGGTGCCTCCACAGTCAGCC (len=125) | GTGGAGCTCAGAGCGGATGG...AAGAACATGCTTGAATATCA (len=871)  |        125 |        871 | 0.728    | 0.467279 |           0 |          1.721    | train   |
| ENST00000370626 | ENSG00000119986 | Brain - Caudate (basal ganglia)  |    14.5195   | ATACCTGGCTAGGGCCGAGG...CTTCAGTGTGAGCATCCACA (len=486) | TCCAGGGAAAGAGCCAGGAA...AATAAAAACATTTGCATCAA (len=445)  |        486 |        445 | 0.652263 | 0.492135 |           0 |          2.7421   | test    |

## Split 分布

| split   |      n |    ratio |
|:--------|-------:|---------:|
| train   | 826794 | 0.800157 |
| test    | 105732 | 0.102326 |
| val     | 100764 | 0.097518 |

## 组织 × Split 分布（计数）

| organ_id                                  |   test |   train |   val |   TOTAL |
|:------------------------------------------|-------:|--------:|------:|--------:|
| Adipose - Subcutaneous                    |   1958 |   15311 |  1866 |   19135 |
| Adipose - Visceral (Omentum)              |   1958 |   15311 |  1866 |   19135 |
| Adrenal Gland                             |   1958 |   15311 |  1866 |   19135 |
| Artery - Aorta                            |   1958 |   15311 |  1866 |   19135 |
| Artery - Coronary                         |   1958 |   15311 |  1866 |   19135 |
| Artery - Tibial                           |   1958 |   15311 |  1866 |   19135 |
| Bladder                                   |   1958 |   15311 |  1866 |   19135 |
| Brain - Amygdala                          |   1958 |   15311 |  1866 |   19135 |
| Brain - Anterior cingulate cortex (BA24)  |   1958 |   15311 |  1866 |   19135 |
| Brain - Caudate (basal ganglia)           |   1958 |   15311 |  1866 |   19135 |
| Brain - Cerebellar Hemisphere             |   1958 |   15311 |  1866 |   19135 |
| Brain - Cerebellum                        |   1958 |   15311 |  1866 |   19135 |
| Brain - Cortex                            |   1958 |   15311 |  1866 |   19135 |
| Brain - Frontal Cortex (BA9)              |   1958 |   15311 |  1866 |   19135 |
| Brain - Hippocampus                       |   1958 |   15311 |  1866 |   19135 |
| Brain - Hypothalamus                      |   1958 |   15311 |  1866 |   19135 |
| Brain - Nucleus accumbens (basal ganglia) |   1958 |   15311 |  1866 |   19135 |
| Brain - Putamen (basal ganglia)           |   1958 |   15311 |  1866 |   19135 |
| Brain - Spinal cord (cervical c-1)        |   1958 |   15311 |  1866 |   19135 |
| Brain - Substantia nigra                  |   1958 |   15311 |  1866 |   19135 |
| Breast - Mammary Tissue                   |   1958 |   15311 |  1866 |   19135 |
| Cells - Cultured fibroblasts              |   1958 |   15311 |  1866 |   19135 |
| Cells - EBV-transformed lymphocytes       |   1958 |   15311 |  1866 |   19135 |
| Cervix - Ectocervix                       |   1958 |   15311 |  1866 |   19135 |
| Cervix - Endocervix                       |   1958 |   15311 |  1866 |   19135 |
| Colon - Sigmoid                           |   1958 |   15311 |  1866 |   19135 |
| Colon - Transverse                        |   1958 |   15311 |  1866 |   19135 |
| Esophagus - Gastroesophageal Junction     |   1958 |   15311 |  1866 |   19135 |
| Esophagus - Mucosa                        |   1958 |   15311 |  1866 |   19135 |
| Esophagus - Muscularis                    |   1958 |   15311 |  1866 |   19135 |

## 标签占比
### 总体

|   label |      n |    ratio |
|--------:|-------:|---------:|
|       0 | 856010 | 0.828432 |
|       1 | 177280 | 0.171568 |

### 按 Split

| split   |    neg |    pos |   TOTAL |   neg_ratio |   pos_ratio |
|:--------|-------:|-------:|--------:|------------:|------------:|
| test    |  87824 |  17908 |  105732 |    0.830628 |    0.169372 |
| train   | 684880 | 141914 |  826794 |    0.828356 |    0.171644 |
| val     |  83306 |  17458 |  100764 |    0.826744 |    0.173256 |

## 表达与回归标签分布（describe）

|       |       expr_value |   label_reg_log1p |
|:------|-----------------:|------------------:|
| count |      1.03329e+06 |       1.03329e+06 |
| mean  |     31.4714      |       2.00015     |
| std   |    412.607       |       1.55611     |
| min   |      0           |       0           |
| 5%    |      0.00828323  |       0.00824911  |
| 25%   |      0.59401     |       0.466253    |
| 50%   |      6.29936     |       1.98779     |
| 75%   |     21.945       |       3.1331      |
| 95%   |     97.8505      |       4.59361     |
| max   | 283074           |      12.5535      |

## UTR 长度与 GC 概览

**len>0 的长度统计：**

|       |     utr5_len>0 |      utr3_len>0 |
|:------|---------------:|----------------:|
| count |    1.02924e+06 |     1.02011e+06 |
| mean  |  200.602       |  1788.34        |
| std   |  217.07        |  2108.28        |
| min   |    1           |     1           |
| 5%    |   22           |    95           |
| 25%   |   67           |   396           |
| 50%   |  135           |  1086           |
| 75%   |  257           |  2434           |
| 95%   |  593.05        |  5718           |
| max   | 3561           | 32870           |

**GC 比例统计：**

|       |        gc_5 |        gc_3 |
|:------|------------:|------------:|
| count | 1.03329e+06 | 1.03329e+06 |
| mean  | 0.635143    | 0.433137    |
| std   | 0.12623     | 0.113651    |
| min   | 0           | 0           |
| 5%    | 0.421446    | 0.288018    |
| 25%   | 0.556452    | 0.353015    |
| 50%   | 0.644068    | 0.422222    |
| 75%   | 0.727273    | 0.517241    |
| 95%   | 0.818182    | 0.614035    |
| max   | 1           | 1           |

## Sanity Check
- 长度字段与序列真实长度不一致的行数：{'utr5_len_mismatch_rows': 0, 'utr3_len_mismatch_rows': 0}