# data/ — 运行数据与参考库

DeepMASS v2.1 的鉴定、SpecMatching 和解释智能体共用本目录。参考库按来源分为
**NIST 版**和**开源版**两套，分别位于 `nist/` 和 `opensource/`；程序默认使用
NIST 版。

## 数据版本

| 目录 | 来源 | 说明 |
|---|---|---|
| `nist/` | 项目原有 NIST 参考库 | 默认版本；正模式 617,302 条谱、负模式 165,491 条谱 |
| `opensource/` | GitHub v0.99.1 release | 正模式 479,728 条谱、负模式 179,431 条谱；结构库使用 release 中的 `DeepMassStructureDB-v1.1.csv` |

两个版本目录下各有 5 个文件（无损 gzip 压缩；开源版解压后与 release 原始文件一致）：

| 文件 | 说明 |
|---|---|
| `DeepMassStructureDB-v1.1.csv.gz` | 候选结构库（559,589 行） |
| `references_spectrums_positive.pickle.gz` | 正模式参考谱 |
| `references_spectrums_negative.pickle.gz` | 负模式参考谱 |
| `references_index_positive_spec2vec.bin.gz` | 正模式 HNSW 索引 |
| `references_index_negative_spec2vec.bin.gz` | 负模式 HNSW 索引 |

使用方式：

- 命令行：`--data-version nist|opensource`，或显式指定 `--data-dir data\opensource`
- 图形界面：`python -m deepmass.cli gui --data-version opensource`
- 环境变量：`DEEPMASS_DATA_VERSION=opensource`（默认 `nist`）；
  `DEEPMASS_DATA_DIR` 可直接覆盖整个数据目录

Spec2Vec 模型位于 `model/`，两套参考库共用同一组模型文件。

## 压缩与存储

- 参考谱使用 `pickle.gz`，结构库使用 `.csv.gz`；
- HNSW 索引使用 `.bin.gz`，加载时临时解压、加载后自动删除临时文件；
- 代码会透明解压，不影响数值结果；
- 参考谱不使用 SQLite 存储：实测全量场景下 SQLite 体积约为 `pickle.gz` 的
  1.8 倍，且逐行重建 `Spectrum` 对象更慢。

## 智能体背景文档

`mechanism_kb/` 仅包含由 `knowledge/skills/` 下碎片/重排技能文档构建的检索
文档：

| 路径 | 说明 |
|---|---|
| `mechanism_kb/docs.jsonl` | Agent 的 TF-IDF 检索文档（39 个 skill 分块） |
| `mechanism_kb/manifest.json` | 文档计数与来源 |

`mechanism_kb/cache/` 是本机 LLM 回答缓存，可随时删除，首次解释时会自动重建。
