# CASMI / Anticancer 同口径评测

日期：2026-12-12；数据版本对比更新：2026-12-15

> **最新数据版本对比（2026-12-15）**
>
> 当前项目参考库已分为 `data/nist/`（NIST 版，沿用原文件）和
> `data/opensource/`（开源版，取自 DeepMASS v0.99.1 release）。
> 使用当前默认 Fragmine-Mechanism 重新评测：
>
> | 数据集 | v2.1（NIST）top-1 / top-5 / top-10 / MRR | v2.1（开源版）top-1 / top-5 / top-10 / MRR |
> |---|---|---|
> | CASMI (499) | 0.5832 / 0.7415 / 0.7916 / 0.6537 | 0.5251 / 0.7315 / 0.7816 / 0.6180 |
> | Anticancer (156) | 0.4295 / 0.7179 / 0.7692 / 0.5584 | 0.4038 / 0.7051 / 0.7756 / 0.5405 |
>
> 与历史软件及 v2.0 合并的完整表格见 [`README.md`](../README.md) 的「评测结果」一节和
> [`eval_runs/version_comparison.csv`](../eval_runs/version_comparison.csv)。下文第 2–5 节保留早期历史 frozen 及等价性
> 实验记录；其中 "F data" 即当前 `data/nist/`，"开源版数据" 即当前
> `data/opensource/`。

日期：2026-12-12

## 1. 数据与口径

输入数据：

```
Example\CASMI\all_casmi.mgf         499 spectra
Example\CASMI\ranking_result.csv    499 labels
Example\Anticancer\export.mgf       156 spectra
Example\Anticancer\ranking_result.csv 156 labels
```

统一评测协议：

- 真值取 `True Inchikey2D` 前 14 位；
- 每个 challenge 一个 CSV；按该系统的主分数（`Consensus Score`）稳定降序排序；
- 真值不在候选表中或表为空，计为错误（rank = ∞）；
- top-k = 全部标签中 rank ≤ k 的比例；另报“真值在候选中”子集；
- MRR 使用 `1/rank`，错误计 0；
- 不使用查询的真实分子式/结构生成候选，所有系统均按自身流程检索。

三套实现：

| 系统 | 代码 | data/model |
|---|---|---|
| Original GUI | v2.0 原始 core | `data/nist` / `model`（NIST 参考库） |
| Migrated legacy | DeepMASS v2.1 默认模式 | 同上 |
| Migrated mechanism | DeepMASS v2.1 `--mechanism` | 同上 |
| DeepMASS（开源版） | 开源版资源（机制打分） | `data/opensource` / `model`（v0.99.1） |
| Migrated mechanism (开源版数据) | DeepMASS v2.1 `--mechanism --data-version opensource` | `data/opensource` / `model` |

`DeepMASS base` 行由同一批 开源版结果的 `Base DeepMASS_raw` 还原为
`0.3×Formula + 0.7×(Base raw / max(Base raw))`，与 原始 upstream 排序语义一致。

## 2. 主结果（全部标签，缺失/空结果计错）

### CASMI（499）

| 系统 | top-1 | top-5 | top-10 | MRR |
|---|---:|---:|---:|---:|
| Original GUI | 0.5711 | 0.7375 | 0.7876 | 0.6470 |
| Migrated legacy | 0.5711 | 0.7375 | 0.7876 | 0.6470 |
| **Migrated mechanism (F data)** | **0.5892** | **0.7475** | **0.7936** | **0.6621** |
| DeepMASS base (开源版数据) | 0.5110 | 0.7255 | 0.7715 | 0.6096 |
| DeepMASS mechanism (开源版数据) | 0.5431 | 0.7375 | 0.7816 | 0.6320 |
| Migrated mechanism (开源版数据) | 0.5431 | 0.7375 | 0.7816 | 0.6320 |

真值在候选中（455）：

| 系统 | top-1 | top-5 | top-10 | MRR |
|---|---:|---:|---:|---:|
| Original GUI / Migrated legacy | 0.6264 | 0.8088 | 0.8637 | 0.7095 |
| **Migrated mechanism (F data)** | **0.6462** | **0.8198** | **0.8703** | **0.7261** |
| DeepMASS base (开源版数据) | 0.5604 | 0.7956 | 0.8462 | 0.6685 |
| DeepMASS mechanism (开源版数据) | 0.5956 | 0.8088 | 0.8571 | 0.6932 |
| Migrated mechanism (开源版数据) | 0.5956 | 0.8088 | 0.8571 | 0.6932 |

### Anticancer（156）

| 系统 | top-1 | top-5 | top-10 | MRR |
|---|---:|---:|---:|---:|
| Original GUI | **0.4744** | **0.7308** | **0.7756** | **0.5889** |
| Migrated legacy | **0.4744** | **0.7308** | **0.7756** | **0.5889** |
| Migrated mechanism (F data) | 0.4103 | 0.7179 | 0.7756 | 0.5486 |
| DeepMASS base (开源版数据) | 0.4231 | 0.6859 | 0.7372 | 0.5494 |
| DeepMASS mechanism (开源版数据) | 0.3974 | 0.6731 | 0.7564 | 0.5219 |
| Migrated mechanism (开源版数据) | 0.4038 | 0.6859 | 0.7692 | 0.5315 |

真值在候选中（GUI 154 / 开源版 152）：

| 系统 | top-1 | top-5 | top-10 | MRR |
|---|---:|---:|---:|---:|
| Original GUI / Migrated legacy | **0.4805** | **0.7403** | **0.7857** | **0.5965** |
| Migrated mechanism (F data) | 0.4156 | 0.7273 | 0.7857 | 0.5557 |
| DeepMASS base (开源版数据) | 0.4342 | 0.7039 | 0.7566 | 0.5639 |
| DeepMASS mechanism (开源版数据) | 0.4079 | 0.6908 | 0.7763 | 0.5356 |
| Migrated mechanism (开源版数据) | 0.4091 | 0.6948 | 0.7792 | 0.5384 |

### Fragmine 机制（替代 Mechanism 默认变量集，不使用挖掘/类比证据）

Fragmine 使用结构碎片和机制证据：top-150 理论碎片给出 cosine / IDF / observed
fraction；同一批碎片再给出命名丢失覆盖、参考峰一致性、骨架加权的参考丢失支持/
惩罚。乘子为：

```
M = 1
  + 0.10·frag_score
  + 0.15·r_loss
  + 0.10·r_agree
  + 0.05·r_scaffold_support
  − 0.025·r_scaffold_penalty
```

- `frag_score` 的三个子视图权重取整数比 `6 : 2 : 1`；
- 所有 `r_*` 项都使用与 `frag_score` 相同的 top-150 Fragmine 预测碎片；
- `r_loss`：命名丢失 + 候选结构单元 + 候选实际预测出产物离子；
- `r_agree`：查询/参考共享峰中被候选碎片解释的比例；
- `r_scaffold_support/penalty`：参考丢失类别一致性按候选-参考 Murcko 骨架
  相似度加权；
- 权重在 NIST26 dev 上用查询级 5 折 CV 微调；不使用统计挖掘表，不做
  analogue 传播和 evidence 合并。

| 数据集 | 方案 | top-1 | top-5 | top-10 | MRR |
|---|---|---:|---:|---:|---:|
| CASMI（499） | 历史 frozen | **0.5892** | **0.7475** | **0.7936** | **0.6621** |
|  | Fragmine-only | 0.5731 | 0.7355 | 0.7776 | 0.6501 |
|  | **Fragmine-Mechanism** | 0.5832 | 0.7415 | 0.7916 | 0.6537 |
| Anticancer（156） | 历史 frozen | 0.3974 | 0.7179 | 0.7756 | 0.5421 |
|  | Fragmine-only | **0.4615** | **0.7308** | **0.7821** | **0.5801** |
|  | **Fragmine-Mechanism** | 0.4295 | 0.7179 | 0.7692 | 0.5584 |

加入机制证据后，CASMI 从 fragmine-only 的 0.5731 回到 0.5832（距 frozen
−0.6 pp），Anticancer 保持 +3.2 pp 的 top-1 增益。dev 平衡子集（188 个有效
查询）上，fragmine-only top-1 0.6170，Fragmine-Mechanism 0.6383。

说明：本表的 frozen 列由同一批运行结果重排得到，用于控制候选列表和并列排序；
Anticancer 与第 2 节历史运行相差 1 个 challenge（top-1 −0.6 pp），属于已知的
并列排序波动。项目只保留 Legacy 与 Mechanism 两种模式。

### 更简单的替代方案（A/B/C，实测）

同一批候选列表上比较：

- **A**：用 `reference_consistency` 已计算但原实现丢弃的 `agree` 替换 0.05 项
  （不新增权重）；一对一匹配版本（A2）与历史覆盖/精确率在这些数据上完全相同；
- **B**：冻结排序，只对完全并列的候选按 observed fraction / agree / p 值破平；
- **C**：用碎片命中的超几何富集 `-log10(p)` 替换 0.20 的 fragment precision。

| 数据集 | 方案 | top-1 | top-5 | top-10 | MRR |
|---|---|---:|---:|---:|---:|
| CASMI (499) | frozen | **0.5892** | **0.7475** | 0.7936 | **0.6621** |
|  | A agree | 0.5832 | 0.7475 | 0.7956 | 0.6586 |
|  | B 并列破平 | 0.5892 | 0.7475 | 0.7936 | 0.6621 |
|  | C p-value | 0.5792 | 0.7375 | **0.7976** | 0.6575 |
| Anticancer (156) | frozen | 0.4038 | 0.7179 | 0.7756 | 0.5454 |
|  | A agree | 0.4103 | 0.7179 | 0.7885 | 0.5485 |
|  | B 并列破平 | 0.4038 | 0.7179 | 0.7756 | 0.5454 |
|  | C p-value | **0.4231** | 0.7179 | **0.7885** | **0.5536** |

NIST26 dev 平衡子集（100 正 + 100 负，仅用于方向性比较）：frozen 0.5930，
A 0.5829，C 0.5879，B 0.5930。

配对 bootstrap（2000 次）显示所有 A/C 与 frozen 的差异都不显著：

| 数据集 | 方案 | Δtop-1 | 95% CI | Δtop-5 | 95% CI |
|---|---|---|---:|---|---:|
| CASMI | C p-value | -1.0 pp | [-2.4, +0.2] pp | -1.0 pp | [-2.2, +0.2] pp |
| CASMI | A agree | -0.6 pp | [-1.6, +0.4] pp | 0.0 pp | [-0.6, +0.6] pp |
| Anticancer | C p-value | +1.9 pp | [-1.9, +6.4] pp | 0.0 pp | [-3.2, +3.2] pp |
| Anticancer | A agree | +0.6 pp | [-3.2, +4.5] pp | 0.0 pp | [-1.9, +1.9] pp |

结论：A/B/C 没有稳定优于冻结分。A2（一对一匹配）和 B（并列破平）在这些数据上
与 frozen 完全相同；C 在 Anticancer 上有正收益但在 CASMI 上回退，CI 跨 0。
因此不引入新权重或新默认行为，`Mechanism` 继续使用冻结分；Fragmine 仅作为
可复现的实验模式保留。

## 3. 等价性证据

**原始 GUI vs 迁移版 legacy：**

- CASMI：**499/499 CSV 逐字节一致**
- Anticancer：**156/156 CSV 逐字节一致**
- 两边都按原子序数顺序求 CDK 主同位素质量、关闭 PubChem，因此比较的是同一确定性路径。

**迁移版 mechanism vs DeepMASS（同一 开源版数据/model）：**

- CASMI：495 个非空 challenge 的 rank **495/495 完全一致**，top-1/5/10、MRR 完全相同；
- Anticancer：153 个共同非空 challenge 的 rank **153/153 完全一致**；
- Anticancer 总数差异来自候选过滤策略：F 的 `refine_compound_list` 保留含 `.` 的盐/混合物 SMILES，开源版 会丢弃。因此迁移版在 `challenge_15` / `challenge_76` 各多找到 1–2 个候选，真值可检出数 154 vs 开源版 的 152。这是“基座代码差异”，不是机制打分差异。

## 4. 配对 bootstrap（2000 次，同一批 challenge）

| 数据集 | 对比 | top-1 delta | 95% CI | top-5 delta | top-10 delta |
|---|---|---:|---|---:|---:|
| CASMI | GUI → Migrated mechanism | +0.0180 | [-0.0060, +0.0421] | +0.0100 | +0.0060 |
| CASMI | 开源版 base → 开源版 mechanism | +0.0321 | [+0.0040, +0.0601] | +0.0120 | +0.0100 |
| Anticancer | GUI → Migrated mechanism | -0.0641 | [-0.1218, -0.0064] | -0.0128 | 0.0000 |
| Anticancer | 开源版 base → 开源版 mechanism | -0.0256 | [-0.0833, +0.0321] | -0.0128 | +0.0192 |

解读：

- CASMI 上机制项在两个系统都是正收益；迁移版的 +1.8 pp 的 95% CI 跨 0，开源版 的 +3.2 pp CI 不跨 0。
- Anticancer 上迁移版 top-1 的 -6.4 pp CI 不跨 0，是实质下降；开源版 的 -2.6 pp CI 跨 0，更接近中性。

## 5. 结论

1. **重构没有改变原功能**：legacy 模式与 GUI 在 499+156 上逐字节一致，排序指标完全相同。
2. **CASMI 上机制打分为正收益**：迁移版 mechanism 的 top-1 从 0.5711 提升到 **0.5892**（+1.8 pp，95% CI [-0.6, +4.2] pp，尚不显著），top-5/top-10/MRR 也均提升；同一机制在 开源版 上把 top-1 从 0.5110 提升到 0.5431（+3.2 pp，95% CI [+0.4, +6.0] pp，显著）。
3. **Anticancer 上机制打分偏保守/有害**：迁移版 mechanism top-1 0.4103，低于 GUI 0.4744；开源版 mechanism 0.3974 也低于其 base 0.4231。与 开源版 README 中“天然产物库上机制项基本中性、top-5 略降”的结论一致。
4. **参考库影响大于机制项**：开源版/开源版 重建的 data/model 在 CASMI/Anticancer 上都低于 NIST 资源（CASMI base 0.5110 vs GUI 0.5711；Anticancer base 0.4231 vs 0.4744）。迁移版默认使用 `data/nist`，因此在 CASMI 上取得最高分；切换到 `data/opensource` 后与 开源版结果逐 rank 对齐。
5. `ranking_result.csv` 中的历史 `DeepMASS Ranking`（CASMI 0.5772/0.7415/0.7956）与新跑的 GUI（0.5711/0.7375/0.7876）有轻微差异，说明历史结果来自更早的资源/运行；本报告中所有系统统一使用**新跑**结果。

## 6. 产物与复现

精简后只保留汇总结果：

```
eval_runs/metrics_summary.csv
eval_runs/metrics_summary.json
```

每个 challenge 的原始 CSV 和并行分片在评测完成后已删除（可由下面命令重建）。
报告中的所有数字都来自汇总文件。

复现命令：

```bat
:: 原 GUI（并行）
python -I scripts\identify_parallel_legacy.py --input ...\CASMI\all_casmi.mgf ^
  --output eval_runs\gui_casmi --workers 8
python -I scripts\identify_parallel_legacy.py --input ...\Anticancer\export.mgf ^
  --output eval_runs\gui_anticancer --workers 4

:: 迁移版 legacy / mechanism（并行）
python -I scripts\identify_parallel.py --input ...\CASMI\all_casmi.mgf ^
  --output eval_runs\migrated_legacy_casmi --workers 8 --legacy
python -I scripts\identify_parallel.py --input ...\CASMI\all_casmi.mgf ^
  --output eval_runs\migrated_mechanism_casmi --workers 8
:: Anticancer 同理，--workers 4

:: DeepMASS（按 polarity 分片并行，输出到 eval_runs\casmi_parts / anticancer_parts）
python 开源版资源目录\deepmass.cli --task identify --input part_i.mgf ^
  --output eval_runs\d3_casmi --data-dir 开源版资源目录\data --model-dir 开源版资源目录\model

:: 汇总
python scripts\summarize_evaluation.py
```

原始 challenge 指标可重新生成：

```bat
python scripts\evaluate_rankings.py --results eval_runs\migrated_mechanism_casmi ^
  --labels ...\CASMI\ranking_result.csv --score-column "Consensus Score"
```
