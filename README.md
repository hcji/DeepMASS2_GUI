# DeepMASS v2.1

**English** | [简体中文](#简体中文)

## English

DeepMASS is a cross-platform software tool for metabolite annotation. It uses deep-learning-based semantic similarity analysis of mass spectral language to predict structurally related metabolites for unknown compounds, providing chemical-space context that helps rank candidate structures retrieved from molecular structure databases.

DeepMASS v2.1 is the new version of the original DeepMASS desktop release (v2.0 / v0.99.1). It preserves the original identification behavior while adding mechanism-based scoring, SpecMatching, and a local mechanism explanation agent.

Video demo: [DeepMASS demo video](https://github.com/hcji/DeepMASS2_GUI/assets/17610691/16589373-3c8f-4e85-9e7b-41310dfb34b2)

### News

- [10/2024] Using DeepMASS, we made a web UI interface, check it out! [Website](http://218.245.102.112/)
- [12/2026] DeepMASS v2.1 introduces mechanism-based scoring (Mechanism mode).

### Installation

1. Install [Anaconda](https://www.anaconda.com/) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html).
2. Download or clone this repository and enter the project directory.
3. Create and activate the environment:

```bat
conda env create -f environment.yml
conda activate DeepMASS
```

Alternatively, create a Python 3.10 environment and install the dependencies:

```bat
conda create -n DeepMASS python=3.10
conda activate DeepMASS
pip install -r requirements.txt
```

4. Data and models:
   - Reference data are stored in `data/` in two versions: NIST and open-source. See [`docs/DATA.md`](docs/DATA.md).
   - Spec2Vec models are stored in `model/`. See [`docs/MODEL.md`](docs/MODEL.md).
   - The local LLM model is optional; without it, deterministic explanation drafts are still available.

### Launch

Desktop GUI:

```bat
python DeepMASS.py
```

Or launch through the CLI module:

```bat
python -m deepmass.cli gui
```

Common options:

```bat
python -m deepmass.cli gui --theme dark
python -m deepmass.cli gui --lang zh
python -m deepmass.cli gui --data-version opensource
```

Command line:

```bat
:: Compound identification (Mechanism by default)
python -m deepmass.cli identify --input examples\all_casmi\all_casmi.mgf --output out\identify

:: Original algorithm
python -m deepmass.cli identify --input examples\all_casmi\all_casmi.mgf --output out\legacy --legacy

:: SpecMatching
python -m deepmass.cli specmatching --input examples\all_casmi\all_casmi.mgf --output out\specmatching

:: Mechanism explanation
python -m deepmass.cli explain --input examples\all_casmi\all_casmi.mgf --output out\explain.json
```

### Windows installer

Download `DeepMASS_Setup_v2.1.0.exe` from the [v2.1.0 release](https://github.com/hcji/DeepMASS2_GUI/releases/tag/v2.1.0) and run the installer. It installs DeepMASS for the current user and creates Start Menu and desktop shortcuts.

On first launch, the installed `DeepMASS.exe` automatically downloads the required data files (open-source reference library) and Spec2Vec model files from the GitHub release, and the optional local LLM from its original host. A progress dialog is shown, with resume and retry support. No Python environment is required. You can also pre-place `data/` and `model/` next to the executable or set `DEEPMASS_HOME`, `DEEPMASS_DATA_DIR`, or `DEEPMASS_MODEL_DIR`.

The default sample spectrum is CASMI `challenge_2`.

To rebuild the executable and setup installer:

```bat
python scripts\build_exe.py
python scripts\build_installer.py
```

(`build_installer.py` requires Inno Setup 6.)

### Data Preparation

Raw LC-MS/MS data must first be processed into DeepMASS-compatible MSP or MGF files using one of the supported preprocessing workflows: MZmine, XCMS, or MS-DIAL. Each spectrum should include `PRECURSOR_MZ` and `IONMODE` (required), and optionally `COMPOUND_NAME`, `ADDUCT` (defaults: `[M+H]+` for positive, `[M-H]-` for negative), and `FORMULA` to improve candidate ranking. See the [DeepMASS handbook](http://deepmass.cn/handbooks.html) for detailed workflows and input format specifications.

### Evaluation results

Top-k and MRR on CASMI and Anticancer (missing results or absent ground truth count as errors):

| Method | CASMI top-1 | CASMI top-5 | CASMI top-10 | CASMI MRR | Anticancer top-1 | Anticancer top-5 | Anticancer top-10 | Anticancer MRR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SIRIUS (v.5.8.1) | 0.4749 | 0.6012 | 0.6573 | 0.5386 | 0.3846 | 0.6731 | 0.7308 | 0.5146 |
| MS-Finder (v.3.52) | 0.3527 | 0.5731 | 0.6653 | 0.4466 | 0.0769 | 0.3205 | 0.4423 | 0.1753 |
| MetFrag (v.2.6.1) | 0.4309 | 0.6794 | 0.7295 | 0.5391 | 0.1282 | 0.3846 | 0.5769 | 0.2648 |
| CFM-ID (v.4.0) | 0.4329 | 0.6373 | 0.7054 | 0.5316 | 0.1731 | 0.4231 | 0.5962 | 0.2987 |
| DeepMASS v2.0 (NIST) | 0.5772 | **0.7415** | **0.7956** | 0.6536 | **0.4744** | **0.7308** | **0.7756** | **0.5889** |
| DeepMASS v2.0 (Public) | 0.5210 | 0.7255 | 0.7776 | 0.6135 | 0.3590 | 0.6859 | 0.7372 | 0.5019 |
| **DeepMASS v2.1 (NIST)** | **0.5832** | **0.7415** | 0.7916 | **0.6537** | 0.4295 | 0.7179 | 0.7692 | 0.5584 |
| DeepMASS v2.1 (Public) | 0.5251 | 0.7315 | 0.7816 | 0.6180 | 0.4038 | 0.7051 | **0.7756** | 0.5405 |

- The NIST version outperforms the open-source version on both CASMI (top-1 0.5832 vs 0.5251) and Anticancer (0.4295 vs 0.4038).
- On CASMI, v2.1 (NIST) outperforms v2.0; on Anticancer, v2.1 (NIST) is lower than v2.0.
- Combined data are saved in `eval_runs/version_comparison.csv` and `eval_runs/version_comparison.json`.

### Citations

1. Jiang S, Yang Q, Xiong Z, Li K, Dai Q, Su M, Lyu Y, Peng Y, Du R, Yan J, Ji H. **DeepMASS v.2: An enhanced deep learning platform for large-scale discovery and structural annotation of unknown plant metabolites.** *Plant Communications*. 2026;7(9):101976. doi:[10.1016/j.xplc.2026.101976](https://doi.org/10.1016/j.xplc.2026.101976)
2. Yang Q, Ji H, Xu Z, Li Y, Wang P, Sun J, Fan X, Zhang H, Lu H, Zhang Z. **Ultra-fast and accurate electron ionization mass spectrum matching for compound identification with million-scale in-silico library.** *Nature Communications*. 2023;14(1):3722. doi:[10.1038/s41467-023-39279-7](https://doi.org/10.1038/s41467-023-39279-7)

### Documentation

- [`docs/DATA.md`](docs/DATA.md): data versions and storage
- [`docs/MODEL.md`](docs/MODEL.md): model assets
- [`docs/EVALUATION_CASMI_ANTICANCER.md`](docs/EVALUATION_CASMI_ANTICANCER.md): evaluation details
- [`docs/VERIFICATION.md`](docs/VERIFICATION.md): verification records
- [`docs/THIRD_PARTY_NOTICES.md`](docs/THIRD_PARTY_NOTICES.md): third-party notices

### Contact

Ji Hongchao  
E-mail: ji.hongchao@foxmail.com  
ORCID: https://orcid.org/0000-0002-7364-0741  
WeChat Official Account: Chemocoder

### License

GNU Affero General Public License v3.0 (AGPL-3.0), see [`LICENSE`](LICENSE).

---

## 简体中文

DeepMASS 是一款跨平台的质谱代谢物注释软件，通过质谱语言的语义相似度分析实现基于深度学习的代谢物注释，预测未知化合物的结构相关代谢物，并利用化学空间信息辅助分子结构数据库候选的排序。

DeepMASS v2.1 是原 DeepMASS 桌面版（v2.0 / v0.99.1）的新版本，在保留原有鉴定结果的基础上增加了机制打分、SpecMatching 谱图匹配和本地机理解释智能体。

演示视频：[DeepMASS 演示视频](https://github.com/hcji/DeepMASS2_GUI/assets/17610691/16589373-3c8f-4e85-9e7b-41310dfb34b2)

### 新闻

- [10/2024] 基于 DeepMASS 构建了网页版界面，欢迎体验：[Website](http://218.245.102.112/)
- [12/2026] DeepMASS v2.1 新增基于机制的候选打分（Mechanism 模式）。

### 安装

1. 安装 [Anaconda](https://www.anaconda.com/) 或 [Miniconda](https://docs.conda.io/en/latest/miniconda.html)。
2. 获取本项目源码并进入项目目录。
3. 创建并激活运行环境：

```bat
conda env create -f environment.yml
conda activate DeepMASS
```

也可以手动创建 Python 3.10 环境后安装依赖：

```bat
conda create -n DeepMASS python=3.10
conda activate DeepMASS
pip install -r requirements.txt
```

4. 数据与模型：
   - 参考数据位于 `data/`，包含 NIST 版和开源版两套参考库，详见 [`docs/DATA.md`](docs/DATA.md)；
   - Spec2Vec 模型位于 `model/`，所需文件见 [`docs/MODEL.md`](docs/MODEL.md)；
   - 本地 LLM 模型为可选组件，不存在时仍可使用确定性解释草稿。

### 启动

桌面界面：

```bat
python DeepMASS.py
```

或通过模块启动：

```bat
python -m deepmass.cli gui
```

常用选项：

```bat
python -m deepmass.cli gui --theme dark
python -m deepmass.cli gui --lang zh
python -m deepmass.cli gui --data-version opensource
```

命令行：

```bat
:: 化合物鉴定（默认 Mechanism）
python -m deepmass.cli identify --input examples\all_casmi\all_casmi.mgf --output out\identify

:: 原始算法
python -m deepmass.cli identify --input examples\all_casmi\all_casmi.mgf --output out\legacy --legacy

:: SpecMatching 谱图匹配
python -m deepmass.cli specmatching --input examples\all_casmi\all_casmi.mgf --output out\specmatching

:: 机理解释
python -m deepmass.cli explain --input examples\all_casmi\all_casmi.mgf --output out\explain.json
```

### Windows 安装包

从 [v2.1.0 release](https://github.com/hcji/DeepMASS2_GUI/releases/tag/v2.1.0) 下载 `DeepMASS_Setup_v2.1.0.exe` 并运行安装程序。安装包会为当前用户安装 DeepMASS，并创建开始菜单和桌面快捷方式。

首次启动时，安装后的 `DeepMASS.exe` 会自动从 GitHub release 下载所需的数据文件（开源版参考库）和 Spec2Vec 模型文件，并从原始地址下载可选的本地 LLM；下载过程显示进度窗口并支持断点续传和重试。无需 Python 环境即可运行。也可以将 `data/` 和 `model/` 目录预先放在可执行文件同级目录，或设置 `DEEPMASS_HOME`、`DEEPMASS_DATA_DIR`、`DEEPMASS_MODEL_DIR`。

默认示例谱图为 CASMI 的 `challenge_2`。

重新打包可执行文件和安装包：

```bat
python scripts\build_exe.py
python scripts\build_installer.py
```

（`build_installer.py` 需要 Inno Setup 6。）

### 数据准备

原始 LC-MS/MS 数据需要先通过 MZmine、XCMS 或 MS-DIAL 等预处理流程转换为 DeepMASS 兼容的 MSP 或 MGF 文件。每条谱图应包含 `PRECURSOR_MZ` 和 `IONMODE`（必需），可选 `COMPOUND_NAME`、`ADDUCT`（默认正离子 `[M+H]+`、负离子 `[M-H]-`）以及 `FORMULA`（有助于提高候选排序准确度）。详细流程和输入格式见 [DeepMASS 手册](http://deepmass.cn/handbooks.html)。

### 评测结果

CASMI 与 Anticancer 数据集上各方法的 top-k 与 MRR 如下（空结果或真值缺失计错）：

| 方法 | CASMI top-1 | CASMI top-5 | CASMI top-10 | CASMI MRR | Anticancer top-1 | Anticancer top-5 | Anticancer top-10 | Anticancer MRR |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SIRIUS (v.5.8.1) | 0.4749 | 0.6012 | 0.6573 | 0.5386 | 0.3846 | 0.6731 | 0.7308 | 0.5146 |
| MS-Finder (v.3.52) | 0.3527 | 0.5731 | 0.6653 | 0.4466 | 0.0769 | 0.3205 | 0.4423 | 0.1753 |
| MetFrag (v.2.6.1) | 0.4309 | 0.6794 | 0.7295 | 0.5391 | 0.1282 | 0.3846 | 0.5769 | 0.2648 |
| CFM-ID (v.4.0) | 0.4329 | 0.6373 | 0.7054 | 0.5316 | 0.1731 | 0.4231 | 0.5962 | 0.2987 |
| DeepMASS v2.0（NIST） | 0.5772 | **0.7415** | **0.7956** | 0.6536 | **0.4744** | **0.7308** | **0.7756** | **0.5889** |
| DeepMASS v2.0（Public） | 0.5210 | 0.7255 | 0.7776 | 0.6135 | 0.3590 | 0.6859 | 0.7372 | 0.5019 |
| **DeepMASS v2.1（NIST）** | **0.5832** | **0.7415** | 0.7916 | **0.6537** | 0.4295 | 0.7179 | 0.7692 | 0.5584 |
| DeepMASS v2.1（Public） | 0.5251 | 0.7315 | 0.7816 | 0.6180 | 0.4038 | 0.7051 | **0.7756** | 0.5405 |

- NIST 版在 CASMI（top-1 0.5832 对 0.5251）和 Anticancer（0.4295 对 0.4038）上均优于开源版。
- CASMI 上 v2.1（NIST）优于 v2.0；Anticancer 上 v2.1（NIST）低于 v2.0。
- 合并数据保存在 `eval_runs/version_comparison.csv` 与 `eval_runs/version_comparison.json`。

### 引用

1. Jiang S, Yang Q, Xiong Z, Li K, Dai Q, Su M, Lyu Y, Peng Y, Du R, Yan J, Ji H. **DeepMASS v.2: An enhanced deep learning platform for large-scale discovery and structural annotation of unknown plant metabolites.** *Plant Communications*. 2026;7(9):101976. doi:[10.1016/j.xplc.2026.101976](https://doi.org/10.1016/j.xplc.2026.101976)
2. Yang Q, Ji H, Xu Z, Li Y, Wang P, Sun J, Fan X, Zhang H, Lu H, Zhang Z. **Ultra-fast and accurate electron ionization mass spectrum matching for compound identification with million-scale in-silico library.** *Nature Communications*. 2023;14(1):3722. doi:[10.1038/s41467-023-39279-7](https://doi.org/10.1038/s41467-023-39279-7)

### 文档

- [`docs/DATA.md`](docs/DATA.md)：数据版本与存储说明
- [`docs/MODEL.md`](docs/MODEL.md)：模型文件说明
- [`docs/EVALUATION_CASMI_ANTICANCER.md`](docs/EVALUATION_CASMI_ANTICANCER.md)：评测细节
- [`docs/VERIFICATION.md`](docs/VERIFICATION.md)：验证记录
- [`docs/THIRD_PARTY_NOTICES.md`](docs/THIRD_PARTY_NOTICES.md)：第三方许可

### 联系

Ji Hongchao  
E-mail: ji.hongchao@foxmail.com  
ORCID: https://orcid.org/0000-0002-7364-0741  
WeChat 公众号：Chemocoder

### 许可

GNU Affero 通用公共许可证 v3.0（AGPL-3.0），见 [`LICENSE`](LICENSE)。
