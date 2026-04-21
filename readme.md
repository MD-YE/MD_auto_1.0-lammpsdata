# CHARMM to LAMMPS 自动化建模流程

该项目提供一套自动化脚本，用于从多个 PDB 单体结构出发，通过 MATCH、PACKMOL、VMD/psfgen 和 charmm2lammps.pl 生成可直接用于 LAMMPS 分子动力学模拟的 data 文件。

## 功能概述

- **多组分支持**：可同时处理聚合物、水、离子、小分子等多种组分，各自使用不同的力场来源。
- **自动化力场合并**：智能提取并合并来自 MATCH、CHARMM 流文件 (`.str`) 以及自定义 RTF/PRM 的力场参数。
- **溶剂化盒子构建**：调用 PACKMOL 按指定数量将各组分随机填充至立方盒子中。
- **拓扑与坐标生成**：利用 VMD 的 psfgen 生成 PSF 文件，并自动将 PACKMOL 的真实坐标替换到模板 PDB 中。
- **LAMMPS 输入转换**：调用 `charmm2lammps.pl` 生成最终的 LAMMPS data 文件。

## 依赖环境

| 工具               | 用途                                   | 安装方式                                                                   |
| :----------------- | :------------------------------------- | :------------------------------------------------------------------------- |
| Perl               | 运行 MATCH.pl 和 charmm2lammps.pl      | `sudo apt install perl` (Linux) 或 Strawberry Perl (Windows)               |
| Python 3           | 运行辅助脚本 (merge_ff.py, assign_chainid.py) | 通常系统自带，需安装 `numpy` (部分脚本需要)                                  |
| PACKMOL            | 构建初始混合体系                       | `conda install -c conda-forge packmol` 或从官网下载                        |
| VMD                | 提供 psfgen 工具生成 PSF                | [官网下载](https://www.ks.uiuc.edu/Development/Download/download.cgi?PackageName=VMD) |
| MATCH              | 为有机小分子/聚合物生成 CHARMM 力场     | 需从 [MATCH 官网](https://match.structbio.vanderbilt.edu) 获取本地脚本       |
| charmm2lammps.pl   | 将 CHARMM 格式转换为 LAMMPS data        | 通常随 LAMMPS 工具包提供，或从 [LAMMPS Tools](https://github.com/lammps/lammps/tree/develop/tools/ch2lmp) 获取 |

> **注意**：所有可执行文件需位于 `PATH` 环境变量中，或直接在脚本中指定绝对路径。

## 快速开始

### 1. 准备输入文件

在项目目录下准备以下文件：
- 各组分单体的 PDB 文件（例如 `nafion.pdb`、`water.pdb`、`hydronium.pdb`）
- MATCH 本地脚本 `MATCH.pl`
- CHARMM 流文件 `toppar_water_ions.str` (如需要)
- 自定义的 RTF/PRM 文件 (如需要)
- `charmm2lammps.pl` 脚本

### 2. 配置 `job.txt`

编辑 `job.txt` 中的用户配置区，指定各组分的 PDB 文件、数量以及力场来源。

```bash
# 轨道 A：需要运行 MATCH 的有机/复杂分子
MATCH_PDBS=("nafion.pdb")
MATCH_COUNTS=(10)
MATCH_FF="top_all36_cgenff"

# 轨道 B：使用 CHARMM 流文件的组分（例如水和离子）
STR_FILES=("toppar_water_ions.str")
STR_PDBS=("water.pdb")
STR_COUNTS=(100)
STR_RESIDUES="TIP3"    # 指定需要从流文件中提取的残基名

# 轨道 C：已有自定义 RTF/PRM 的组分
CUSTOM_RTF=("my_mol.rtf")
CUSTOM_PRM=("my_mol.prm")
CUSTOM_PDBS=("my_mol.pdb")
CUSTOM_COUNTS=(5)

# 全局设置
BOX_SIZE=90.0                # 立方盒子边长 (Å)
PROJ_NAME="my_system"        # 输出项目名称
VMD_EXE="vmd"                # VMD 可执行文件路径

通过bash job.sub运行该项目。生成的体系可以通过查看rtf和prm进行检查。