# Proteval —— 蛋白质结构评价与分析工具集

一个纯 Python 实现的蛋白质结构评价与分析工具，提供结构文件解析、结构相似性评价指标
（RMSD、TM-score、GDT-TS、GDT-HA、lDDT）计算，以及二级结构判定（简化 DSSP）与
Ramachandran 二面角分析等功能。

[![Python](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](./LICENSE)

## 一、项目背景

蛋白质是生命活动的主要执行者，其功能在很大程度上取决于其三维空间结构。随着高通量测序
与结构预测（如 AlphaFold2 等深度学习模型）的飞速发展，蛋白质结构的数量正以前所未有的
速度增长。然而，无论是实验测定还是计算预测得到的结构，都**需要有客观、定量的手段来评估
其质量**——例如判断一个预测结构相对于实验参考结构有多接近、预测残基的局部构象是否合理。

本项目正是围绕这一需求，实现了结构生物信息学中最常用的几类结构评价指标与分析方法：

| 指标 | 全称 | 用途 |
|------|------|------|
| RMSD | 均方根偏差 | 衡量两结构间的整体原子距离偏差 |
| TM-score | 模板建模得分 | 长度归一化的全局拓扑相似性，取值 (0,1]，>0.5 通常认为具有相同折叠 |
| GDT-TS / GDT-HA | 全局距离测试得分 | CASP 竞赛官方采用的主要评价指标 |
| lDDT | 局部距离差异测试 | 衡量局部残基环境的保持程度，对整体平移/旋转不敏感 |
| DSSP | 二级结构判定 | 基于主链氢键判定 α 螺旋、β 折叠等 |
| Ramachandran | 二面角分析 | 通过 φ/ψ 角评估主链构象的合理性 |

这些指标与 AlphaFold2 等结构预测方法在 CASP 竞赛中的评估标准一一对应，是理解与
应用结构预测技术的基础工具。

## 二、功能特性

- **结构解析**：按标准 PDB 列宽格式解析 ATOM 记录，支持多链、多模型（取首个模型）。
- **结构叠加**：基于 SVD 的 Kabsch 算法，支持加权叠加。
- **结构相似性评价**：`RMSD`、`TM-score`、`GDT-TS`、`GDT-HA`、`lDDT`，并可一键计算全部指标。
- **二级结构判定**：基于 Kabsch-Sander 氢键能量的简化 DSSP 算法。
- **Ramachandran 分析**：计算骨架 φ/ψ 二面角、分区统计，可选输出拉氏图。
- **命令行接口**：提供 `proteval` 命令行工具，便于批处理与集成。
- **测试完备**：内置单元测试与真实样例结构（PDB 1CRN）。

## 三、设计思路

项目采用**模块化分层**设计，各模块职责单一、相互解耦：

```
proteval/
├── structure.py      # 数据模型：Structure / Chain / Residue / Atom
├── pdb.py            # PDB 文件解析
├── superposition.py  # Kabsch 最优叠加（SVD）
├── metrics.py        # 结构相似性评价指标
├── dssp.py           # 二级结构判定（氢键）
├── ramachandran.py   # 骨架二面角分析
├── cli.py            # 命令行接口
└── __main__.py       # 支持 python -m proteval
```

数据流为：`PDB 文件 → parse_pdb → Structure → 指标/分析模块 → 结果`。评价指标模块
统一以"公共残基的 Cα 坐标数组"为输入，与具体文件格式解耦，方便扩展新的指标。

## 四、技术实现

### 4.1 结构解析（`pdb.py`）

按 PDB 固定列宽格式解析 ATOM 记录（原子名、残基名、链 ID、残基序号、坐标、元素等），
对多构象（altLoc）只保留空白或 'A' 构象，对 NMR 多模型文件只取第一个 MODEL。

### 4.2 最优叠加（`superposition.py`）

采用 **Kabsch 算法**求最小化两结构间坐标差的刚体变换：

1. 将两组坐标质心对齐；
2. 计算协方差矩阵 `H = Σ wᵢ · pᵢ qᵢᵀ`；
3. 对 H 做奇异值分解 `H = U Σ Vᵀ`；
4. 旋转矩阵 `R = V diag(1,1,det(VUᵀ)) Uᵀ`（修正项保证 det(R)=+1，排除镜像反射）。

支持加权叠加，为 TM-score 的迭代加权提供基础。

### 4.3 结构相似性指标（`metrics.py`）

- **RMSD**：叠加后逐残基距离的均方根，`RMSD = √(Σdᵢ²/N)`。
- **TM-score**：使用长度归一化参数 `d0 = 1.24·∛(L−15) − 1.8`（L≤15 时取 0.5），以核函数
  `1/(1+(d/d0)²)` 为权重迭代叠加收敛后，`TM-score = Σwᵢ/L`。
- **GDT-TS / GDT-HA**：对每个距离阈值（GDT-TS 为 1/2/4/8 Å，GDT-HA 为 0.5/1/2/4 Å），
  迭代寻找并叠加最大匹配子集，统计阈值内残基比例后取平均。
- **lDDT**：以参考结构中半径 15 Å 内的残基对为单位，比较参考与模型距离，统计在
  0.5/1/2/4 Å 容差内保持一致的比例，逐残基平均后再取均值。

### 4.4 二级结构判定（`dssp.py`）

采用 **Kabsch-Sander 静电近似**计算主链氢键能量：

```
E = 0.084 × 332 × (1/r_ON + 1/r_CH − 1/r_OH − 1/r_CN)
```

当 `E < −0.5 kcal/mol` 时判定为氢键；酰胺氢 H 由前一残基 C 与当前残基 N、CA 确定的
肽平面估算。仅考虑序列上相距 |i−j| ≥ 2 的残基对，避免将相邻残基（共价肽键）误判为氢键。
随后依据 n→n+3 / n→n+4 / n→n+5 氢键模式判定螺旋（3₁₀ / α / π），通过 beta 桥聚类
成 ladder 判定 β 折叠，其余为转角或无规卷曲。

### 4.5 Ramachandran 分析（`ramachandran.py`）

由骨架原子 N、CA、C 计算 φ/ψ 二面角，并按简化的 Ramachandran 分区（α 螺旋区、
β 折叠区、左手螺旋区、不允许区）统计残基比例，可选用 matplotlib 输出拉氏图。

## 五、安装

依赖 Python 3.8+ 与 numpy：

```bash
pip install -r requirements.txt
# 或安装为可执行命令
pip install -e .
```

## 六、快速开始

```bash
# 1. 一键计算两个结构之间的全部相似性指标
python -m proteval eval examples/1CRN.pdb examples/1CRN_noisy.pdb

# 2. 二级结构判定
python -m proteval dssp examples/1CRN.pdb

# 3. Ramachandran 二面角分析（可选 --plot 输出拉氏图）
python -m proteval rama examples/1CRN.pdb --plot rama.png
```

安装后也可直接使用 `proteval` 命令：

```bash
proteval eval ref.pdb model.pdb
proteval dssp model.pdb
proteval rama model.pdb
```

在 Python 中作为库使用：

```python
from proteval import parse_pdb, evaluate, assign_secondary_structure

ref = parse_pdb("examples/1CRN.pdb")
model = parse_pdb("examples/1CRN_noisy.pdb")

print(evaluate(ref, model))
# {'n_residues': 46, 'rmsd': 3.013, 'tm_score': 0.413, ...}

ss, seq = assign_secondary_structure(ref)
print(ss)
```

## 七、应用效果

以 PDB 1CRN（牛 crambin，46 残基）为参考结构，并对其叠加高斯噪声（σ=2.0 Å）生成
扰动结构，实测结果如下：

**结构相似性评价**（`proteval eval`）：

| 指标 | 自比对（1CRN vs 1CRN） | 扰动结构（σ=2.0 Å） |
|------|:---:|:---:|
| RMSD (Å) | 0.000 | 3.013 |
| TM-score | 1.0000 | 0.4129 |
| GDT-TS | 1.0000 | 0.5326 |
| GDT-HA | 1.0000 | 0.2826 |
| lDDT | 1.0000 | 0.4704 |

可以看到：结构完全一致时各指标均为理想值；加入噪声后 RMSD 显著增大、TM-score/GDT/lDDT
均明显下降，定量反映了结构质量的退化。

**二级结构判定**（`proteval dssp`）：

```
H（α螺旋）: 24 残基 (52.2%)
E（β折叠）:  7 残基 (15.2%)
T（转角）:   4 残基 (8.7%)
C（卷曲）:  11 残基 (23.9%)
```

识别出 crambin 的两段 α 螺旋与反平行 β 折叠，与已知结构特征一致。

**Ramachandran 分析**（`proteval rama`）：

```
α螺旋区: 58.7%   β折叠区: 28.3%   左手螺旋区: 4.3%
不允许区: 4.3%   未定义: 4.3%
```

绝大多数残基落在允许区域，符合高分辨率晶体结构的特征。

## 八、目录结构

```
proteval/
├── README.md               # 项目介绍与使用说明
├── LICENSE                 # MIT 许可证
├── setup.py                # 打包配置
├── requirements.txt        # 依赖
├── .gitignore
├── proteval/               # 源码包
│   ├── __init__.py
│   ├── __main__.py
│   ├── structure.py
│   ├── pdb.py
│   ├── superposition.py
│   ├── metrics.py
│   ├── dssp.py
│   ├── ramachandran.py
│   └── cli.py
├── examples/               # 示例数据与脚本
│   ├── 1CRN.pdb
│   ├── 1CRN_noisy.pdb
│   └── make_noisy.py
└── tests/                  # 单元测试
    ├── test_metrics.py
    └── test_dssp.py
```

## 九、测试

```bash
python -m unittest discover -s tests -t . -v
# 或分别运行
python tests/test_metrics.py
python tests/test_dssp.py
```

## 十、参考文献

[1] Zhang Y, Skolnick J. TM-align: a protein structure alignment algorithm based on the TM-score[J]. Nucleic Acids Research, 2005, 33(7): 2302-2309.

[2] Kabsch W. A solution for the best rotation to relate two sets of vectors[J]. Acta Crystallographica Section A, 1976, 32(5): 922-923.

[3] Kabsch W, Sander C. Dictionary of protein secondary structure: pattern recognition of hydrogen-bonded and geometrical features[J]. Biopolymers, 1983, 22(12): 2577-2637.

[4] Mariani V, Biasini M, Barbato A, et al. lDDT: a local superposition-free score for comparing protein structures and models using distance difference tests[J]. Bioinformatics, 2013, 29(21): 2722-2728.

[5] Zemla A. LGA: a method for finding 3D similarities in protein structures[J]. Nucleic Acids Research, 2003, 31(13): 3370-3374.

[6] Ramachandran G N, Ramakrishnan C, Sasisekharan V. Stereochemistry of polypeptide chain configurations[J]. Journal of Molecular Biology, 1963, 7(1): 95-99.

## 十一、许可证

本项目采用 [MIT License](./LICENSE) 发布，欢迎使用与贡献。
