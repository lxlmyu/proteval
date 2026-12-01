# -*- coding: utf-8 -*-
"""Proteval —— 蛋白质结构评价与分析工具集。

提供蛋白质结构文件的解析，以及结构相似性评价指标（RMSD、TM-score、GDT-TS、
GDT-HA、lDDT）与结构分析功能（二级结构判定、Ramachandran 二面角分析）的计算。
"""

from .pdb import parse_pdb
from .metrics import rmsd, tm_score, gdt_ts, gdt_ha, lddt, evaluate
from .dssp import assign_secondary_structure
from .ramachandran import ramachandran_angles

__version__ = "0.1.0"
__all__ = [
    "parse_pdb",
    "rmsd",
    "tm_score",
    "gdt_ts",
    "gdt_ha",
    "lddt",
    "evaluate",
    "assign_secondary_structure",
    "ramachandran_angles",
]
