# -*- coding: utf-8 -*-
"""蛋白质结构数据模型。"""

from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np

# 三字母 -> 单字母氨基酸缩写
AA3_TO_AA1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


@dataclass
class Atom:
    """单个原子的名称、元素与三维坐标。"""

    name: str
    element: str
    coord: np.ndarray  # shape (3,)


@dataclass
class Residue:
    """一个氨基酸残基，包含其组成原子。"""

    name: str          # 三字母缩写，如 "THR"
    seq_id: int        # PDB 残基序号
    atoms: Dict[str, Atom] = field(default_factory=dict)

    def atom(self, name: str) -> Optional[Atom]:
        return self.atoms.get(name)

    def one_letter(self) -> str:
        return AA3_TO_AA1.get(self.name.upper(), "X")


@dataclass
class Chain:
    """一条多肽链。"""

    chain_id: str
    residues: List[Residue] = field(default_factory=list)


@dataclass
class Structure:
    """蛋白质三维结构。"""

    name: str
    chains: List[Chain] = field(default_factory=list)

    def residues(self) -> List[Residue]:
        """展平所有链上的残基。"""
        return [r for c in self.chains for r in c.residues]

    def sequence(self) -> str:
        """返回单字母序列（按链拼接）。"""
        return "".join(r.one_letter() for r in self.residues())

    def ca_coords(self) -> Optional[np.ndarray]:
        """返回所有残基的 Cα 坐标 (N, 3)。"""
        coords = []
        for r in self.residues():
            a = r.atom("CA")
            if a is None:
                return None
            coords.append(a.coord)
        return np.array(coords) if coords else None

    def backbone_coords(self, names=("N", "CA", "C", "O")) -> Dict[str, np.ndarray]:
        """返回每个骨架原子名的坐标数组 (N, 3)，缺失原子以 NaN 填充。"""
        residues = self.residues()
        result = {}
        for name in names:
            arr = np.full((len(residues), 3), np.nan)
            for i, r in enumerate(residues):
                a = r.atom(name)
                if a is not None:
                    arr[i] = a.coord
            result[name] = arr
        return result
