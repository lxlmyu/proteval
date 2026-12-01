# -*- coding: utf-8 -*-
"""PDB 文件解析。

按照 PDB 固定列宽格式解析 ATOM 记录，构建 Structure 对象。
"""

from typing import Optional

import numpy as np

from .structure import Atom, Chain, Residue, Structure


def _derive_element(atom_name: str) -> str:
    """由原子名推断元素符号（去除前导数字，如 '1HG1' -> 'H'）。"""
    name = atom_name.strip()
    if not name:
        return ""
    c = name[0]
    if c.isdigit() and len(name) > 1:
        c = name[1]
    return c.upper()


def parse_pdb(path: str, name: Optional[str] = None) -> Structure:
    """解析 PDB 文件，返回 Structure 对象。

    仅解析标准氨基酸的 ATOM 记录；对 NMR 多模型文件仅取第一个 MODEL；
    对同一原子的多个构象（altLoc）仅保留空白或 'A' 构象。
    """
    structure = Structure(name=name or path)
    chains = {}
    seen_model = False

    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            record = line[0:6].strip()
            if record == "MODEL":
                seen_model = True
                continue
            if record == "ENDMDL":
                break  # 只取第一个模型
            if record != "ATOM":
                continue

            atom_serial = line[6:11].strip()
            atom_name = line[12:16].strip()
            alt_loc = line[16:17].strip()
            res_name = line[17:20].strip()
            chain_id = line[21:22].strip() or " "
            res_seq = line[22:26].strip()
            x = line[30:38].strip()
            y = line[38:46].strip()
            z = line[46:54].strip()
            element = line[76:78].strip()

            if not (atom_serial and res_name and res_seq and x and y and z):
                continue
            if alt_loc not in ("", "A"):
                continue
            if not element:
                element = _derive_element(atom_name)

            try:
                coord = np.array([float(x), float(y), float(z)])
                seq_id = int(res_seq)
            except ValueError:
                continue

            if chain_id not in chains:
                chains[chain_id] = Chain(chain_id=chain_id)
            chain = chains[chain_id]

            if not chain.residues or chain.residues[-1].seq_id != seq_id:
                chain.residues.append(Residue(name=res_name, seq_id=seq_id))
            residue = chain.residues[-1]

            residue.atoms[atom_name] = Atom(
                name=atom_name, element=element, coord=coord
            )

    structure.chains = list(chains.values())
    return structure
