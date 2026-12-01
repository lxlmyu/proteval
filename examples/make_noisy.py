# -*- coding: utf-8 -*-
"""生成带高斯噪声的扰动结构，用于演示评价指标对结构质量的区分能力。

用法：
    python examples/make_noisy.py examples/1CRN.pdb examples/1CRN_noisy.pdb 2.0
"""

import sys

import numpy as np

# 统一 UTF-8 输出，避免 Windows GBK 控制台编码错误
for _stream in (sys.stdout, sys.stderr):
    try:
        if hasattr(_stream, "reconfigure"):
            _stream.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass


def add_noise(in_path, out_path, sigma=2.0, seed=42):
    rng = np.random.default_rng(seed)
    with open(in_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    out = []
    for line in lines:
        if line.startswith("ATOM"):
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            x += rng.normal(0.0, sigma)
            y += rng.normal(0.0, sigma)
            z += rng.normal(0.0, sigma)
            line = line[:30] + f"{x:8.3f}{y:8.3f}{z:8.3f}" + line[54:]
        out.append(line)
    with open(out_path, "w", encoding="utf-8") as f:
        f.writelines(out)
    print(f"已生成扰动结构：{out_path}（σ={sigma} Å）")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)
    add_noise(sys.argv[1], sys.argv[2], float(sys.argv[3]))
