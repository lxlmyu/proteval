# -*- coding: utf-8 -*-
"""命令行接口。"""

import argparse
import sys

from . import __version__


def _configure_stdout():
    """将标准输出/错误流统一为 UTF-8，避免 Windows GBK 控制台下的编码崩溃。"""
    for stream in (sys.stdout, sys.stderr):
        try:
            if hasattr(stream, "reconfigure"):
                stream.reconfigure(encoding="utf-8", errors="replace")
        except Exception:
            pass
from .pdb import parse_pdb
from .metrics import evaluate, gdt_ha, gdt_ts, lddt, rmsd, tm_score
from .dssp import assign_secondary_structure
from .ramachandran import ramachandran_angles, classify, statistics


def _cmd_eval(args):
    ref = parse_pdb(args.reference)
    mod = parse_pdb(args.model)
    result = evaluate(ref, mod)
    print(f"公共残基数 : {result['n_residues']}")
    print(f"RMSD       : {result['rmsd']:.3f} Å")
    print(f"TM-score   : {result['tm_score']:.4f}")
    print(f"GDT-TS     : {result['gdt_ts']:.4f}")
    print(f"GDT-HA     : {result['gdt_ha']:.4f}")
    print(f"lDDT       : {result['lddt']:.4f}")


def _cmd_dssp(args):
    structure = parse_pdb(args.file)
    ss, seq = assign_secondary_structure(structure)
    for i, (s, a) in enumerate(zip(ss, seq), start=1):
        print(f"{i:4d} {a} {s}")
    from collections import Counter
    counts = Counter(ss)
    total = len(ss) or 1
    print("\n二级结构组成：")
    for key in ("H", "G", "I", "E", "T", "C"):
        print(f"  {key}: {counts.get(key, 0)} ({counts.get(key, 0) / total * 100:.1f}%)")


def _cmd_rama(args):
    structure = parse_pdb(args.file)
    phis, psis = ramachandran_angles(structure)
    residues = structure.residues()
    print("残基  名称   φ(°)    ψ(°)    分区")
    for i, (r, phi, psi) in enumerate(zip(residues, phis, psis), start=1):
        if phi is None and psi is None:
            continue
        p = f"{phi:8.2f}" if phi is not None else "     N/A"
        s = f"{psi:8.2f}" if psi is not None else "     N/A"
        print(f"{i:4d}  {r.one_letter():>3s} {p} {s}   {classify(phi, psi)}")

    print("\n分区统计：")
    for k, v in statistics(structure).items():
        print(f"  {k}: {v * 100:.1f}%")

    if args.plot:
        _plot_rama(phis, psis, args.plot)


def _plot_rama(phis, psis, out_path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("绘图需要 matplotlib，请先执行：pip install matplotlib", file=sys.stderr)
        return
    xs = [p for p in phis if p is not None]
    ys = [s for s, p in zip(psis, phis) if p is not None]
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(xs, ys, s=20, alpha=0.7, c="tab:blue", edgecolors="k", linewidths=0.3)
    ax.set_xlim(-180, 180)
    ax.set_ylim(-180, 180)
    ax.axhline(0, color="grey", linewidth=0.5)
    ax.axvline(0, color="grey", linewidth=0.5)
    ax.set_xlabel("φ (°)")
    ax.set_ylabel("ψ (°)")
    ax.set_title("Ramachandran Plot")
    fig.savefig(out_path, dpi=150, bbox_inches="tight")
    print(f"已保存图像：{out_path}")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="proteval",
        description="蛋白质结构评价与分析工具集",
    )
    parser.add_argument("-V", "--version", action="version",
                        version=f"proteval {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_eval = sub.add_parser("eval", help="一次性计算全部结构相似性指标")
    p_eval.add_argument("reference")
    p_eval.add_argument("model")
    p_eval.set_defaults(func=_cmd_eval)

    p_dssp = sub.add_parser("dssp", help="二级结构判定")
    p_dssp.add_argument("file")
    p_dssp.set_defaults(func=_cmd_dssp)

    p_rama = sub.add_parser("rama", help="Ramachandran 二面角分析")
    p_rama.add_argument("file")
    p_rama.add_argument("--plot", metavar="OUT", help="输出 Ramachandran 图（需 matplotlib）")
    p_rama.set_defaults(func=_cmd_rama)

    return parser


def main(argv=None):
    _configure_stdout()
    parser = build_parser()
    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
