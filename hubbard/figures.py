"""Build the research figures from archived tables only, into a fresh directory."""

import argparse
import csv
import os
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
R5 = ROOT / "rounds" / "05"
R6 = ROOT / "rounds" / "06"
V = ROOT / "verification"
INK = "#112f45"
TEAL = "#00796c"
RUST = "#b04730"
MID = "#536e82"
LILAC = "#6a55a2"
LIGHT = "#dce7ec"


def data(path, **where):
    with path.open(encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if all(r[k] == v for k, v in where.items())]


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def layout(plt, title, subtitle, letters):
    fig, ax = plt.subplots(2, 2, figsize=(13, 9.4))
    fig.subplots_adjust(left=0.084, right=0.97, top=0.79, bottom=0.144, hspace=0.58, wspace=0.27)
    fig.text(0.025, 0.938, title, fontsize=21, weight="bold")
    fig.text(0.026, 0.888, subtitle, fontsize=12, color=MID)
    for i, (a, label) in enumerate(zip(ax.ravel(), letters, strict=True)):
        a.set_title("ABCD"[i] + "   " + label, loc="left", pad=14, weight="bold", fontsize=13)
        a.tick_params(length=0, pad=5)
        a.tick_params(which="minor", length=0)
        a.set_axisbelow(True)
        a.grid(axis="y", color=LIGHT, linewidth=0.8)
    return fig, ax.ravel()


def finish(fig, plt, out, notes):
    for i, note in enumerate(notes):
        fig.text(0.027, 0.055 - 0.027 * i, note, color=MID, fontsize=10)
    fig.savefig(out, dpi=155, facecolor="white")
    plt.close(fig)


def fifth(plt, out):
    fig, (a, b, c, d) = layout(
        plt,
        "电流中有多少配对信息？",
        "第五轮   /   A、B 为预先留出的四格点和六格点检验，C、D 为看过结果后的追查",
        [
            "积分采样增多，能确定的符号变多",
            "两条对边只改变相对符号",
            "低温时，先剔除禁戒初态至关重要",
            "同一条电流谱上界有时很宽松",
        ],
    )
    selected = data(R5 / "summary.csv", lattice="all")
    marks = [r for r in selected if r["method"].startswith("delta")]
    yes = col(marks, "correct")
    x = np.arange(len(yes))
    a.bar(x, 108, color="#e1e9ed", width=0.61)
    a.bar(x, yes, width=0.61, color=[TEAL if i == 3 else MID for i in x])
    for i, v in enumerate(yes):
        a.text(
            i, 112, f"{v:.0f}", ha="center", weight="bold", fontsize=11, color=TEAL if i == 3 else INK
        )
    a.set(
        xticks=x,
        xticklabels=["1", "3", "7", "11", "15"],
        yticks=[0, 30, 60, 90, 108],
        ylim=(0, 130),
        xlabel="每个分支的虚时间数",
        ylabel="判对项数（共 108 项）",
    )
    a.text(0.04, 0.55, "浅灰为未定", color=MID, transform=a.transAxes)
    aa = data(R5 / "scores.csv", case="H05")
    for i, (key, name, color) in enumerate([("ratio", "电流比值", RUST), ("delta6", "分类电流", TEAL)]):
        for j, source in enumerate(("plus", "minus")):
            r = next(r for r in aa if r["source"] == source and r["method"] == key)
            loc = j + (i - 0.5) * 0.32
            b.bar(loc, float(r["forecast"]), width=0.28, color=color, label=name if j == 0 else None)
            if i:
                b.plot(
                    [j - 0.31, j + 0.31],
                    [float(r["target"])] * 2,
                    color=INK,
                    ls="--",
                    lw=1.4,
                    label="直接计算" if j == 0 else None,
                )
    b.axhline(0, color=MID, linewidth=1)
    b.set(
        xticks=[0, 1],
        xticklabels=["同号", "异号"],
        ylim=(-0.043, 0.065),
        ylabel=r"静态修正 $t(\chi-B)$",
        xlabel=r"H05    $U/t=7,\ n=0.70,\ T/t=0.18$",
    )
    b.legend(frameon=False, loc="upper right", fontsize=10)
    rows = data(V / "r5_kms.csv", source="d", width_over_T="3")
    rows = [r for r in rows if r["case"].startswith("S") and float(r["b"]) < 130]
    for rr, key, yk, name, color, sym in [
        (rows, "b", "uncut_error", "混合关联，直接计算", RUST, "o"),
        (rows, "b", "curve_error", "严格能量下限", TEAL, "s"),
    ]:
        c.plot(col(rr, key), col(rr, yk), sym + "-", c=color, ms=4, lw=1.9, label=name)
    c.set(
        yscale="log",
        ylim=(2e-18, 1e41),
        yticks=10.0 ** np.arange(-15, 39, 10),
        ylabel="关联函数最大绝对误差",
        xlabel=r"$(U-2\mu)/T$    （向右降温）",
    )
    c.legend(loc="upper left", frameon=False, fontsize=9.5)
    window = [
        r
        for r in data(V / "r5_kms.csv", width_over_T="3")
        if r["case"].startswith("H") and float(r["W_pair"]) > 1e-8
    ]
    for shape, mark, color, label in [
        ("square", "o", TEAL, "四格点"),
        ("ring", "^", LILAC, "六格点环"),
    ]:
        w = [r for r in window if r["lattice"] == shape]
        d.scatter(
            col(w, "W_pair"),
            col(w, "cap_weighted"),
            marker=mark,
            c=color,
            s=25,
            alpha=0.68,
            label=label,
            linewidths=0.3,
            edgecolors="white",
            zorder=3,
        )
    d.plot([1e-8, 1], [1e-8, 1], "--", color=MID, lw=1.25, label="取等")
    d.set(
        xscale="log",
        yscale="log",
        xlim=(1e-8, 1),
        ylim=(1e-8, 1),
        xlabel=r"直接移除谱重，$|\Omega|\leq 3T$",
        ylabel="按粒子数加权的电流上界",
    )
    d.text(2e-6, 0.26, "H01 异号", color=RUST, fontsize=9)
    d.legend(frameon=False, loc="lower right", fontsize=9)
    finish(
        fig,
        plt,
        out,
        [
            "A、B 使用精确单电子传播子和按赝自旋分支分类的电流。11 个时刻为主方案。108 项共享 24 个热平衡点。",
            "C 取四格点 d 波、U/t = 10、n = 0.70，每点比较 29 个时刻。D 显示直接谱重大于 $10^{-8}$ 的 103 项。",
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("round", nargs="?", choices=["5"], default="5")
    args = parser.parse_args()
    (ROOT / "runs").mkdir(exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="figures-", dir=ROOT / "runs"))
    os.environ.setdefault("MPLCONFIGDIR", str(folder / ".mpl"))
    os.environ.setdefault("XDG_CACHE_HOME", str(folder / ".cache"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Noto Sans CJK JP",
                "Noto Sans CJK SC",
                "Microsoft YaHei",
                "SimHei",
                "DejaVu Sans",
            ],
            "axes.unicode_minus": False,
            "font.size": 11,
            "text.color": INK,
            "axes.titlecolor": INK,
            "axes.labelcolor": MID,
            "xtick.color": MID,
            "ytick.color": MID,
            **{"axes.spines." + s: False for s in ("left", "right", "top", "bottom")},
        }
    )
    out = folder / f"round{args.round}_results.png"
    fifth(plt, out)
    print(out)


if __name__ == "__main__":
    main()
