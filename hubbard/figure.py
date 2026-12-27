"""Draw the round 04 overview from its published tables."""

import os
import tempfile
from pathlib import Path

import numpy as np

from .ed import Hubbard
from .experiment import observables


def plot(folder, output):
    os.environ.setdefault("MPLCONFIGDIR", str(output.parent / ".mpl"))
    os.environ.setdefault("XDG_CACHE_HOME", str(output.parent / ".cache"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, ScalarFormatter

    def data(name):
        return np.genfromtxt(folder / name, delimiter=",", names=True, dtype=None, encoding="utf-8")

    observations = data("moments.csv")
    tail = data("tail.csv")
    bounds = data("bond_bounds.csv")
    navy, teal, red, slate, line = "#122f47", "#007e73", "#b44028", "#48647a", "#dbe5eb"
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": [
                "Noto Sans CJK SC",
                "Noto Sans CJK JP",
                "Microsoft YaHei",
                "SimHei",
                "DejaVu Sans",
            ],
            "axes.unicode_minus": False,
            "font.size": 11,
            "text.color": navy,
            "axes.labelcolor": slate,
            "xtick.color": slate,
            "ytick.color": slate,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
        }
    )
    fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(14, 9.9))
    fig.subplots_adjust(left=0.083, right=0.962, bottom=0.14, top=0.794, hspace=0.72, wspace=0.30)
    fig.text(
        0.052, 0.929, "正常态能约束配对响应，却不能单靠高频矩判断静态增强", fontsize=21, weight="bold"
    )
    fig.text(
        0.053,
        0.876,
        "研究笔记 04    /    A–C 为四格点精确对角化，D 由冷原子实验的正常态数据推得。"
        "配对修正 Δ 为完整电子对响应减去传播子泡的实部。",
        color=slate,
        fontsize=12,
    )
    titles = [
        "A    同一体系，两个通道的排序相反",
        "B    低频修正接连两次变号",
        "C    更高频还有一次变号",
        "D    单条键的高频矩有多大？",
    ]
    for ax, title in zip((a, b, c, d), titles):
        ax.set_title(title, loc="left", fontsize=14, color=navy, pad=16, weight="bold")
        ax.tick_params(length=0, pad=6)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=line, lw=0.85)
        ax.axhline(0, color=slate, lw=1)

    for f, label, color, offset in [("d", "$d$ 波", teal, 0.030), ("s_ext", "扩展 $s$ 波", red, 0.035)]:
        rows = observations[
            (observations["lattice"] == "square")
            & (observations["source"] == f)
            & (observations["T"] == 0.125)
            & (observations["fill"] == 0.85)
        ]
        a.plot(rows["m1_normal"], rows["delta"], ".-", color=color, label=label, ms=9, lw=2)
        (point,) = rows[rows["U"] == 4]
        a.scatter(point["m1_normal"], point["delta"], color=color, s=78, zorder=4)
        a.text(point["m1_normal"] + 0.12, point["delta"] + offset, "$U/t=4$", color=color)
    a.set(
        xlim=(-0.1, 6.6),
        ylim=(-0.025, 0.64),
        xlabel=r"高频矩  $M_1/t$",
        ylabel=r"静态修正  $t\,\Delta(0)$",
    )
    a.legend(frameon=False, loc="upper right", ncol=2, handlelength=1.5)
    a.text(0.98, 0.70, "$n=0.85$，$T/t=0.125$", ha="right", transform=a.transAxes, color=slate)

    y, indices = tail["delta_even"][:7], tail["l"][:7]
    b.bar(indices, 1000 * y, width=0.61, color=[teal if v > 0 else red for v in y])
    for l, v in zip(indices[:3], y[:3]):
        b.text(
            l,
            1000 * v + np.sign(v) * 1.1,
            f"{v * 1000:+.2f}",
            ha="center",
            va="bottom" if v > 0 else "top",
            color=teal if v > 0 else red,
            weight="bold",
        )
    b.text(
        0.98,
        0.91,
        "$d$ 波，$U/t=12$，$n=0.65$，$T/t=0.125$",
        ha="right",
        transform=b.transAxes,
        color=slate,
    )
    b.set(
        ylim=(-32, 11),
        xticks=indices,
        xlabel=r"玻色虚频下标  $\ell$",
        ylabel=r"$10^3\,t\,\Delta(i\nu_\ell)$",
    )

    c.semilogx(tail["l"][1:], tail["nu2_delta"][1:], color=navy, lw=2.3)
    c.axhline(tail["m1"][0], color=teal, ls="--")
    c.text(1.12, 0.187, f"正常态给出 $M_1/t={tail['m1'][0]:.5f}$", color=teal)
    j = np.flatnonzero(np.diff(np.signbit(tail["nu2_delta"])))[-1] + 1
    point = (tail["l"][j], tail["nu2_delta"][j])
    c.scatter(*point, color=red, zorder=3)
    c.annotate(
        f"{tail['l'][j - 1]} 到 {point[0]} 之间",
        xy=point,
        xytext=(145, -0.145),
        color=red,
        arrowprops={"arrowstyle": "-", "color": red},
    )
    c.set(
        xlim=(1, 4500),
        ylim=(-0.36, 0.25),
        xlabel=r"玻色虚频下标  $\ell$（对数刻度）",
        ylabel=r"$\nu_\ell^2\,\Delta(i\nu_\ell)/t$",
    )
    c.xaxis.set_major_locator(FixedLocator([1, 4, 16, 64, 256, 1024, 4096]))
    c.xaxis.set_major_formatter(ScalarFormatter())
    c.tick_params(which="minor", length=0)
    c.text(0.98, 0.06, "与 B 同一算例", transform=c.transAxes, ha="right", color=slate)

    x = 100 * bounds["hole_doping"]
    for lower, upper, width, color in (
        ("low_1bar", "high_1bar", 2, "#78a3ba"),
        ("low", "high", 8, teal),
    ):
        d.vlines(x, bounds[lower], bounds[upper], lw=width, color=color)
    small = observables(Hubbard("square", 7.2))(0.25)[3]
    d.scatter([0], [small], c=red, marker="D", s=54, zorder=5)
    d.annotate(
        f"四格点直接外推  {small:.3f}",
        xy=(0, small),
        xytext=(3, 0.59),
        color=red,
        arrowprops={"arrowstyle": "-", "color": red},
    )
    d.text(10.5, 0.446, "粗线为实验输入允许的区间\n细线再向外移动一根误差棒", color=slate, fontsize=10)
    d.set(ylim=(-0.026, 0.70), xlim=(-1.3, 25), xlabel="空穴掺杂率（%）", ylabel=r"单键高频矩  $M_1/U$")
    fig.text(
        0.052,
        0.059,
        "B、C 取同一配对源，虚频为 2πTℓ。实部变号不意味着能隙变号。"
        "D 采用 Mazurenko 等人预印本图 4b 的自旋关联和单占据率，假设自旋旋转对称及局部均匀。",
        color=slate,
        fontsize=10,
    )
    fig.text(
        0.052,
        0.028,
        "D 的区间包含未知电荷协方差的影响，未直接测量配对响应。"
        "四格点与实验在半填充的偏差限制了小系统外推。所有面板均未预测材料转变温度。",
        color=slate,
        fontsize=10,
    )
    fig.savefig(output, dpi=154, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    (root / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(dir=root / "runs", prefix="plot04-")) / "round4_results.png"
    plot(root / "rounds" / "04", dest)
    print(dest)
