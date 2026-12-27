"""在第四轮归档数据中按参数查询，不计算新点，不需要第三方包。"""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "rounds" / "04"
TAIL = ("square", 12.0, 0.125, 0.65)


def read_table(name):
    with (TABLES / name).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def point(row):
    return row["lattice"], float(row["U"]), float(row["T"]), float(row["fill"])


def show_grid(data):
    print("第四轮已存网格 · 每个格点模型内取下列参数的全部组合")
    for model in sorted({r["lattice"] for r in data}):
        subset = [r for r in data if r["lattice"] == model]
        print(model, " · ", ", ".join(sorted({r["source"] for r in subset})))
        for key, label in (("U", "U/t"), ("T", "kBT/t"), ("fill", "n")):
            values = sorted({r[key] for r in subset}, key=float)
            print(f"  {label} = {', '.join(values)}")
    print("square 和 ring 还可以用 --disjoint 比较两条对边的同号和异号组合。")


def opposite_bonds(selected):
    """Reshape one row of the static control to the main table's layout."""
    for row in read_table(ROOT / "verification" / "disjoint.csv"):
        if point(row) == selected:
            for sign in ("plus", "minus"):
                columns = ("m1_normal", "chi", "bubble", "delta")
                yield {"source": sign, **{k: row[f"{k}_{sign}"] for k in columns}}
            return


def show_frequencies(selected, sources):
    grouped = defaultdict(list)
    for row in read_table("frequencies.csv"):
        if point(row) == selected and row["source"] in sources:
            grouped[row["source"]].append(row)
    if selected == TAIL and "d" in sources:
        grouped["d"].extend(r for r in read_table("tail.csv") if r["l"] in {"69", "70", "4096"})
    for source in sources:
        print(f"\n{source} · 外部玻色虚频，取实部")
        print("   l          nu/t             t C             t B          t(C−B)")
        for row in grouped[source]:
            fields = ("nu", "chi_even", "bubble_even", "delta_even")
            print(f"{row['l']:>4}", *(f"{float(row[k]):15.8g}" for k in fields))


def main(argv=None):
    data = list(read_table("moments.csv"))
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="列出三个格点模型的参数网格")
    parser.add_argument("--lattice", choices=sorted({r["lattice"] for r in data}), default="square")
    parser.add_argument(
        "--source", choices=sorted({r["source"] for r in data}), help="默认显示全部通道"
    )
    parser.add_argument("--u", type=float, default=4.0, help="U/t，默认 4")
    parser.add_argument("--temperature", type=float, default=0.125, help="kBT/t，默认 0.125")
    parser.add_argument("--fill", type=float, default=0.85, help="每站平均占据数，默认 0.85")
    parser.add_argument("--frequencies", action="store_true", help="追加虚频数据")
    parser.add_argument("--disjoint", action="store_true", help="查两条不相交键的静态对照")
    args = parser.parse_args(argv)
    if args.list:
        show_grid(data)
        return
    selected = (args.lattice, args.u, args.temperature, args.fill)
    if args.disjoint:
        if args.frequencies or args.source:
            parser.error(
                "--disjoint 只提供同号和异号两行静态数据，不能与 --frequencies 或 --source 合用。"
            )
        rows = list(opposite_bonds(selected))
    else:
        rows = [
            r for r in data if point(r) == selected and (not args.source or r["source"] == args.source)
        ]
    if not rows:
        parser.error("没有该参数和源的组合。请用 --list 查看已有网格。")
    print(
        f"第四轮归档 · {args.lattice}   U/t={args.u:g}   kBT/t={args.temperature:g}   n={args.fill:g}"
    )
    if args.disjoint:
        print("两条对边上的配对源等幅叠加，plus 表示同号，minus 表示异号。")
    print("source         M1/t            t χ            t B         t δ")
    for row in rows:
        fields = ("m1_normal", "chi", "bubble", "delta")
        print(f"{row['source']:<8}", *(f"{float(row[k]):13.8g}" for k in fields))
    print("M1 来自正常态。δ = χ − B 为零频响应减泡，正值表示相对增强。")
    if args.frequencies:
        show_frequencies(selected, [r["source"] for r in rows])


if __name__ == "__main__":
    main()
