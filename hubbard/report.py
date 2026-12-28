"""只读查询已归档的第五、六轮数值，不依赖第三方库。"""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
R5 = ROOT / "rounds" / "05"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def display_case(name):
    subset = {r["source"]: r for r in rows(R5 / "reference.csv") if r["case"] == name}
    if not subset:
        raise ValueError("第五轮参数编号应为 H01 至 H24")
    header = next(iter(subset.values()))
    print(f"{name} · {header['lattice']} · U/t={header['U']}  T/t={header['T']}  n={header['fill']}")
    print("修正为 t(χ−B)。半宽只计主估计的积分误差。判号另留 1e-8 余量。")
    print("探针       直接修正      六节点估计     界的半宽      电流比值法    常数顶角法")
    for line in rows(R5 / "prediction.csv"):
        if line["case"] != name:
            continue
        f = line["source"]
        print(
            f"{f:<7} {float(subset[f]['delta']):+12.7f} {float(line['delta6']):+13.7f} "
            f"{float(line['radius6']):12.7f} {float(line['ratio']):+12.7f} {float(line['vertex']):+12.7f}"
        )
    print("\n事后推导 · 移除电子对的谱重，积分范围 |Ω| ≤ 3T")
    print("探针       直接谱重        电流谱重      加权上界        窗内静态贡献占比")
    for r in rows(ROOT / "verification" / "r5_kms.csv"):
        if r["case"] == name and r["width_over_T"] == "3":
            print(
                f"{r['source']:<7} {float(r['W_pair']):12.5g} {float(r['W_current']):13.5g} "
                f"{float(r['cap_weighted']):13.5g} {float(r['frac_low_chi']):17.3%}"
            )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=str.upper, default="H05", help="第五轮 H01 至 H24，默认 H05")
    parser.add_argument("--list", action="store_true", help="列出第五轮网格")
    args = parser.parse_args(argv)
    if args.list:
        for r in rows(R5 / "design.csv"):
            print(f"{r['case']}  {r['lattice']:7} U/t={r['U']:>2}  T/t={r['T']}  n={r['fill']}")
        return
    try:
        display_case(args.case)
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
