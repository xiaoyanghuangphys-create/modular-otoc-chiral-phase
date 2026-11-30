"""Binary128 / double-double integration of W=2 growing CMI. See precision.md."""
import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent


def nodes(cut, width, order):
    """Gauss-Legendre on log(t) below 1 and 1/t above 1."""
    edges = np.linspace(-cut, 0, round(cut / width) + 1)
    x, w = np.polynomial.legendre.leggauss(order)
    mid = (edges[1:] + edges[:-1])[:, None] / 2
    half = np.diff(edges)[:, None] / 2
    small = np.exp(mid + half * x)
    xs, ws = np.polynomial.legendre.leggauss(max(8, 2 * order))
    y = (xs + 1) / 2
    return (np.r_[small.ravel(), 1 / y],
            np.r_[(small * half * w).ravel(), ws / (2 * y**2)])


def write_csv(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mass", type=float, required=True)
    ap.add_argument("--nx", type=int, default=256)
    ap.add_argument("--ny", type=int, default=2048)
    ap.add_argument("--lag", type=int, default=768)
    ap.add_argument("--mode", choices=["dd", "quad"], default="dd")
    ap.add_argument("--cut", type=float, default=80)
    ap.add_argument("--width", type=float, default=4)
    ap.add_argument("--order", type=int, default=4)
    ap.add_argument("--binary", type=Path)
    ap.add_argument("--tag", default="base")
    ap.add_argument("--band", type=int, help="use banded Cholesky with this many tangential lags")
    args = ap.parse_args()
    if args.nx < 4 or args.nx % 2 or args.ny % 2 or args.ny <= 2 * args.lag:
        ap.error("use even meshes with ny > 2 * lag")
    if args.cut <= 0 or args.width <= 0 or args.order < 1 or args.cut < args.width:
        ap.error("use positive quadrature dimensions, with cut >= width")
    target = HERE / "data" / f"precision_{args.tag}_m{args.mass:g}"
    target.parent.mkdir(exist_ok=True)
    t, w = nodes(args.cut, args.width, args.order)
    with tempfile.TemporaryDirectory() as directory:
        binary = args.binary
        if binary is None:
            compiler = os.environ.get("CXX") or shutil.which("g++-15") or "g++"
            binary = Path(directory) / "precision"
            subprocess.run([compiler, "-std=c++17", "-O3", "-ffp-contract=off",
                            str(HERE / "precision.cpp"), "-lquadmath", "-o", str(binary)],
                           check=True)
        body = "".join(f"{i} {v:.17e}\n" for i, v in enumerate(t))
        p = subprocess.run([str(binary), str(args.mass), str(args.nx), str(args.ny),
                            str(args.lag), args.mode] + ([str(args.band)] if args.band else []),
                           input=body, text=True, stdout=subprocess.PIPE, check=True)
    values = np.array([np.fromstring(line, sep=",") for line in p.stdout.splitlines()])
    if values.shape != (len(t), args.lag + 1) or not np.array_equal(values[:, 0], np.arange(len(t))):
        raise RuntimeError("incomplete reflection sequence")
    if np.any(~np.isfinite(values)) or np.any(values[:, 1:] < 0):
        raise RuntimeError("invalid reflection sequence")
    weighted = w[:, None] * values[:, 1:]
    curvature = weighted.sum(axis=0)
    small = weighted[t < np.exp(-args.cut + 8)].sum(axis=0)
    write_csv(Path(str(target) + "_curvature.csv"), ["buffer", "cmi", "lowest_8_log_units"],
              zip(range(args.lag), curvature, small))
    rows = []
    for k in (1, 2, 4):
        for ell in range(1, (args.lag + 1) // (k + 2) + 1):
            idx = k * ell + np.arange(2 * ell - 1)
            triangle = np.minimum(1 + np.arange(2 * ell - 1), np.arange(2 * ell - 1, 0, -1))
            rows.append([ell, k, triangle @ curvature[idx], triangle @ small[idx]])
    write_csv(Path(str(target) + "_growing.csv"), ["ell", "k", "cmi", "lowest_8_log_units"], rows)
    print(target, len(t), "nodes", len(rows), "intervals", flush=True)


if __name__ == "__main__":
    main()
