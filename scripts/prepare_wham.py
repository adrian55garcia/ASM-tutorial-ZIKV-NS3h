#!/usr/bin/env python3
"""Prepare the input of Grossfield's WHAM from the ASM umbrella-sampling output.

For every node i ASM writes results/<i>_final.dat during the PMF stage
(read as is or gzipped, <i>_final.dat.gz). Its
first line holds the window parameters; every following line is one MD step and
its FIRST column is the value of the path CV s at that step. This script

  * writes wham/<i>.dat  : "<sample number> <s>" taking one line every --stride
                           steps (100 here = 0.1 ps, roughly decorrelated samples)
  * writes wham/meta     : "<i>.dat  <s0 of node i>  <force constant of node i>"
                           taken from results/final_parameters.dat

It reproduces the files distributed in wham/ (made with the group's
convert_dat.py / get_meta.sh). Then run, from wham/:

  wham 0 10.20 150 0.000001 300 0 meta PMF 100 1

Usage:  python scripts/prepare_wham.py --results /path/to/results [--stride 100]
"""
import argparse
import math
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

import numpy as np

import asm_plot_style as st


def fortran_e(x):
    """Format like Fortran E12.5 (0.15151E+00, -0.65307E-01), rounding half up."""
    if x == 0:
        return "0.00000E+00"
    d = Decimal(repr(float(x)))
    e = math.floor(math.log10(abs(x))) + 1
    m = (d.scaleb(-e)).quantize(Decimal("0.00001"), rounding=ROUND_HALF_UP)
    if abs(m) >= 1:
        e += 1
        m = (d.scaleb(-e)).quantize(Decimal("0.00001"), rounding=ROUND_HALF_UP)
    return f"{m:.5f}E{e:+03d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=st.RESULTS)
    ap.add_argument("--out", default=st.WHAM)
    ap.add_argument("--stride", type=int, default=100)
    a = ap.parse_args()
    res, out = Path(a.results), Path(a.out)
    out.mkdir(exist_ok=True)

    params = np.loadtxt(res / "final_parameters.dat")       # s0, force constant per node
    with open(out / "meta", "w") as meta:
        for i, (s0, k) in enumerate(params, start=1):
            meta.write(f"{i}.dat {fortran_e(s0)} {fortran_e(k)} \n")
            f = res / f"{i}_final.dat"
            if not f.exists() and f.with_suffix(".dat.gz").exists():
                f = f.with_suffix(".dat.gz")          # numpy reads gzipped files directly
            if not f.exists():
                print(f"  {f.name} not found: {i}.dat not (re)written")
                continue
            s = np.loadtxt(f, skiprows=1, usecols=(0,))[::a.stride]
            with open(out / f"{i}.dat", "w") as fh:
                fh.writelines(f"{n} {fortran_e(v)}\n" for n, v in enumerate(s, start=1))
    print(f"wrote {out / 'meta'} and the <i>.dat files ({len(params)} windows)")
    print(f"hist range suggestion: {params[:, 0].min():.2f} - {params[:, 0].max() + 0.15:.2f}")


if __name__ == "__main__":
    main()
