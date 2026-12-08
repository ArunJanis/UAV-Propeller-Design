"""Regenerate the cached XFOIL polars in data/polars.

    python scripts/generate_polars.py            # NACA 4412, Ncrit 9 and 5
    python scripts/generate_polars.py --ncrit 9

Needs XFOIL on the PATH or in $XFOIL_EXECUTABLE. Each Reynolds number is run
in its own process; a full set takes a few minutes.
"""

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import propdesign as pd                                     # noqa: E402
from propdesign.xfoil import XfoilSettings, run_polar      # noqa: E402

REYNOLDS = [30e3, 50e3, 75e3, 100e3, 150e3, 200e3, 300e3, 500e3, 750e3, 1e6]


def one(re, code, ncrit):
    p = run_polar(pd.Airfoil.naca4(code), re, alpha_min=-14.0, alpha_max=22.0, step=0.5,
                  settings=XfoilSettings(ncrit=ncrit), timeout=60.0)
    out = pd.DATA / "polars" / f"naca{code}_ncrit{ncrit}" / f"naca{code}_re{int(re):07d}.dat"
    p.save(out)
    return re, p.alpha.size


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--airfoil", default="4412", help="NACA 4-digit code")
    ap.add_argument("--ncrit", type=int, nargs="+", default=[9, 5])
    args = ap.parse_args()
    for ncrit in args.ncrit:
        with ProcessPoolExecutor() as pool:
            for re, n in pool.map(partial(one, code=args.airfoil, ncrit=ncrit), REYNOLDS):
                print(f"NACA {args.airfoil}  Ncrit {ncrit}  Re {re:9.0f}: {n} converged points")
