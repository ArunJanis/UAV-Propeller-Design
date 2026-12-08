import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import propdesign as pd  # noqa: E402


@pytest.fixture(scope="session")
def polars():
    return pd.load_polars(ncrit=9)


@pytest.fixture(scope="session")
def apc10x7(polars):
    return pd.Rotor.from_uiuc(pd.DATA / "uiuc" / "apce_10x7_geom.txt", 10 * 0.0254, polars)
