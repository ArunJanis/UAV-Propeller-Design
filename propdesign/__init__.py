"""Propeller design and analysis: XFOIL polars, BEMT, minimum induced loss
design, motor matching, CAD export and flight-simulator coefficients."""

from pathlib import Path

from .airfoil import Airfoil
from .atmosphere import Air, from_density, isa
from .bemt import OperatingPoint, PerformanceMap, Rotor
from .design import DesignPoint, design_mil, manufacturable
from .motor import Battery, DCMotor, Powertrain
from .polar import Polar, PolarSet

__version__ = "1.0.0"

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"


def load_polars(airfoil: str = "naca4412", ncrit: int = 9) -> PolarSet:
    """Cached XFOIL polars shipped in data/polars (see scripts/generate_polars.py)."""
    return PolarSet.load_dir(DATA / "polars" / f"{airfoil}_ncrit{ncrit}")
