"""Fast EXSIM_DMB: float64, vectorised, same inputs and output files as exsim.simulate.run_exsim (see README_fast.md)."""

from .engine import run_exsim_fast

__all__ = ["run_exsim_fast"]
