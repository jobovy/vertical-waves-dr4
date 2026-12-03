"""Rerun the velocity analysis of analysis_velocity.py with the DR4 value of
z_sun (18.4 pc) instead of the DR2 value used in the report, writing the results
to results/zsun18.4/ (figures to that directory as well) so that the report's
files are left as they are. The paper's figures use these results.
"""
import os
import sys

os.environ["VWAVES_ZSUN"] = "0.0184"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vwaves import config  # noqa: E402

out = os.path.join(config.RESDIR, "zsun18.4")
os.makedirs(out, exist_ok=True)
config.RESDIR = out
config.FIGDIR = out
import analysis_velocity  # noqa: E402

analysis_velocity.main()
