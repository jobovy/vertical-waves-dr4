"""Paths and adopted constants."""
import os

DATADIR = os.environ.get("VWAVES_DATA", "/geir_data/scr/bovy/vertical-waves-dr4/data")
SAMPLEDIR = os.path.join(DATADIR, "samples")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FIGDIR = os.path.join(REPO, "report", "figs")
RESDIR = os.path.join(REPO, "results")

# Solar position and motion
R0 = 8.275  # kpc, GRAVITY Collaboration (2021)
ZSUN_DR2 = 0.0208  # kpc, Bennett & Bovy (2019); only used for Galactocentric transforms
USUN, VSUN, WSUN = 11.1, 12.24, 7.25  # km/s, Schoenrich, Binney & Dehnen (2010)
# total azimuthal solar velocity from Sgr A* proper motion (Reid & Brunthaler 2020)
VTSUN = 4.74047 * 6.411 * R0  # ~251.5 km/s
K = 4.74047
