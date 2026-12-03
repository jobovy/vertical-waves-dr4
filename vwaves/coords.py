"""Coordinate transformations (vectorised numpy).

Heliocentric frame: X towards the Galactic centre, Y towards l=90 (direction of
Galactic rotation), Z towards the NGP; kpc. Velocities U, V, W along X, Y, Z,
relative to the Sun, km/s.

Galactocentric cylindrical frame: R, phi, z with phi measured from the
Sun--Galactic-centre line, positive in the direction of Galactic rotation
(phi>0 is 'ahead' of the Sun), z = Z + zsun. vR>0 outwards, vT>0 in the
direction of rotation, vz>0 towards the NGP.
"""
import numpy

from . import config

# ICRS -> Galactic rotation matrix (Hipparcos definition)
_T = numpy.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                  [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                  [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])


def lbd_to_XYZ(l, b, d):
    lr, br = numpy.radians(l), numpy.radians(b)
    cb = numpy.cos(br)
    return d * cb * numpy.cos(lr), d * cb * numpy.sin(lr), d * numpy.sin(br)


def pmradec_to_pmlb(ra, dec, b, pmra, pmdec):
    """Rotate (pmra*, pmdec) to (pml*, pmb). ra, dec, b in deg."""
    # Galactic pole in ICRS
    rap, decp = numpy.radians(192.85948), numpy.radians(27.12825)
    ra, dec, br = numpy.radians(ra), numpy.radians(dec), numpy.radians(b)
    cosphi = (numpy.sin(decp) - numpy.sin(dec) * numpy.sin(br)) / (numpy.cos(dec) * numpy.cos(br))
    sinphi = numpy.sin(ra - rap) * numpy.cos(decp) / numpy.cos(br)
    return cosphi * pmra + sinphi * pmdec, -sinphi * pmra + cosphi * pmdec


def helio_velocity(l, b, d, pml, pmb, vr):
    """Heliocentric U, V, W from l, b (deg), d (kpc), pml*, pmb (mas/yr), vr (km/s)."""
    lr, br = numpy.radians(l), numpy.radians(b)
    vl, vb = config.K * d * pml, config.K * d * pmb
    cl, sl, cb, sb = numpy.cos(lr), numpy.sin(lr), numpy.cos(br), numpy.sin(br)
    U = vr * cb * cl - vl * sl - vb * sb * cl
    V = vr * cb * sl + vl * cl - vb * sb * sl
    W = vr * sb + vb * cb
    return U, V, W


def to_galcen(X, Y, Z, U=None, V=None, W=None, R0=config.R0, zsun=config.ZSUN_DR2,
              vsun=(config.USUN, config.VTSUN, config.WSUN)):
    """Heliocentric -> Galactocentric cylindrical (ignoring the tiny zsun tilt)."""
    px, py = X - R0, Y
    R = numpy.sqrt(px ** 2 + py ** 2)
    phi = numpy.arctan2(Y, R0 - X)
    z = Z + zsun
    if U is None:
        return R, phi, z
    vx, vy, vz = U + vsun[0], V + vsun[1], W + vsun[2]
    vR = (vx * px + vy * py) / R
    vT = (vx * py - vy * px) / R
    return R, phi, z, vR, vT, vz
