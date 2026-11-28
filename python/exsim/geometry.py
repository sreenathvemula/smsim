"""Fault geometry, hypocentre, slip and site-coordinate routines of EXSIM_DMB.

Public API (REAL values are float32, angles in degrees, distances in km, scalars or arrays where noted)
    find_subfault_depth(j, dw, dip, h)             depth of the centre of subfault row j (array ok)     findSubFaultDepth
    find_subfault_moment(slip_weights, total_moment)
                                                   moment of every subfault, array (nl, nw)             findSubFaultMoment
    locate_hypocentre_randomly(rng, nl, nw)        (i0, j0) 1-based, two ran1 draws                      LocateHypocentreRandomly
    number_of_pulsing_subs(i0, j0, i, j, nl, nw, no_of_effective_subfaults)
                                                   number of subfaults that pulse with (i, j)           NumberOfPulsingSubs
    no_of_effective_subfaults(nl, pulsing_percent) integer used by the main program (see below)
    ggnqf(rng)                                     Gaussian deviate from twelve ran1 draws (Ross)       ggnqf
    find_distance_and_azimuth(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag) -> (R, azimuth)
                                                                                                         findDistanceAndAzimuth
    find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j)                             findSubfaultDistance
    subfault_distances(R, h, fault_strike, fi2, fault_dip, dl, dw, nl, nw)
                                                   array (nl, nw) of find_subfault_distance for every i, j
    site_coords_in_degrees(fault_lat, fault_lon, site_lat, site_lon, isitecoordflag) -> (lat, lon)      site_coords_in_degrees
    create_random_weight(rng, nl, nw)              in exsim.params                                       createRandomWeight

Conventions. Subfault numbers i, j (and i0, j0) are 1-based as in the Fortran output files. Arrays
that hold one value per subfault are (nl, nw) arrays indexed [i - 1, j - 1]. Random routines take a
smsim.rng.Rng and advance it exactly as Fortran advances ran1 with the COMMON variable iseed.

find_distance_and_azimuth, find_subfault_distance and site_coords_in_degrees are the functions of smsim.reff (the code is the
same in reff.for and exsim_dmb.for). They use the C-runtime cosf, sinf, acosf, atan2f and powf (the Fortran squares with x**2.,
a powf call). They were compared with the former copies of this module on 120000 random cases and on NaN, Infinity, -0 and
extreme input and were identical. The conversion of kilometres to degrees, km2deg_f, is smsim.reff.km2deg_f (double precision
with REAL constants, as in Fortran).

NoOfEffectiveSubfaults has no type declaration in the main program or in NumberOfPulsingSubs, so it is
INTEGER by the implicit rule. In the main program the statements
    NoOfEffectiveSubfaults = real(nl)*(pulsingPercent/100.0)
    NoOfEffectiveSubfaults = NoOfEffectiveSubfaults/2.
    if (NoOfEffectiveSubfaults <= 1) NoOfEffectiveSubfaults = 1
truncate after each assignment. no_of_effective_subfaults repeats them.
"""

import numpy as np

from smsim.reff import find_distance_and_azimuth, find_subfault_distance, site_coords_in_degrees  # noqa: F401  (re-exported)
from . import _f32 as fm
from .params import create_random_weight  # noqa: F401  (re-exported)

F = np.float32



def find_subfault_depth(j, dw, dip, h):
    """Depth (km) below the surface of the centre of subfault row j (1-based, scalar or array). Ports findSubFaultDepth.

    Row 1 is the one at the upper edge, at depth h (the depth of the upper edge) plus half a width
    projected on the vertical: h + (j - 0.5) dw sin(dip).
    """
    d2r = fm.pi() / F(180.0)
    j = np.asarray(j)
    out = F(h) + (j.astype(F) - F(0.5)) * F(dw) * fm.sin(d2r * F(dip))
    return F(out) if out.ndim == 0 else out.astype(F)


def find_subfault_moment(slip_weights, total_moment):
    """Seismic moment (dyne-cm) of each subfault: the total moment shared in proportion to the slip weights.

    slip_weights is an (nl, nw) array. The weights are summed in float32 in the order of the Fortran loops
    (i outer, j inner). Returns an (nl, nw) float32 array. Ports findSubFaultMoment.
    """
    sw = np.asarray(slip_weights, dtype=F)
    total = np.cumsum(sw.ravel(order="C"), dtype=F)[-1]
    elem = F(total_moment) / total
    return (sw * elem).astype(F)


def locate_hypocentre_randomly(rng, nl, nw):
    """Random hypocentre (i0, j0), 1-based subfault numbers: nint(ran1*nl), then nint(ran1*nw), limited to 1..nl and 1..nw.

    Ports LocateHypocentreRandomly. rng is a smsim.rng.Rng and advances by two draws.
    """
    i0 = fm.nint(rng.ran1() * F(nl))
    i0 = min(max(i0, 1), nl)
    j0 = fm.nint(rng.ran1() * F(nw))
    j0 = min(max(j0, 1), nw)
    return i0, j0


def number_of_pulsing_subs(i0, j0, i, j, nl, nw, no_of_effective_subfaults):
    """Number of subfaults on the same square ring around the hypocentre as the ones that pulse with subfault (i, j).

    A subfault (ii, jj) has ring number r = max(|ii - i0| + 1, |jj - j0| + 1). The ring of (i, j) is rmax. The
    function counts the subfaults with rmin < r <= rmax, rmin = max(rmax - no_of_effective_subfaults, 0)
    (integer arithmetic). Ports NumberOfPulsingSubs.
    """
    rmax = max(abs(i - i0) + 1, abs(j - j0) + 1)
    rmin = int(F(rmax) - F(no_of_effective_subfaults))  # INTEGER = INTEGER - INTEGER, truncated if a REAL is passed
    if rmin < 0:
        rmin = 0
    ii = np.arange(1, nl + 1)[:, None]
    jj = np.arange(1, nw + 1)[None, :]
    r = np.maximum(np.abs(ii - i0) + 1, np.abs(jj - j0) + 1)
    return int(np.count_nonzero((r > rmin) & (r <= rmax)))


def no_of_effective_subfaults(nl, pulsing_percent):
    """The integer NoOfEffectiveSubfaults of the main program: nl*(pulsingPercent/100)/2, truncated twice, at least 1."""
    n = int(F(nl) * (F(pulsing_percent) / F(100.0)))
    n = int(F(n) / F(2.0))
    return 1 if n <= 1 else n


def ggnqf(rng):
    """Gaussian white noise by the approximate method of Ross (1985): the sum of twelve ran1 draws minus 6. Ports ggnqf."""
    usum = F(0.0)
    for _ in range(12):
        usum = usum + rng.ran1()
    return F(usum - F(6.0))


def subfault_distances(R, h, fault_strike, fi2, fault_dip, dl, dw, nl, nw):
    """Distance from the site to the centre of every subfault, an (nl, nw) float32 array.

    Element [i - 1, j - 1] equals find_subfault_distance(R, h, fault_strike, fi2, fault_dip, dl, dw, i, j).
    The arithmetic is the same single-precision sequence evaluated on arrays.
    """
    R, h, fault_strike, fi2, fault_dip, dl, dw = (F(v) for v in (R, h, fault_strike, fi2, fault_dip, dl, dw))
    d2r = fm.pi() / F(180.0)
    a90 = d2r * (F(90.0) - fault_dip)
    phi2 = d2r * (fi2 - fault_strike)
    two, one = F(2.0), F(1.0)
    i = np.arange(1, nl + 1, dtype=F)[:, None]
    j = np.arange(1, nw + 1, dtype=F)[None, :]
    t1 = R * fm.cos(phi2) - (two * i - one) * dl / two
    t2 = R * fm.sin(phi2) - (two * j - one) * dw / two * fm.sin(a90)
    t3 = -h - (two * j - one) * dw / two * fm.cos(a90)
    return fm.sqrt(fm.power(t1, two) + fm.power(t2, two) + fm.power(t3, two)).astype(F)  # t**2. is powf
