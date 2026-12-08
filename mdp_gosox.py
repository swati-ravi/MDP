#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
GOSoX Effective Area + Minimum Detectable Polarization Calculator 

This code builds a wavelength-dependent GOSoX instrument response by
combining mirror throughput, multilayer reflectivities, detector quantum
efficiency, optical blocking filter transmission, and grating efficiencies.
It then writes effective-area and modulation-factor tables and evaluates
count rates and 99% confidence MDPs for a set of representative sources.

Required response files are expected in a ``data/`` subdirectory, and
generated effective-area products are written to an ``outputs/`` subdirectory.

Run built-in samples with:

    python3 mdp_gosox.py samples

Run a custom source with:

    python3 mdp_gosox.py custom --help
"""

import math
import os
import warnings
import numpy as np
from pathlib import Path
import argparse

HC_KEV_ANG = 12.3984193       # keV * Angstrom
ZERO_ORDER_EMIN = 0.20
ZERO_ORDER_EMAX = 4.00
ZERO_ORDER_DE = 0.005
MIRROR_AREA_SCALE = 227.0 / 409.0
CM_PER_PC = 3.0856776e18      # cm

__version__ = "4.0"
MDP_CONSTANT = 4.292
THROUGHPUT = 0.78 * 0.81 * 0.83
IDL_MOUNT_TRANSMISSION = 0.918

WELCOME_BANNER = f"""
============================================================
  Welcome to the GOSoX Sensitivity Calculator
  Version: {__version__}
------------------------------------------------------------
  Authors: Swati Ravi, Niko Kopparapu, and Herman Marshall
------------------------------------------------------------
  Effective Area and Minimum Detectable Polarization (MDP)
  Calculator for Soft X-ray Spectropolarimetry

  Copyright (C) 2026, the GOSoX Team.

  This software computes:
    • Effective areas
    • Modulation factors
    • Count rates
    • Minimum Detectable Polarizations (MDPs)

  License: This is free research software provided as-is for scientific use. 
  You are welcome to redistribute it under certain conditions. 
  Licensed under the MIT License (see LICENSE file for details).

  Disclaimer: This software is provided as-is with
  ABSOLUTELY NO WARRANTY.

  Contact: swatir@mit.edu
============================================================
"""

def load_two_cols_forgiving(fname):
    """
    Load the first two numeric columns from a text file.

    Lines that are empty, contain fewer than two columns, or cannot be
    parsed as floats are skipped automatically.

    Parameters
    ----------
    fname : str
        Path to the input file.

    Returns
    -------
    xs, ys : numpy.ndarray
        Arrays containing the first and second numeric columns.

    Raises
    ------
    ValueError
        If no valid numeric rows are found.
    """
    xs, ys = [], []
    with open(fname, "r") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split()
            if len(parts) < 2:
                continue
            try:
                xs.append(float(parts[0]))
                ys.append(float(parts[1]))
            except Exception:
                continue
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    if xs.size == 0:
        raise ValueError(f"{fname}: no numeric rows found.")
    return xs, ys


def idl_interpol(y, x, xnew):
    """
    Perform 1D linear interpolation in the style of IDL's INTERPOL function 
    Everyone Say: "Thanks, Herman"!!

    The input coordinates are sorted before interpolation to ensure
    monotonic ordering. Values requested outside the input range are
    assigned the nearest endpoint value rather than being extrapolated.

    Parameters
    ----------
    y : array-like
        Values defined at coordinates ``x``.
    x : array-like
        Input coordinates.
    xnew : array-like
        Coordinates at which to evaluate the interpolated values.

    Returns
    -------
    numpy.ndarray
        Interpolated values at ``xnew``.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xnew = np.asarray(xnew, dtype=float)
    order = np.argsort(x)
    x = x[order]
    y = y[order]
    return np.interp(xnew, x, y, left=y[0], right=y[-1])

def load_extended_zero_order_response(data_dir):
    """
    Load the energy-dependent mirror effective area and zeroth-order
    grating efficiency.

    The mirror effective area is held constant below 0.3 keV.
    """
    grating_file = data_dir / "grating_efficiency_extended.txt"
    mirror_file = data_dir / "redsoxAreaInf.txt"

    grating = np.loadtxt(grating_file)
    mirror = np.loadtxt(
        mirror_file,
        delimiter=",",
        skiprows=1
    )

    grating_energy = grating[:, 0]
    grating_eff0 = grating[:, 1]

    mirror_energy = mirror[:, 0]
    mirror_area = mirror[:, 1]

    # Ensure ascending energy order
    gsort = np.argsort(grating_energy)
    msort = np.argsort(mirror_energy)

    grating_energy = grating_energy[gsort]
    grating_eff0 = grating_eff0[gsort]

    mirror_energy = mirror_energy[msort]
    mirror_area = mirror_area[msort]

    energy0 = np.arange(
        ZERO_ORDER_EMIN,
        ZERO_ORDER_EMAX + ZERO_ORDER_DE / 2,
        ZERO_ORDER_DE
    )

    eff0 = np.interp(
        energy0,
        grating_energy,
        grating_eff0,
        left=0.0,
        right=0.0
    )

    area_mirror = np.interp(
        energy0,
        mirror_energy,
        mirror_area,
        left=mirror_area[0],
        right=0.0
    )

    area_mirror *= MIRROR_AREA_SCALE

    return energy0, area_mirror, eff0

def extended_zero_order_rate(energy0, area0_energy, photon_flux_energy):
    """
    Integrate the zeroth-order source count rate over photon energy.

    energy0: keV
    area0_energy: cm^2
    photon_flux_energy: photons cm^-2 s^-1 keV^-1
    """
    return float(np.trapz(
        photon_flux_energy * area0_energy,
        energy0
    ))

def bbspec(wave_angstrom, kT_keV):
    """
    Compute the blackbody photon flux spectrum as a function of wavelength.

    Returns the hemispherically integrated blackbody photon flux per unit
    wavelength at the emitting surface, assuming a unit geometric
    normalization (omega = 1). The spectrum is expressed in photon units
    rather than energy units.

    Parameters
    ----------
    wave_angstrom : array-like
        Wavelengths in Angstroms.
    kT_keV : float
        Blackbody temperature in keV.

    Returns
    -------
    numpy.ndarray
        Photon flux density in units of photons cm^-2 s^-1 Å^-1.

    Notes
    -----
    The geometric dilution factor (R/d)^2 is not included and should be
    applied separately when modeling a source at finite distance.
    """
    wave = np.asarray(wave_angstrom, dtype=float)

    # cgs constants
    c_cms = 2.99792458e10              # cm/s
    hc_erg_cm = 1.98644586e-16         # erg*cm
    kev_to_erg = 1.602176634e-9        # erg/keV

    lam_cm = wave * 1e-8               # Å -> cm
    kT_erg = float(kT_keV) * kev_to_erg

    x = hc_erg_cm / (lam_cm * kT_erg)

    out = np.empty_like(x)
    large = x > 50.0

    # Photon spectral radiance per wavelength per steradian:
    # N_λ = (2c/λ^4)/(exp(x)-1) [photons s^-1 cm^-2 sr^-1 cm^-1]
    # Flux over hemisphere: π N_λ
    # Convert per cm to per Å: multiply by 1e-8
    out[large] = np.pi * (2.0 * c_cms / lam_cm[large]**4) * np.exp(-x[large]) * 1e-8
    out[~large] = np.pi * (2.0 * c_cms / lam_cm[~large]**4) / np.expm1(x[~large]) * 1e-8

    out[~np.isfinite(out)] = 0.0
    return out

def photon_flux_per_energy(energy, model, nh, **params):
    """
    Return an absorbed photon spectrum in
    photons cm^-2 s^-1 keV^-1.
    """
    energy = np.asarray(energy, dtype=float)
    wave = HC_KEV_ANG / energy
    transmission = ism_tb(energy, nh)

    if model == "blackbody":
        nlam = params["omega"] * bbspec(wave, params["kt"])

    elif model == "bb+bb":
        nlam = (
            params["omega1"] * bbspec(wave, params["kt1"]) +
            params["omega2"] * bbspec(wave, params["kt2"])
        )

    elif model == "powerlaw":
        return (
            params["norm"] *
            energy ** (-params["slope"]) *
            transmission
        )

    elif model == "pl+pl":
        return (
            (
                params["norm1"] * energy ** (-params["slope1"]) +
                params["norm2"] * energy ** (-params["slope2"])
            ) * transmission
        )

    elif model == "broken_pl":
        pl1 = params["norm1"] * energy ** (-params["slope1"])
        pl2 = params["norm2"] * energy ** (-params["slope2"])

        return (
            transmission /
            (
                1.0 / np.clip(pl1, 1e-300, None) +
                1.0 / np.clip(pl2, 1e-300, None)
            )
        )

    elif model == "herx1":
        return (
            params["bbnorm"] * energy**2 /
            np.expm1(np.clip(energy / params["kt"], 1e-12, 700.0))
        ) * transmission

    else:
        raise ValueError(f"Unknown spectral model: {model}")

    # Convert photons/Angstrom to photons/keV.
    return nlam * (HC_KEV_ANG / energy**2) * transmission


def ism_tb_pyxspec(E_keV, NH_cm2, abund="wilm", xsect=None):
    """
    Compute the interstellar transmission using XSPEC's TBabs model.

    A temporary TBabs*powerlaw model with photon index 0 and normalization 1
    is evaluated through PyXspec so that the model output corresponds to the
    energy-dependent transmission fraction.

    Parameters
    ----------
    E_keV : array-like
        Energies in keV.
    NH_cm2 : float
        Hydrogen column density in cm^-2.
    abund : str, optional
        XSPEC abundance table (default: "wilm").
    xsect : str, optional
        XSPEC photoelectric cross-section table. If None, XSPEC's current
        setting is used.

    Returns
    -------
    numpy.ndarray
        Transmission fraction at each energy, ranging from 0 to 1.
    """
    import xspec
    xspec.Xset.abund = "wilm"
    xspec.Xset.xsect = "vern"

    E_keV = np.asarray(E_keV, dtype=float)
    if E_keV.ndim != 1:
        raise ValueError("E_keV must be a 1D array")

    xspec.Xset.chatter = 0
    xspec.Xset.logChatter = 0

    if abund is not None:
        xspec.Xset.abund = abund
    if xsect is not None:
        xspec.Xset.xsect = xsect

    try:
        xspec.AllModels.clear()
    except Exception:
        pass

    xspec.AllData.clear()
    m = xspec.Model("TBabs*powerlaw")
    nh_1e22 = float(NH_cm2) / 1e22
    m.setPars(nh_1e22, 0.0, 1.0)

    Emin = float(np.min(E_keV))
    Emax = float(np.max(E_keV))
    npts = int(len(E_keV))

    Emin = max(Emin, 1e-4)
    Emax = max(Emax, Emin * 1.0001)

    xspec.AllModels.setEnergies(f"{Emin} {Emax} {npts} lin")
    xspec.Plot.xAxis = "keV"
    xspec.Plot("model")

    mod_x = np.array(xspec.Plot.x(), dtype=float)
    mod_y = np.array(xspec.Plot.model(), dtype=float)

    trans = np.interp(E_keV, mod_x, mod_y, left=mod_y[0], right=mod_y[-1])
    trans[~np.isfinite(trans)] = 0.0
    return np.clip(trans, 0.0, 1.0)


def ism_tb_approx(E_keV, NH_cm2):
    """
    Compute an approximate interstellar transmission curve.

    Uses a simple photoelectric absorption model with
    sigma(E) = 3e-22 E^-3 cm^2, giving a transmission of
    exp(-NH * sigma). This is intended as a fast approximation
    and is less accurate than a full TBabs calculation.

    Parameters
    ----------
    E_keV : array-like
        Energies in keV.
    NH_cm2 : float
        Hydrogen column density in cm^-2.

    Returns
    -------
    numpy.ndarray
        Transmission fraction at each energy.
    """
    E_keV = np.asarray(E_keV, dtype=float)
    E_keV = np.clip(E_keV, 1e-3, None)
    sigma = 3.0e-22 * (E_keV ** -3.0)
    return np.exp(-NH_cm2 * sigma)


def ism_tb(E_keV, NH_cm2):
    """
    Compute interstellar absorption transmission.

    Uses the XSPEC TBabs model via PyXspec when available. If PyXspec
    cannot be imported or evaluated, falls back to a simple analytic
    approximation and issues a warning.

    Parameters
    ----------
    E_keV : array-like
        Energies in keV.
    NH_cm2 : float
        Hydrogen column density in cm^-2.

    Returns
    -------
    numpy.ndarray
        Transmission fraction at each energy.
    """
    try:
        import xspec  # noqa: F401
        return ism_tb_pyxspec(E_keV, NH_cm2)
    except Exception as e:
        warnings.warn(f"pyXspec TBabs failed — using approximate ISM model. Reason: {e}")
        return ism_tb_approx(E_keV, NH_cm2)

def read_eff_tsv(fname):
    """Read the updated wavelength-angle grid for orders 0 through 4."""
    data = np.loadtxt(fname)
    wave, wi = np.unique(data[:, 0], return_inverse=True)
    theta, ti = np.unique(data[:, 1], return_inverse=True)
    if data.shape[1] != 7 or len(data) != len(wave)*len(theta) or len(set(zip(wi, ti))) != len(data):
        raise ValueError("Invalid grating calibration grid")
    orders = []
    for col in range(2, 7):
        grid = np.empty((len(wave), len(theta)))
        grid[wi, ti] = data[:, col]
        orders.append(grid)
    return 10*wave, theta, *orders

def band_masks(wave, lam1, lam2):
    lower = np.broadcast_to(lam1, (2,))
    upper = np.broadcast_to(lam2, (2,))
    if np.any(lower >= upper):
        raise ValueError("Invalid wavelength bounds")
    return tuple((wave >= a)&(wave < b) for a,b in zip(lower,upper))


def mdp_gosox(
    wave, nlam, lam1, lam2,
    area1_lam_lo, area1_lam_hi,
    modfactor_lo, modfactor_hi,
    exptime, bg, src_name, verbose=True
):
    """
    Compute GOSoX polarized count rates and minimum detectable polarization.

    Calculates the polarized count rate, total source counts, and 99%
    confidence minimum detectable polarization (MDP) using the
    wavelength-dependent effective areas and modulation factors for the
    two polarized diffraction beams. MDPs are reported for both the full
    wavelength range and a user-specified wavelength band.

    The zeroth-order count rate is calculated separately using the
    extended energy-dependent instrument response and is not included
    in this function.

    Parameters
    ----------
    wave : array-like
        Wavelength grid in Angstroms.
    nlam : array-like
        Source photon spectrum in photons cm^-2 s^-1 Angstrom^-1.
    lam1, lam2 : float
        Lower and upper wavelength limits for the band-limited MDP.
    area1_lam_lo, area1_lam_hi : array-like
        Wavelength-integrated effective-area arrays for the lower and
        upper grating spectra, respectively.
    modfactor_lo, modfactor_hi : array-like
        Modulation factors for the lower and upper polarized beams.
    exptime : float
        Exposure time in seconds.
    bg : float
        Background count rate in counts s^-1.
    src_name : str
        Source name used in the printed summary.
    verbose : bool, optional
        If True, print the calculated count rates and MDPs.

    Returns
    -------
    rate1 : float
        Polarized source count rate within the selected wavelength
        band, in counts s^-1.
    counts : float
        Total polarized source counts within the selected band.
    mdp : float
        Full-band 99% confidence minimum detectable polarization,
        expressed as a fraction.
    mdp_band : float
        Band-limited 99% confidence minimum detectable polarization,
        expressed as a fraction.

    Notes
    -----
    The effective-area arrays include the wavelength-bin width, so
    count rates are calculated by summation rather than numerical
    integration over wavelength.

    The MDP calculation includes the specified background count rate
    and weights the two polarized beams by their squared modulation
    factors. The full-band MDP uses the entire input wavelength grid,
    while the band-limited MDP includes wavelengths satisfying
    lam1 <= wavelength < lam2.

    An infinite MDP is returned if the source count rate or
    modulation-weighted denominator is zero.
    """
    wave = np.asarray(wave, dtype=float)
    nlam = np.asarray(nlam, dtype=float)
    area1_lam_lo = np.asarray(area1_lam_lo, dtype=float)
    area1_lam_hi = np.asarray(area1_lam_hi, dtype=float)
    modfactor_lo = np.asarray(modfactor_lo, dtype=float)
    modfactor_hi = np.asarray(modfactor_hi, dtype=float)

    lo_mask, hi_mask = band_masks(wave, lam1, lam2)

    rate1_lam_lo = nlam * area1_lam_lo
    rate1_lam_hi = nlam * area1_lam_hi

    rate1_tot = np.sum(rate1_lam_lo + rate1_lam_hi)
    rate1 = np.sum(rate1_lam_lo[lo_mask]) + np.sum(rate1_lam_hi[hi_mask])
    counts = exptime * rate1

    # Full-band MDP
    denom_full = np.sum(
        modfactor_lo**2 * rate1_lam_lo +
        modfactor_hi**2 * rate1_lam_hi
    )

    if rate1_tot <= 0 or denom_full <= 0:
        mdp = np.inf
    else:
        bg_factor = math.sqrt(1.0 + bg / rate1_tot)
        mdp_const = MDP_CONSTANT * bg_factor / math.sqrt(exptime)
        mdp = mdp_const / math.sqrt(denom_full)

    # Band-limited MDP
    denom_band = np.sum(
        modfactor_lo[lo_mask]**2 * rate1_lam_lo[lo_mask]
    ) + np.sum(modfactor_hi[hi_mask]**2 * rate1_lam_hi[hi_mask]
    )

    if rate1 <= 0 or denom_band <= 0:
        mdp_band = np.inf
    else:
        bg_factor = math.sqrt(1.0 + bg / rate1)
        mdp_const = MDP_CONSTANT * bg_factor / math.sqrt(exptime)
        mdp_band = mdp_const / math.sqrt(denom_band)

    if verbose:
        print(f"  {'Source':<42} {src_name}")
        print(f"  {'Polarized count rate (selected band)':<42} {rate1:.6g} cts/s")
        print(f"  {'Expected polarized source counts':<42} {counts:,.2f}")
        print(f"  {'Full-band MDP (99% confidence)':<42} {mdp:.4%}")
        print(f"  {'Selected-band MDP (99% confidence)':<42} {mdp_band:.4%}")

    return rate1, counts, mdp, mdp_band

def detector_qe(data_dir, energy, detector):
    """CCD097 and GSENSE proxies for OTS and delta-doped CIS120, respectively."""
    filename = "ccd097.txt" if detector == "ccd097" else "gsense400sqbsi.txt"
    qe_e, qe = load_two_cols_forgiving(data_dir / filename)
    values = np.clip(idl_interpol(qe, qe_e, energy), 0, 1)
    if detector == "gsense":
        values = np.where(energy > 1.0, 1.0, values)
    return values


def optical_blocking_filter(data_dir, energy):
    """83% transmissive mesh with 200 nm of aluminum."""
    al_energy, al_trans = load_two_cols_forgiving(data_dir / "aluminum_transmission.txt")
    al = np.clip(idl_interpol(al_trans, 0.001 * al_energy, energy), 0, 1)
    return 0.83 * al**2


def build_effective_areas(data_dir, wave, config="updated", mirror_model="detailed",
                          detector="ccd097", polarimetric_filter=False):
    """Return bin-integrated polarized areas and instrument diagnostics."""
    dlam = wave[1] - wave[0]
    energy = HC_KEV_ANG / wave
    mirror = np.loadtxt(data_dir / "redsoxAreaInf.txt", delimiter=",", skiprows=1)
    if mirror_model == "idl":
        mirror_area = np.where(energy < 0.852, 183.8, 0.0)
    else:
        mirror_area = MIRROR_AREA_SCALE * idl_interpol(mirror[:, 1], mirror[:, 0], energy)
    geom_area = mirror_area * THROUGHPUT
    if mirror_model == "idl":
        geom_area *= IDL_MOUNT_TRANSMISSION
    detqe = detector_qe(data_dir, energy, detector)
    if polarimetric_filter:
        detqe *= optical_blocking_filter(data_dir, energy)
    gw, theta, e0, e1, e2, e3, e4 = read_eff_tsv(data_dir / "Si_4_v2.tsv")
    mu_lo, mu_hi = np.full_like(wave, .95), np.full_like(wave, .92)
    def reflectivity(filename, mu):
        w, r = load_two_cols_forgiving(data_dir / filename)
        ratio = (1-mu)/(1+mu)
        return np.clip(idl_interpol(r, w, wave)*.97*(1+ratio)/(.97+.03*ratio)*.853, 0, 1)
    rlo = reflectivity("ml_redsox_50.txt", mu_lo)
    rhi = reflectivity("ml_redsox_40.txt", mu_hi)
    def efficiency(grid, angle):
        idx = np.flatnonzero(np.isclose(theta, angle))
        if len(idx) != 1:
            raise ValueError(f"Missing blaze angle {angle}")
        return np.clip(idl_interpol(grid[:, idx[0]], gw, wave), 0, 1)
    base = .5*dlam*geom_area*detqe
    def first(angle):
        lo = base*rlo*efficiency(e1, angle)
        hi = base*rhi*efficiency(e1, angle)
        lo[(wave > 55.2)&(wave < 57.5)] = 0
        hi[(wave > 46.6)&(wave < 48.6)] = 0
        return lo, hi
    nom_lo, nom_hi = first(.7)
    angle = .7 if config == "nominal" else .9
    lo, hi = first(angle)
    # Restrict first-order response to the instrument bandpass
    lo[(wave < 31.0) | (wave >= (62.0 if config == "nominal" else 64.0))] = 0.0
    hi[(wave < 31.0) | (wave >= (62.0 if config == "nominal" else 54.7))] = 0.0
    def third(a,b,ra,rb):
        return np.where((wave >= a)&(wave <= b), np.interp(wave,[a,b],[ra,rb]),0)
    o3lo = base*efficiency(e3,angle)*third(21.2,27,.0225,.028)
    o3hi = base*efficiency(e3,angle)*third(17.9,22.8,.031,.039)
    if config == "nominal":
        o3lo[:] = 0
        o3hi[:] = 0
    omega = (40/60*6/60)/3600/(180/np.pi)**2
    bg = 1.5e-5*(25/82)*(34+29)*3 + 540*.005*omega*np.sum(nom_lo+nom_hi)*.3**2/HC_KEV_ANG
    return lo, hi, o3lo, o3hi, mu_lo, mu_hi, geom_area, detqe, mirror_area, bg

def run_all_sources(
    wave, nrg, lam1, lam2,
    area1_lam_lo, area1_lam_hi,
    modfactor_lo, modfactor_hi,
    exptime, bg,
    energy0, area0_energy
):
    """
    Evaluate GOSoX performance for a set of representative astrophysical sources.

    For each source, a spectral model and interstellar absorption are applied
    to generate a photon spectrum, which is then passed to the GOSoX MDP
    calculator. Results include count rates, total counts, and full-band and
    band-limited minimum detectable polarizations.

    Parameters
    ----------
    wave, nrg : array-like
        Wavelength (Å) and energy (keV) grids.
    lam1, lam2 : float
        Wavelength limits for the band-limited MDP calculation.
    area1_lam_lo, area1_lam_hi: array-like
        GOSoX effective area arrays.
    modfactor_lo, modfactor_hi : array-like
        GOSoX modulation factor arrays.
    exptime : float
        Exposure time in seconds.
    bg : float
        Background count rate in counts s^-1.

    Returns
     Returns
    -------
    dict
        Dictionary keyed by source name. Each entry contains
        ``(rate1, counts, mdp, mdp_band)``.

    Notes
    -----
    Zeroth-order count rates are calculated separately over 0.20-4.00 keV
    using the extended energy-dependent effective area and are included
    in the printed results table.
    """
    results = {}
    spectra = {}
    extended_rates = {}
    
    # RX J1856
    src_name = "RX J1856"
    nh = 8.0e19
    kT_keV = 0.06228
    omega = (4.95e5 / (130.0 * CM_PER_PC)) ** 2
    ism = ism_tb(nrg, nh)
    nlam = omega * bbspec(wave, kT_keV) * ism
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "blackbody", nh,
            omega=omega, kt=kT_keV
        )
    )
    
    # RX J0720
    src_name = "RX J0720"
    nh = 0.886e20
    kT1_keV = 0.0924
    omega1 = (4.5e5 / (300.0 * CM_PER_PC)) ** 2
    omega2 = 0.0
    ism = ism_tb(nrg, nh)
    bb1 = omega1 * bbspec(wave, kT1_keV)
    bb2 = omega2 * bbspec(wave, 0.0 + 1e-6)  # omega2=0 => harmless
    nlam = (bb1 + bb2) * ism
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "bb+bb", nh,
            omega1=omega1, kt1=kT1_keV,
            omega2=omega2, kt2=1e-6
        )
    )

    # PSR B0656 (note: IDL label says 1e6 s, but IDL exptime var is set earlier)
    src_name = "PSR B0656"
    nh = 0.12e20
    kT1_keV = 0.0679
    kT2_keV = 0.170
    omega1 = (9.53e5 / (300.0 * CM_PER_PC)) ** 2
    omega2 = (0.373e5 / (300.0 * CM_PER_PC)) ** 2
    ism = ism_tb(nrg, nh)
    bb1 = omega1 * bbspec(wave, kT1_keV)
    bb2 = omega2 * bbspec(wave, kT2_keV)
    nlam = (bb1 + bb2) * ism
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "bb+bb", nh,
            omega1=omega1, kt1=kT1_keV,
            omega2=omega2, kt2=kT2_keV
        )
    )

    # Her X-1
    src_name = "Her X-1"
    norm = 0.0
    slope = 1.5
    nh = 1.5e20
    bbnorm = 440.0
    kt_keV = 0.11
    ism = ism_tb(nrg, nh)
    pl_eflux = norm * (nrg ** (-slope))
    bb_eflux = bbnorm * (nrg ** 2) / np.expm1(np.clip(nrg / kt_keV, 1e-12, 700.0))
    eflux = (pl_eflux + bb_eflux) * ism
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "herx1", nh,
            bbnorm=bbnorm, kt=kt_keV
        )
    )

    # Mk 421
    src_name = "Mk 421"
    norm = 0.25
    slope = 2.7
    nh = 1.45e20
    ism = ism_tb(nrg, nh)
    eflux = norm * (nrg ** (-slope)) * ism
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "powerlaw", nh,
            norm=norm, slope=slope
        )
    )

    # PKS 2155
    src_name = "PKS 2155"
    norm = 0.04
    slope = 2.8
    nh = 1.36e20
    ism = ism_tb(nrg, nh)
    eflux = norm * (nrg ** (-slope)) * ism
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "powerlaw", nh,
            norm=norm, slope=slope
        )
    )

    # 3C 273
    src_name = "3C 273"
    norm1 = 0.00996
    slope1 = 2.30
    norm2 = 0.0110
    slope2 = 1.44
    nh = 1.13e20
    ism = ism_tb(nrg, nh)
    pl1 = norm1 * (nrg ** (-slope1))
    pl2 = norm2 * (nrg ** (-slope2))
    eflux = ism / (1.0 / np.clip(pl1, 1e-300, None) + 1.0 / np.clip(pl2, 1e-300, None))
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "broken_pl", nh,
            norm1=norm1, slope1=slope1,
            norm2=norm2, slope2=slope2
        )
    )

    # Ark 564
    src_name = "Ark 564"
    norm1 = 10.0 * 0.001
    slope1 = 2.5
    norm2 = 3.3 * 0.001
    slope2 = 3.6
    nh = 5.6e20
    ism = ism_tb(nrg, nh)
    pl1 = norm1 * (nrg ** (-slope1))
    pl2 = norm2 * (nrg ** (-slope2))
    eflux = (pl1 + pl2) * ism
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "pl+pl", nh,
            norm1=norm1, slope1=slope1,
            norm2=norm2, slope2=slope2
        )
    )

    # Mk 478
    src_name = "Mk 478"
    norm1 = 3.3 * 0.001
    slope1 = 3.03
    norm2 = 0.28 * 0.001
    slope2 = 1.4
    nh = 9.8e19
    ism = ism_tb(nrg, nh)
    pl1 = norm1 * (nrg ** (-slope1))
    pl2 = norm2 * (nrg ** (-slope2))
    eflux = (pl1 + pl2) * ism
    nlam = (nrg ** 2) * eflux / HC_KEV_ANG
    results[src_name] = mdp_gosox(
        wave, nlam, lam1, lam2,
        area1_lam_lo, area1_lam_hi,
        modfactor_lo, modfactor_hi,
        exptime, bg, src_name, verbose=False
    )
    spectra[src_name] = nlam.copy()
    extended_rates[src_name] = extended_zero_order_rate(
        energy0, area0_energy,
        photon_flux_per_energy(
            energy0, "pl+pl", nh,
            norm1=norm1, slope1=slope1,
            norm2=norm2, slope2=slope2
        )
    )

    # Combined forward and inverse MDP results table
    print("\nGOSoX Sample Source Results")
    print("=" * 64)
    print(
        f"Exposure: {exptime:,.1f} s ({exptime / 1000.0:,.3f} ks)\n"
        f"Count rates and MDPs use the selected bands (except zeroth order).\n"
        f"Recovered exposure is calculated from the selected-band MDP."
    )
    print()

    header = (
        f"{'Source':<20} "
        f"{'Zero (cts/s)':>14} "
        f"{'Pol. (cts/s)':>14} "
        f"{'Pol. counts':>14} "
        f"{'MDP99 (%)':>12} "
        f"{'Recovered (ks)':>16}"
    )

    print(header)
    print("-" * len(header))

    for src_name, result in results.items():
        rate1, counts, mdp_full, mdp_band = result

        recovered_exptime = exposure_for_target_mdp(
            wave, spectra[src_name], lam1, lam2,
            area1_lam_lo, area1_lam_hi,
            modfactor_lo, modfactor_hi,
            bg, mdp_band
        )

        print(
            f"{src_name:<20} "
            f"{extended_rates[src_name]:14.6g} "
            f"{rate1:14.6g} "
            f"{counts:14,.2f} "
            f"{100.0 * mdp_band:12.2f} "
            f"{recovered_exptime / 1000.0:16,.4f}"
        )

    print("-" * len(header))
    return results

def run_observing_plan(wave, nrg, lam1, lam2,
                       area1_lam_lo, area1_lam_hi,
                       modfactor_lo, modfactor_hi, bg,
                       obs_efficiency=0.35, mission_years=0.5):
    """Evaluate the 20 active sources in runsources2.pro.

    The IDL spectral prescriptions, target MDPs and observation
    multiplicities are retained. Absorption and blackbody evaluation
    use the existing Python implementations.
    """
    if not 0 < obs_efficiency <= 1 or not np.isfinite(mission_years) or mission_years <= 0:
        raise ValueError("Observing efficiency must be in (0, 1] and mission duration positive.")

    def bb(kt, radius, distance):
        return (radius / (distance * CM_PER_PC))**2 * bbspec(wave, kt)

    def pl(norm, slope):
        return norm * nrg**(-slope)

    def thermal(norm, kt):
        return norm * nrg**2 / np.expm1(nrg / kt)

    def harmonic(a, b):
        return 1.0 / (1.0/a + 1.0/b)

    # Each entry: source, target MDP, visits, NH, unabsorbed spectrum.
    # Spectra are in photons per Angstrom after conversion where needed.
    jac = nrg**2 / HC_KEV_ANG
    catalog = [
        ("RX J1856", .10, 1, 8e19, bb(.06228, 4.95e5, 130)),
        ("RX J0720", .10, 1, .886e20, bb(.0924, 4.5e5, 300)),
        ("RX J1308", .10, 1, 1.6e20, bb(.0783, 6.7e5, 300)),
        ("PSR B0656", .10, 1, .12e20, bb(.0679, 9.53e5, 300) + bb(.170, .373e5, 300)),
        ("Her X-1", .05, 3, 1.5e20, jac * thermal(440., .11)),
        ("Mk 421", .08, 3, 1.45e20, jac * pl(.25, 2.7)),
        ("Mk 501", .08, 3, 1.69e20, jac * .045 * nrg**(-2.0 - .1*np.log(nrg))),
        ("PKS 2155", .08, 3, 1.36e20, jac * pl(.04, 2.8)),
        ("TOO blazar", .10, 1, 2e20, jac * harmonic(pl(.02, 2.30), pl(.0110, 1.44))),
        ("Mk 478", .05, 1, 9.8e19, jac * (pl(.0033, 3.03) + pl(.00028, 1.4))),
        # Apply the intended IDL absorption for 1H 0419.
        ("1H 0419", .05, 1, 2e20, jac * (pl(.0035, 1.88) + thermal(3300., .031) + thermal(6., .110) + thermal(.05, .252))),
        ("TOO TDE", .10, 1, 1.3e20, jac * harmonic(pl(.01, 2.61), pl(.003, 2.63))),
        # Use the NH actually passed to ism_tb in IDL.
        ("QQ Vul", .08, 1, 6e18, jac * pl(.00144, 5.53)),
        ("EX Hya", .08, 1, 6e18, jac * pl(.0169, 1.266)),
        ("Hz 43", .03, 1, 0., 4.2e-4 * (wave/50.)**(-9.)),
        ("Sco X-1", .02, 1, 1.17e21, jac * 27.4 * np.exp(-nrg/2.92)/nrg * 1.5),
        ("Cyg X-1", .02, 1, 5.3e21, 8.6e-29 * bbspec(wave, .35/2.)),
        ("XTE J1118+480", .02, 1, 8e19, jac * pl(.3, 1.92)),
        ("Swift J1727, hard", .02, 1, 3.5e21, jac * pl(68., 2.305)),
        ("Swift J1727, soft", .02, 1, 5e21, jac * pl(12.5, 3.65)),
    ]

    results = []
    for name, target, visits, nh, spectrum in catalog:
        nlam = spectrum * ism_tb(nrg, nh) if nh else spectrum
        exposure = exposure_for_target_mdp(
            wave, nlam, lam1, lam2,
            area1_lam_lo, area1_lam_hi,
            modfactor_lo, modfactor_hi, bg, target
        )
        results.append((name, target, visits, exposure, visits * exposure))

    print("\nGOSoX Observing Plan")
    print("=" * 64)
    header = (f"{'Source':<20} {'MDP99 (%)':>10} {'Visits':>7} "
              f"{'Exposure/visit (ks)':>20} {'Total (ks)':>16}")
    print(header)
    print("-" * len(header))
    for name, target, visits, exposure, total in results:
        print(f"{name:<20} {100*target:10.2f} {visits:7d} "
              f"{exposure/1000:20,.3f} {total/1000:16,.3f}")
    print("-" * len(header))
    total_time = sum(row[4] for row in results)
    duration = total_time / 86400. / obs_efficiency / 365.
    margin = (mission_years - duration) / mission_years
    print(f"  {'Number of sources':<42} {len(results)}")
    print(f"  {'Number of observations':<42} {sum(row[2] for row in results)}")
    print(f"  {'Total science exposure':<42} {total_time/1000:,.3f} ks")
    print(f"  {'Observing efficiency':<42} {obs_efficiency:.2%}")
    print(f"  {'Required mission duration':<42} {duration:.6f} years")
    print(f"  {'Allocated mission duration':<42} {mission_years:g} years")
    print(f"  {'Mission time margin':<42} {margin:.2%}")
    return results


def parse_args():
    """
    Parse command-line arguments for GOSoX sensitivity calculations.

    Supports two operating modes:

    - ``samples``: run the built-in benchmark source suite.
    - ``custom``: evaluate a user-defined source model.

    Custom sources may be specified as single- or two-component
    blackbody and/or power-law models, together with observing
    parameters such as wavelength band, exposure time, and
    background rate.

    Returns
    -------
    argparse.Namespace
        Parsed command-line arguments.
    """
    parser = argparse.ArgumentParser(
        description=(
            "Compute GOSoX effective areas, count rates, and "
            "99% confidence minimum detectable polarizations (MDPs)."
        ),
        epilog="""
    Examples:

      Run benchmark sources:
          python3 mdp_gosox.py samples

      Run a blackbody source:
          python3 mdp_gosox.py custom --name RXJ \
              --model blackbody \
              --nh 8e19 \
              --kt1 0.06 \
              --omega1 1e-29

      Run a power-law source:
          python3 mdp_gosox.py custom --name AGN \
              --model powerlaw \
              --nh 1e20 \
              --norm1 0.05 \
              --slope1 2.7
    """,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    subparsers = parser.add_subparsers(dest="mode", required=True)

    samples = subparsers.add_parser(
        "samples",
        help="Run the built-in benchmark source library.",
        description=(
            "Evaluate the built-in suite of neutron stars, AGN, "
            "blazars, and X-ray binaries."
        )
    )

    custom = subparsers.add_parser(
        "custom",
        help="Evaluate a user-defined source spectrum.",
        description=(
            "Construct an absorbed source spectrum and compute "
            "GOSoX count rates and minimum detectable polarizations."
        )
    )

    custom.add_argument("--name", type=str, default="Custom Source")
    custom.add_argument("--nh", type=float, default=None)
    model_input = custom.add_mutually_exclusive_group(required=True)
    model_input.add_argument(
        "--model",
        choices=["blackbody", "powerlaw", "bb+bb", "pl+pl", "bb+pl", "xspec"],
    )
    model_input.add_argument("--xcm", type=Path, help="Restore a trusted XSPEC save file.")
    custom.add_argument("--xcm-group", type=int, default=None, help="XSPEC data group to use (default: 1).")

    # Blackbody component 1
    custom.add_argument("--kt1", type=float)
    custom.add_argument("--omega1", type=float)

    # Blackbody component 2
    custom.add_argument("--kt2", type=float)
    custom.add_argument("--omega2", type=float)

    # Power-law component 1
    custom.add_argument("--norm1", type=float)
    custom.add_argument("--slope1", type=float)

    # Power-law component 2
    custom.add_argument("--norm2", type=float)
    custom.add_argument("--slope2", type=float)

    
    
    
    custom.add_argument(
        "--target-mdp",
        type=float,
        default=None,
        help="Target 99%% MDP as a fraction (e.g., 0.05 for 5%%). "
             "Calculates required exposure time instead of using --exptime."
    )
    custom.add_argument("--expression")
    custom.add_argument("--params", type=float, nargs="+")
    obsplan = subparsers.add_parser(
        "obsplan", help="Evaluate the 20-source IDL observing plan."
    )
    obsplan.add_argument("--obs-efficiency", type=float, default=0.35)
    obsplan.add_argument("--mission-years", type=float, default=0.5)
    for command in (samples, custom, obsplan):
        command.add_argument("--config", choices=["nominal", "updated"], default="updated")
        command.add_argument("--mirror-model", choices=["detailed", "idl"], default="detailed")
        command.add_argument("--detector", choices=["ccd097", "gsense"], default="ccd097",
                             help="Polarimetric QE proxy: OTS or delta-doped CIS120, respectively.")
        command.add_argument("--polarimetric-filter", action="store_true",
                             help="Apply the optical blocking filter to the polarimetric detectors.")
        command.add_argument("--lam1", type=float, nargs="+")
        command.add_argument("--lam2", type=float, nargs="+")
        if command is not obsplan:
            command.add_argument("--exptime", type=float, default=300.)
        else:
            command.set_defaults(exptime=300.)
        command.add_argument("--bg", type=float)
        command.add_argument("--zero-obscuration", action="store_true", help="Retained for compatibility; grating obscuration is now always applied to zeroth order")

    args = parser.parse_args()
    if args.mode == "custom":
        if args.xcm is not None:
            if any(getattr(args, key) is not None for key in (
                "nh", "expression", "params", "kt1", "omega1", "kt2",
                "omega2", "norm1", "slope1", "norm2", "slope2"
            )):
                parser.error("--xcm cannot be combined with manual spectral parameters")
            if args.xcm_group is not None and args.xcm_group < 1:
                parser.error("--xcm-group must be positive")
        elif args.xcm_group is not None:
            parser.error("--xcm-group requires --xcm")
    return args

def xspec_photon_spectrum(energy, expression, parameters):
    """
    Evaluate an XSPEC spectral model and return photon flux density
    in photons cm^-2 s^-1 keV^-1.
    """
    import xspec

    energy = np.asarray(energy, dtype=float)

    xspec.Xset.chatter = 0
    xspec.Xset.logChatter = 0
    xspec.Xset.abund = "wilm"
    xspec.Xset.xsect = "vern"

    xspec.AllModels.clear()
    xspec.AllData.clear()

    emin = max(0.001, float(energy.min()) * 0.95)
    emax = float(energy.max()) * 1.05
    nbins = max(5000, len(energy))

    xspec.AllModels.setEnergies(
        f"{emin} {emax} {nbins} log"
    )

    model = xspec.Model(expression)

    if parameters is not None:
        if len(parameters) != model.nParameters:
            raise ValueError(
                f"Model requires {model.nParameters} parameters, "
                f"but {len(parameters)} were supplied."
            )

        model.setPars(*parameters)

    # Spectrum index 0 is used when no data are loaded
    edges = np.asarray(model.energies(0), dtype=float)
    flux = np.asarray(model.values(0), dtype=float)

    # Convert integrated photon flux to photon flux density
    widths = np.diff(edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    photon_flux = flux / widths

    return np.interp(
        energy,
        centers,
        photon_flux,
        left=0.0,
        right=0.0
    )


def xcm_photon_spectrum(energy, filename, group=1):
    """Restore an XSPEC fit and evaluate its saved photon model without refitting.

    Supports a single unnamed source model. Linked parameters are evaluated
    before the original data and models are cleared. Relative paths in the
    save file are resolved from its parent directory.
    """
    import xspec

    filename = Path(filename).expanduser().resolve(strict=True)
    energy = np.asarray(energy, dtype=float)
    cwd = Path.cwd()
    try:
        os.chdir(filename.parent)
        xspec.Xset.chatter = 0
        xspec.Xset.logChatter = 0
        xspec.AllModels.clear()
        xspec.AllData.clear()
        xspec.Xset.abund = "wilm"
        xspec.Xset.xsect = "vern"
        xspec.Xset.restore(str(filename))
        sources = xspec.AllModels.sources
        if len(sources) != 1 or sources.get(1) != "":
            raise ValueError("XCM import requires one unnamed source model")
        if group > max(1, xspec.AllData.nGroups):
            raise ValueError(f"XSPEC data group {group} does not exist")
        saved = xspec.AllModels(group)
        expression = saved.expression
        parameters = [saved(i).values[0] for i in range(1, saved.nParameters + 1)]

        # Rebuild the photon model without the original instrument response.
        # Keep the abundance, cross-section and model settings from the save file.
        xspec.AllModels.clear()
        xspec.AllData.clear()
        emin = max(0.001, float(energy.min()) * 0.95)
        emax = float(energy.max()) * 1.05
        nbins = max(5000, len(energy))
        xspec.AllModels.setEnergies(f"{emin} {emax} {nbins} log")
        model = xspec.Model(expression)
        if model.nParameters != len(parameters):
            raise ValueError("Restored model parameter count changed")
        model.setPars(*parameters)
        edges = np.asarray(model.energies(0), dtype=float)
        flux = np.asarray(model.values(0), dtype=float)
        widths = np.diff(edges)
        centers = 0.5 * (edges[:-1] + edges[1:])
        return np.interp(energy, centers, flux / widths, left=0.0, right=0.0)
    finally:
        os.chdir(cwd)


def make_custom_source_spectrum(wave, nrg, args):
    """
    Construct a user-defined absorbed source spectrum.

    Generates a photon spectrum from one of several supported spectral
    models (blackbody, power law, two-blackbody, two-power-law, or
    blackbody plus power law) and applies interstellar absorption using
    the specified hydrogen column density.

    Parameters
    ----------
    wave : array-like
        Wavelength grid in Angstroms.
    nrg : array-like
        Energy grid in keV corresponding to ``wave``.
    args : argparse.Namespace
        Parsed command-line arguments containing the source model
        parameters and hydrogen column density.

    Returns
    -------
    numpy.ndarray
        Absorbed photon flux density in units of
        photons cm^-2 s^-1 Å^-1.

    Raises
    ------
    ValueError
        If the selected model is unknown or required model
        parameters are missing.
    """
    if getattr(args, "xcm", None) is not None:
        return xcm_photon_spectrum(nrg, args.xcm, args.xcm_group or 1)*nrg**2/HC_KEV_ANG
    if args.model == "xspec":
        if args.nh is not None:
            raise ValueError("Include absorption in the XSPEC expression, not --nh")
        return xspec_photon_spectrum(nrg, args.expression, args.params)*nrg**2/HC_KEV_ANG
    if args.nh is None:
        raise ValueError("Analytical models require --nh")
    ism = ism_tb(nrg, args.nh)

    if args.model == "blackbody":
        if args.kt1 is None or args.omega1 is None:
            raise ValueError("blackbody requires --kt1 and --omega1")
        nlam = args.omega1 * bbspec(wave, args.kt1)

    elif args.model == "powerlaw":
        if args.norm1 is None or args.slope1 is None:
            raise ValueError("powerlaw requires --norm1 and --slope1")
        eflux = args.norm1 * (nrg ** (-args.slope1))
        nlam = (nrg ** 2) * eflux / HC_KEV_ANG

    elif args.model == "bb+bb":
        if None in (args.kt1, args.omega1, args.kt2, args.omega2):
            raise ValueError("bb+bb requires --kt1 --omega1 --kt2 --omega2")
        bb1 = args.omega1 * bbspec(wave, args.kt1)
        bb2 = args.omega2 * bbspec(wave, args.kt2)
        nlam = bb1 + bb2

    elif args.model == "pl+pl":
        if None in (args.norm1, args.slope1, args.norm2, args.slope2):
            raise ValueError("pl+pl requires --norm1 --slope1 --norm2 --slope2")
        pl1 = args.norm1 * (nrg ** (-args.slope1))
        pl2 = args.norm2 * (nrg ** (-args.slope2))
        eflux = pl1 + pl2
        nlam = (nrg ** 2) * eflux / HC_KEV_ANG

    elif args.model == "bb+pl":
        if None in (args.kt1, args.omega1, args.norm1, args.slope1):
            raise ValueError("bb+pl requires --kt1 --omega1 --norm1 --slope1")
        bb = args.omega1 * bbspec(wave, args.kt1)
        pl_eflux = args.norm1 * (nrg ** (-args.slope1))
        pl_nlam = (nrg ** 2) * pl_eflux / HC_KEV_ANG
        nlam = bb + pl_nlam

    else:
        raise ValueError(f"Unknown model: {args.model}")

    return nlam * ism

def exposure_for_target_mdp(wave, nlam, lam1, lam2,
                            area1_lam_lo, area1_lam_hi,
                            modfactor_lo, modfactor_hi,
                            bg, target_mdp):
    """
    Calculate the exposure time required to reach a target 99% MDP
    within the selected wavelength band.

    target_mdp is a fraction (e.g., 0.05 for 5%).
    Returns exposure time in seconds.
    """
    if not np.isfinite(target_mdp) or target_mdp <= 0:
        raise ValueError("Target MDP must be a positive finite fraction.")

    lo_mask, hi_mask = band_masks(wave, lam1, lam2)

    rate_lo = nlam * area1_lam_lo
    rate_hi = nlam * area1_lam_hi

    rate1 = np.sum(rate_lo[lo_mask]) + np.sum(rate_hi[hi_mask])

    denom = np.sum(
        modfactor_lo[lo_mask]**2 * rate_lo[lo_mask]
    ) + np.sum(modfactor_hi[hi_mask]**2 * rate_hi[hi_mask]
    )

    if rate1 <= 0 or denom <= 0:
        raise ValueError("Source count rate or modulation denominator is zero.")

    exptime = (MDP_CONSTANT / target_mdp)**2 * (1.0 + bg / rate1) / denom

    return exptime

def main():
    """
    Generate GOSoX effective area products and evaluate source performance.

    Builds the instrument response on a wavelength grid, computes effective
    areas and modulation factors, writes response tables to disk, reports
    grasp diagnostics, and evaluates count rates and minimum detectable
    polarizations for a set of representative astrophysical sources.
    """
    args = parse_args()
    print(WELCOME_BANNER)
    
    base_dir = Path(__file__).resolve().parent
    data_dir = base_dir / "data"
    output_dir = base_dir / "outputs"
    output_dir.mkdir(exist_ok=True)

    # wavelength grid
    nwave = 5000
    wave = 10.0 + 0.02*np.arange(nwave)
    dlam = wave[1] - wave[0]
    nrg = HC_KEV_ANG / wave

    # Build EA arrays 
    a1lo, a1hi, a3lo, a3hi, modfactor_lo, modfactor_hi, geom_area, detqe_filt, mirror_area, default_bg = build_effective_areas(data_dir, wave, args.config, args.mirror_model, args.detector, args.polarimetric_filter)
    area1_lam_lo, area1_lam_hi = a1lo+a3lo, a1hi+a3hi
    # Extended zeroth-order response
    energy0, mirror_area0, grating_eff0 = load_extended_zero_order_response(
        data_dir
    )

    # CCD QE on the extended energy grid
    qe0 = detector_qe(data_dir, energy0, "ccd097")

    # Optical blocking filter on the extended energy grid
    obf0 = optical_blocking_filter(data_dir, energy0)

    # Full zeroth-order effective area, cm^2
    area0_energy = (
        mirror_area0 *
        grating_eff0 *
        qe0 *
        obf0
    )

    area0_energy = np.maximum(area0_energy, 0.0)


    area0_energy *= THROUGHPUT
    lam1 = args.lam1 or ([31.,31.] if args.config == "nominal" else [21.,17.9])
    lam2 = args.lam2 or ([62.,62.] if args.config == "nominal" else [64.,54.7])
    lo_mask, hi_mask = band_masks(wave, lam1, lam2)
    bg = default_bg if args.bg is None else args.bg
    exptime = args.exptime
    if bg < 0 or exptime <= 0:
        raise ValueError("Background must be nonnegative and exposure positive")
    print("Instrument Configuration")
    print("=" * 64)
    print(f"  {'Grating configuration':<42} {args.config.capitalize()}")
    print(f"  {'Polarimetric mirror model':<42} {args.mirror_model}")
    print(f"  {'Polarimetric detector QE proxy':<42} {args.detector}")
    print(f"  {'Zeroth-order detector QE proxy':<42} ccd097")
    print(f"  {'Polarimetric optical blocking filter':<42} {'On' if args.polarimetric_filter else 'Off'}")
    print(f"  {'Mirror area after throughput factors':<42} {geom_area.min():.6f} - {geom_area.max():.6f} cm^2")
    print(f"  {'Background count rate':<42} {bg:.8g} cts/s")
    print(f"  {'Zeroth-order integrated effective area':<42} {np.trapz(area0_energy, energy0):.6f} cm^2 keV")
    print(f"  {'Polarized integrated effective area':<42} {np.sum(area1_lam_lo[lo_mask])+np.sum(area1_lam_hi[hi_mask]):.6f} cm^2 A")
    print(f"  {'Lower-grating wavelength selection':<42} {np.broadcast_to(lam1, (2,))[0]:g} - {np.broadcast_to(lam2, (2,))[0]:g} A")
    print(f"  {'Higher-grating wavelength selection':<42} {np.broadcast_to(lam1, (2,))[1]:g} - {np.broadcast_to(lam2, (2,))[1]:g} A")
    print(f"  {'Zeroth-order energy band':<42} {ZERO_ORDER_EMIN:.2f} - {ZERO_ORDER_EMAX:.2f} keV")
    def save(name, columns, header):
        np.savetxt(output_dir / name, np.column_stack(columns), header=header, comments="")
    save("effective_area_mirror.txt", [wave,nrg,mirror_area,geom_area], "wave_A energy_keV mirror_cm2 throughput_cm2")
    save("effective_area_zeroth_order.txt", [energy0,area0_energy], "energy_keV EA0_cm2")
    for name,lo,hi in [("first_order",a1lo,a1hi),("third_order",a3lo,a3hi),("polarized_total",area1_lam_lo,area1_lam_hi)]:
        save(f"effective_area_{name}.txt", [wave,lo/dlam,hi/dlam,(lo+hi)/dlam], "wave_A EA_lo_cm2 EA_hi_cm2 EA_total_cm2")
    save("effective_area.txt", [wave,np.where(lo_mask,a1lo,0)/dlam,np.where(hi_mask,a1hi,0)/dlam], "wave_A EA1_lo_cm2 EA1_hi_cm2")
    save("modulation_factor.txt", [wave,modfactor_lo,modfactor_hi], "wave_A modfactor_lo modfactor_hi")

    if args.mode == "samples":
        print("\nEvaluating built-in sample sources...")
        _ = run_all_sources(
            wave, nrg, lam1, lam2,
            area1_lam_lo, area1_lam_hi,
            modfactor_lo, modfactor_hi,
            exptime, bg,
            energy0, area0_energy
        )

    elif args.mode == "obsplan":
        run_observing_plan(
            wave, nrg, lam1, lam2,
            area1_lam_lo, area1_lam_hi,
            modfactor_lo, modfactor_hi, bg,
            args.obs_efficiency, args.mission_years
        )

    elif args.mode == "custom":
        nlam = make_custom_source_spectrum(wave, nrg, args)

        # Evaluate the source on the extended zeroth-order energy grid
        wave0 = HC_KEV_ANG / energy0
        nlam0 = make_custom_source_spectrum(wave0, energy0, args)

        # Convert photons/Angstrom to photons/keV
        photon_flux0 = nlam0 * HC_KEV_ANG / energy0**2

        rate0_extended = extended_zero_order_rate(
            energy0, area0_energy, photon_flux0
        )
        
        if args.target_mdp is not None:
            exptime = exposure_for_target_mdp(
                wave, nlam, lam1, lam2,
                area1_lam_lo, area1_lam_hi,
                modfactor_lo, modfactor_hi,
                bg, args.target_mdp
            )
        print(f"\nSource Results: {args.name}")
        print("=" * 64)
        if args.xcm is not None:
            print(f"  {'XSPEC save file':<42} {args.xcm}")
            print(f"  {'XSPEC data group':<42} {args.xcm_group or 1}")
        if args.target_mdp is not None:
            print(f"  {'Target MDP (99% confidence)':<42} {args.target_mdp:.4%}")
            print(f"  {'Required exposure':<42} {exptime:,.3f} s ({exptime / 1000:,.3f} ks)")
        else:
            print(f"  {'Exposure':<42} {exptime:,.3f} s ({exptime / 1000:,.3f} ks)")

        print(
            f"  {'Zeroth-order count rate (0.20-4.00 keV)':<42} "
            f"{rate0_extended:.6f} cts/s"
        )

        print(f"  {'First-order count rate (selected band)':<42} {np.sum(nlam[lo_mask]*a1lo[lo_mask])+np.sum(nlam[hi_mask]*a1hi[hi_mask]):.6g} cts/s")
        print(f"  {'Third-order count rate (selected band)':<42} {np.sum(nlam[lo_mask]*a3lo[lo_mask])+np.sum(nlam[hi_mask]*a3hi[hi_mask]):.6g} cts/s")
        _ = mdp_gosox(
            wave, nlam, lam1, lam2,
            area1_lam_lo, area1_lam_hi,
            modfactor_lo, modfactor_hi,
            exptime, bg, args.name
        )


if __name__ == "__main__":
    main()
