# REDSoX / GOSoX EA and MDP Calculators

**REDSoX/GOSoX Effective Area and Minimum Detectable Polarization Calculators**

GOSoX version: `4.0-dev`  
REDSoX: existing implementation (unchanged in this update)

Authors: Swati Ravi, Niko Kopparapu, and Herman Marshall

---

## Overview

The REDSoX and GOSoX MDP Calculators are a pair of Python tools for estimating the soft X-ray spectropolarimetric performance of the REDSoX and GOSoX missions.

The code computes:

* Effective area curves
* Modulation factor curves
* Instrument throughput diagnostics
* Source count rates
* Minimum Detectable Polarization at 99% confidence (MDP99)

for both a built-in library of astrophysical sources and user-defined source models.

The instrument response is constructed from:

* Mirror collecting area
* Grating efficiencies
* Multilayer reflectivities
* Detector quantum efficiency
* Optical blocking filter transmission

The resulting response is folded through a source spectrum to estimate count rates and polarization sensitivity.

The GOSoX development version includes first- and third-order spectropolarimetric responses, a separate energy-dependent zeroth-order imaging response over 0.2â4.0 keV, and an observing-plan calculator. The REDSoX implementation is unchanged.

This software is intended for scientific and educational use and comes with ABSOLUTELY NO WARRANTY.

---

## Features

### Instrument Performance

* Wavelength-dependent effective areas
* Modulation factor calculations
* Instrument throughput diagnostics
* Full-band MDP calculations
* User-defined wavelength-band MDP calculations
* Extended zeroth-order effective area over 0.2â4.0 keV for GOSoX
* Separate zeroth-order imaging and dispersed responses
* GOSoX nominal and updated grating configurations, with third-order sensitivity in the updated configuration
* GOSoX detailed and IDL-reference polarimetric mirror models
* GOSoX 20-source observing plan with configurable observing efficiency and mission duration
* Energy-dependent mirror effective area and zeroth-order grating efficiency
* Zeroth-order count-rate calculations for absorbed source spectra
* Exposure-time calculations for a user-specified target MDP
* Diagnostic reporting of instrument grasp and throughput

### Source Models

Built-in benchmark sources include:

* RX J1856
* RX J0720
* PSR B0656
* Her X-1
* Mrk 421
* PKS 2155-304
* 3C 273
* Ark 564
* Mrk 478

Custom source models include:

* Single blackbody
* Single power law
* Two blackbodies
* Two power laws
* Blackbody + power law
* GOSoX: XSPEC model expressions and saved XCM models (requires PyXspec)

---

## Installation

Clone the repository:

```bash
git clone https://github.com/swati-ravi/MDP.git
cd MDP
```


Install the required Python dependency:

```bash
python3 -m pip install numpy
```

For accurate interstellar absorption calculations, installation of **PyXspec** is strongly recommended. PyXspec is distributed with HEASoft/XSPEC and may require a separate installation and environment configuration. See the [official PyXspec documentation](https://heasarc.gsfc.nasa.gov/docs/software/xspec/python/html/).

The calculators preferentially use the XSPEC `TBabs` absorption model with Wilms et al. (`wilm`) abundances and Verner (`vern`) cross sections. The hydrogen column density, `--nh`, is specified in cmâ»Â².

For the built-in analytical spectra, if PyXspec is unavailable or its absorption calculation fails, the code automatically falls back to an approximate photoelectric absorption prescription proportional to Eâ»Â³. This approximation does not reproduce detailed absorption-edge structure and may affect predicted count rates, particularly for heavily absorbed sources. The GOSoX `--model xspec` and `--xcm` interfaces require a working PyXspec installation and do not have an analytical fallback.

---

## Repository Structure

```text
MDP/
âââ mdp_redsox.py
âââ mdp_gosox.py
âââ README.md
âââ LICENSE
âââ .gitignore
âââ data/
â   âââ ml_redsox_40.txt
â   âââ ml_redsox_50.txt
â   âââ ccd097.txt
â   âââ aluminum_transmission.txt
â   âââ polyimide_transmission.txt
â   âââ Si_4um_deep_for_MDP.tsv
â   âââ redsoxAreaInf.txt
â   âââ grating_efficiency_extended.txt
â   âââ Si_4_v2.tsv
â   âââ gsense400sqbsi.txt
â   âââ test_diskbb.xcm
â   âââ test_composite.xcm
âââ outputs/
```

---

## Usage

### Run Benchmark Sources for REDSoX

```bash
python3 mdp_redsox.py samples
```

### Run Benchmark Sources for GOSoX

```bash
python3 mdp_gosox.py samples
```

Both commands evaluate the built-in benchmark sources using the corresponding instrument response. The default exposure is 300 s. REDSoX retains its existing 32â62 Ã band and 0.002 counts/s background. GOSoX uses the configuration-dependent bands and calculated background described below.

### GOSoX Instrument Configuration

| Option | Default | Description |
|---|---|---|
| `--config` | `updated` | `nominal` (0.7Â°) or `updated` (0.9Â°) grating configuration |
| `--mirror-model` | `detailed` | Tabulated mirror area or `idl` reference prescription |
| `--lam1` | Configuration dependent | Lower wavelength bound(s), Ã |
| `--lam2` | Configuration dependent | Upper wavelength bound(s), Ã |
| `--bg` | Calculated | Total polarimetric background rate, counts/s |
| `--zero-obscuration` | Off | Apply additional throughput factors to the broadband zeroth-order response |

| Configuration | Low-energy channel (Ã) | High-energy channel (Ã) | Polarized orders |
|---|---|---|---|
| Nominal | 31â62 | 31â62 | First |
| Updated | 21â64 | 17.9â55 | First + third |

Wavelength bounds are lower-inclusive and upper-exclusive. Supply one value for both channels or two values in low-energy, high-energy order. These selection bands do not imply nonzero effective area at every wavelength.

```bash
python3 mdp_gosox.py samples --config nominal --mirror-model idl
python3 mdp_gosox.py samples --lam1 35 --lam2 50
```

The zeroth-order response remains independent of the polarimetric configuration and wavelength selection.

## Validation and Benchmark Results

### GOSoX Benchmark Results

The following results were obtained with PyXspec, the updated configuration, detailed mirror, 300 s exposure, default wavelength bounds, and calculated background of approximately 0.00086434821 counts/s. The zeroth-order energy range is 0.2â4.0 keV.

| Source | Zero (cts/s) | Pol. (cts/s) | Pol. counts | MDP99 (%) |
|---|---:|---:|---:|---:|
| RX J1856 | 0.616707 | 0.0235844 | 7.08 | 175.63 |
| RX J0720 | 0.703804 | 0.0166397 | 4.99 | 210.79 |
| PSR B0656 | 0.883485 | 0.0322275 | 9.67 | 149.47 |
| Her X-1 | 26.3618 | 0.451531 | 135.46 | 39.51 |
| Mk 421 | 52.4122 | 1.18518 | 355.55 | 24.35 |
| PKS 2155 | 9.23974 | 0.222702 | 66.81 | 56.25 |
| 3C 273 | 0.616164 | 0.00882242 | 2.65 | 295.71 |
| Ark 564 | 1.86468 | 0.0230007 | 6.90 | 178.26 |
| Mk 478 | 1.03024 | 0.0290029 | 8.70 | 157.79 |

All nine recovered exposures are 0.3000 ks. Polarized rates and counts include the enabled diffraction orders within the selected bands. MDP values above 100% indicate insufficient sensitivity at the specified exposure; the usual MDP expression is an asymptotic sensitivity estimate, especially at very low counts.

---

## Custom Source Models

Both calculators support user-defined absorbed source spectra.

General syntax:

```bash
python3 mdp_redsox.py custom [options]
```

or

```bash
python3 mdp_gosox.py custom [options]
```

Display the available command-line options:

```bash
python3 mdp_redsox.py custom --help
python3 mdp_gosox.py custom --help
```

The `--nh` parameter specifies the hydrogen column density in cmâ»Â². For power-law models, the normalization is the photon flux density at 1 keV, in photons cmâ»Â² sâ»Â¹ keVâ»Â¹.

The default REDSoX observing parameters are:

| Parameter | Default | Description |
|---|---|---|
| `--lam1` | 32.0 | Lower wavelength bound (Ã) |
| `--lam2` | 62.0 | Upper wavelength bound (Ã) |
| `--exptime` | 300.0 | Exposure time (s) |
| `--bg` | 0.002 | Background count rate (counts/s) |

GOSoX instead uses the configuration-dependent defaults listed above, with the same 300 s default exposure.

The examples below use the REDSoX script. To perform the corresponding calculation with GOSoX, replace `mdp_redsox.py` with `mdp_gosox.py`.

---

### Single Blackbody

Model:

`F_Î» = Î© B_Î»(T)`

Example:

```bash
python3 mdp_redsox.py custom \
    --name "RXJ-like" \
    --model blackbody \
    --nh 8e19 \
    --kt1 0.062 \
    --omega1 1e-29
```

Parameters:

| Parameter | Description |
|---|---|
| `--kt1` | Blackbody temperature (keV) |
| `--omega1` | Geometric normalization, (R/d)Â² |
| `--nh` | Hydrogen column density (cmâ»Â²) |

---

### Single Power Law

Model:

`F(E) = N E^{-Î}`

Example:

```bash
python3 mdp_redsox.py custom \
    --name "AGN-like" \
    --model powerlaw \
    --nh 1e20 \
    --norm1 0.05 \
    --slope1 2.7
```

Parameters:

| Parameter  | Description             |
| ---------- | ----------------------- |
| `--norm1`  | Power-law normalization |
| `--slope1` | Power-law photon index  |

---

### Two Blackbodies

Model:

`F_Î» = Î©â B_Î»(Tâ) + Î©â B_Î»(Tâ)`

Example:

```bash
python3 mdp_redsox.py custom \
    --model bb+bb \
    --nh 1e20 \
    --kt1 0.07 \
    --omega1 1e-29 \
    --kt2 0.17 \
    --omega2 1e-31
```

---

### Two Power Laws

Model:

`F(E) = Nâ E^{-Îâ} + Nâ E^{-Îâ}`

Example:

```bash
python3 mdp_redsox.py custom \
    --model pl+pl \
    --nh 5e20 \
    --norm1 0.01 \
    --slope1 2.5 \
    --norm2 0.003 \
    --slope2 3.6
```

---

### Blackbody + Power Law

Model:

`F(E) = Î© B(E,T) + N E^{-Î}`

Example:

```bash
python3 mdp_redsox.py custom \
    --model bb+pl \
    --nh 1e20 \
    --kt1 0.1 \
    --omega1 1e-30 \
    --norm1 0.01 \
    --slope1 2.0
```

---

## Exposure Time for a Target MDP

The calculators support inverse MDP calculations, allowing the exposure time required to reach a specified polarization sensitivity to be estimated.

Use the `--target-mdp` option to specify the desired 99% confidence MDP as a fraction.

For example, to calculate the exposure required to reach an MDP of 5% for a power-law source with GOSoX:

```bash
python3 mdp_gosox.py custom \
    --name AGN \
    --model powerlaw \
    --nh 1e20 \
    --norm1 0.05 \
    --slope1 2.7 \
    --target-mdp 0.05
```

The required exposure is calculated using the selected wavelength band, the source count rate, the modulation factors, and the specified background rate.

**Note:** The target MDP must be entered as a fraction. For example, `0.05` corresponds to 5%, not 0.05%.

The benchmark source table also reports the exposure recovered from the reported band-limited MDP (`Recovered (ks)` for GOSoX; `T_inv (ks)` for REDSoX). 

---

## XSPEC Spectral Models (GOSoX)

With PyXspec installed, specify an XSPEC expression and its parameter values in XSPEC order. Include absorption in the expression itself; do not supply a separate `--nh`.

```bash
python3 mdp_gosox.py custom \
    --name "BHXB" \
    --model xspec \
    --expression "TBabs*diskbb" \
    --params 0.5 0.7 1000 \
    --target-mdp 0.02
```

Here the XSPEC column density is in units of 10Â²Â² cmâ»Â², unlike the analytical `--nh` argument. The model is evaluated as a photon spectrum, not as counts folded through another telescope's response. The same source model is used for the imaging and polarized responses.

### Import an XSPEC Save File

Two model-only test files are included in `data/`:

```bash
python3 mdp_gosox.py custom \
    --name "Diskbb XCM Test" \
    --xcm data/test_diskbb.xcm \
    --target-mdp 0.02

python3 mdp_gosox.py custom \
    --name "Composite XCM Test" \
    --xcm data/test_composite.xcm \
    --target-mdp 0.02
```

The composite model is equivalent to:

```bash
python3 mdp_gosox.py custom \
    --name "Composite Manual Test" \
    --model xspec \
    --expression "TBabs*(diskbb+nthcomp)" \
    --params 0.5 0.7 1000 2.5 50 0.7 1 0 0.1 \
    --target-mdp 0.02
```

| Benchmark | Zero (cts/s) | First (cts/s) | Third (cts/s) | Exposure (ks) |
|---|---:|---:|---:|---:|
| `test_diskbb.xcm` | 28.532275 | 0.000249254 | 0.00599194 | 9675.244 |
| `test_composite.xcm` | 30.995314 | 0.000266391 | 0.00641298 | 8968.508 |

Both XCM benchmarks reproduce their manually specified equivalents to the displayed precision, using the default instrument configuration and a 2% target MDP. These are illustrative spectra, not measured source fits.

Use `--xcm-group 2` to select the second data group of a saved fit (default: 1). The importer restores the saved model and parameter values, then reconstructs a photon model without refitting or using the original instrument response. Relative paths are resolved from the XCM file's directory. Full-session saves may require the original spectra and response files. The current importer supports one unnamed source model; multiple-data-group and linked-parameter fits have not yet been validated. Only restore trusted XCM files, which can contain executable XSPEC commands.

---

## Observing Plan (GOSoX)

The `obsplan` mode evaluates the 20-source IDL catalog, comprising 28 visits, with individual target MDPs and visit multiplicities.

```bash
python3 mdp_gosox.py obsplan
python3 mdp_gosox.py obsplan --config updated --mirror-model idl
python3 mdp_gosox.py obsplan --config nominal --mirror-model idl
python3 mdp_gosox.py obsplan --obs-efficiency 0.40 --mission-years 1.0
```

The default observing efficiency is 0.35 and allocated mission duration is 0.5 years. The table reports exposure per visit and total science exposure per source. Required mission duration is total science exposure divided by observing efficiency, converted to years of 365 days. The fractional mission margin is `1 - required duration / allocated duration`.

### Observing-plan benchmarks

| Python configuration | Science exposure (ks) | Required duration (yr) | Mission margin (%) |
|---|---:|---:|---:|
| Nominal, IDL mirror | 19947.776 | 1.807257 | -261.45 |
| Updated, IDL mirror | 3988.098 | 0.361319 | 27.74 |
| Updated, detailed mirror | 2505.194 | 0.226969 | 54.61 |

These use PyXspec absorption and default mission assumptions. The original IDL durations are 4.160019 and 0.428014 years for nominal and updated configurations, respectively. With the IDL mirror, 16 of 20 source exposures agree within 6% in both configurations. Larger discrepancies for heavily absorbed sources remain unresolved; absorption differences are a leading hypothesis, not a confirmed explanation. These are development benchmarks, not final mission forecasts.

---

## Output

The calculators write response tables in `outputs/` and print sensitivity results to the terminal. Files with the same name are overwritten on subsequent runs; retain copies when comparing configurations.

### GOSoX Response Tables

| File | Columns |
|---|---|
| `effective_area_mirror.txt` | Wavelength (Ã), energy (keV), mirror area, area after throughput (cmÂ²) |
| `effective_area_zeroth_order.txt` | Energy (keV), imaging effective area (cmÂ²) |
| `effective_area_first_order.txt` | Wavelength (Ã), low/high channel and total first-order areas (cmÂ²) |
| `effective_area_third_order.txt` | Wavelength (Ã), low/high channel and total third-order areas (cmÂ²) |
| `effective_area_polarized_total.txt` | Wavelength (Ã), low/high channel and total combined areas (cmÂ²) |
| `effective_area.txt` | Wavelength (Ã), selected-band low/high first-order areas (cmÂ²); legacy format |
| `modulation_factor.txt` | Wavelength (Ã), low/high channel modulation factors |

The order-specific and combined tables contain the full configured response before user-defined wavelength selection. Internally the polarized areas include the wavelength-bin width for count-rate summation; saved areas are in cmÂ². REDSoX retains its existing `effective_area.txt` and `modulation_factor.txt` formats with two polarized-beam columns.

### Console Output

GOSoX reports the instrument configuration, mirror model, background, wavelength bounds and integrated effective areas (cmÂ² Ã for polarization and cmÂ² keV for imaging). The sample table reports zeroth-order and polarized rates, expected polarized source counts, selected-band MDP and recovered exposure. Custom calculations additionally report first- and third-order rates and both full-band and selected-band MDPs. The observing plan is printed to the terminal.

For REDSoX, the existing `R0`, `R1`, `Counts`, `MDP99` and `T_inv` terminology is retained; `R1` refers to first-order counts per second in the selected band.

---

## Data Files

| File | Purpose |
|---|---|
| `ml_redsox_40.txt` | High-energy channel multilayer reflectivity |
| `ml_redsox_50.txt` | Low-energy channel multilayer reflectivity |
| `ccd097.txt` | Legacy detector QE, retained for GOSoX broadband imaging |
| `gsense400sqbsi.txt` | Updated GOSoX polarimetric detector QE |
| `aluminum_transmission.txt` | Aluminum optical blocking filter transmission |
| `polyimide_transmission.txt` | Polyimide optical blocking filter transmission |
| `Si_4um_deep_for_MDP.tsv` | Legacy CAT-grating diffraction efficiencies |
| `Si_4_v2.tsv` | Updated GOSoX grating efficiencies, orders 0â4 |
| `redsoxAreaInf.txt` | Tabulated mirror effective area |
| `grating_efficiency_extended.txt` | Broadband grating efficiencies; zeroth order used for imaging |
| `test_diskbb.xcm` | Model-only absorbed disk benchmark |
| `test_composite.xcm` | Model-only absorbed disk plus Comptonization benchmark |

### GOSoX Instrument Response Assumptions

* The detailed polarimetric mirror uses the tabulated mirror area. The IDL-reference option uses 183.8 cmÂ² below 0.852 keV and zero above the cutoff. Both apply throughput factors of 0.78 Ã 0.81 Ã 0.83 Ã 0.918.
* The polarimetric response uses GSENSE QE without optical blocking filter transmission, following the active IDL area calculation.
* First-order response is restricted to 31â62 Ã in both nominal channels and 31â64 / 31â55 Ã in the updated low/high channels, with detector gaps at 55.2â57.5 and 46.6â48.6 Ã respectively.
* Updated third-order reflectivities are linearly interpolated over 21.2â27 Ã (low) and 17.9â22.8 Ã (high). The modulation factors are 0.95 and 0.92 for the low and high channels, respectively, for both orders.
* Broadband imaging retains the legacy mirror and grating tables, CCD097 QE, and filter transmission (25 nm aluminum, 45 nm polyimide, factor 0.82). Mirror area is held constant below the tabulated lower energy bound. Additional throughput is optional via `--zero-obscuration`.
* Background is estimated from the IDL particle and sky prescriptions using the nominal response, unless overridden by `--bg`.

### Development Status and Outstanding Calibration Questions

Forward/inverse sensitivity, analytical and PyXspec spectra, model-only XCM import, and observing-plan calculations have been tested. Standalone XSPEC disk photon fluxes agree with the Python evaluation within 0.1%. 

Confirm the mirror table and throughput normalization, mirror extrapolation, broadband grating configuration, first-order cutoff, third-order reflectivity and modulation, detector QE and filter assumptions before using these predictions for final mission planning. The catalog retains the original IDL absorption behavior for QQ Vul, EX Hya and 1H 0419 pending confirmation. Multiple-data-group XCM validation is deferred.

---

## License

This is free research software provided as-is for scientific use. You are welcome to redistribute it under certain conditions. Licensed under the MIT License (see LICENSE file for details).

---

## Disclaimer

This software is provided as-is for scientific use.

ABSOLUTELY NO WARRANTY is provided.

---

## Contact

For questions, please contact

[swatir@mit.edu](mailto:swatir@mit.edu)

---

## Citation

If you use the REDSoX/GOSoX MDP Calculator in your research or publications, please cite the software using its Zenodo DOI:

**Ravi, S., Kopparapu, N., & Marshall, H. (2026).** *REDSoX/GOSoX MDP Calculator*. Zenodo. https://doi.org/10.5281/zenodo.22972157
s