# REDSoX / GOSoX EA and MDP Calculators

**REDSoX/GOSoX Effective Area and Minimum Detectable Polarization Calculators**

Version: `4.0`  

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

The GOSoX version 4.0 includes first- and third-order spectropolarimetric responses, a separate energy-dependent zeroth-order imaging response over 0.2–4.0 keV, and an observing-plan calculator. The REDSoX implementation is unchanged.

This software is intended for scientific and educational use and comes with ABSOLUTELY NO WARRANTY.

---

## Features

### Instrument Performance

* Wavelength-dependent effective areas
* Modulation factor calculations
* Instrument throughput diagnostics
* Full-band MDP calculations
* User-defined wavelength-band MDP calculations
* Extended zeroth-order effective area over 0.2–4.0 keV for GOSoX
* Separate zeroth-order imaging and dispersed responses
* GOSoX nominal and updated grating configurations, with third-order sensitivity in the updated configuration
* GOSoX detailed and IDL-reference polarimetric mirror models
* Selectable GOSoX polarimetric detector QE proxies and optional optical blocking filter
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

The calculators preferentially use the XSPEC `TBabs` absorption model with Wilms et al. (`wilm`) abundances and Verner (`vern`) cross sections. The hydrogen column density, `--nh`, is specified in cm⁻².

For the built-in analytical spectra, if PyXspec is unavailable or its absorption calculation fails, the code automatically falls back to an approximate photoelectric absorption prescription proportional to E⁻³. This approximation does not reproduce detailed absorption-edge structure and may affect predicted count rates, particularly for heavily absorbed sources. The GOSoX `--model xspec` and `--xcm` interfaces require a working PyXspec installation and do not have an analytical fallback.

---

## Repository Structure

```text
MDP/
├── mdp_redsox.py
├── mdp_gosox.py
├── README.md
├── LICENSE
├── .gitignore
├── data/
│   ├── ml_redsox_40.txt
│   ├── ml_redsox_50.txt
│   ├── ccd097.txt
│   ├── aluminum_transmission.txt
│   ├── polyimide_transmission.txt
│   ├── Si_4um_deep_for_MDP.tsv
│   ├── redsoxAreaInf.txt
│   ├── grating_efficiency_extended.txt
│   ├── Si_4_v2.tsv
│   ├── gsense400sqbsi.txt
│   ├── test_diskbb.xcm
│   └── test_composite.xcm
└── outputs/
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

Both commands evaluate the built-in benchmark sources using the corresponding instrument response. The default exposure is 300 s. REDSoX retains its existing 32–62 &Aring; band and 0.002 counts/s background. GOSoX uses the configuration-dependent bands and calculated background described below.

### GOSoX Instrument Configuration

| Option | Default | Description |
|---|---|---|
| `--config` | `updated` | `nominal` (0.7°) or `updated` (0.9°) grating configuration |
| `--mirror-model` | `detailed` | Tabulated mirror area or `idl` reference prescription |
| `--lam1` | Configuration dependent | Lower wavelength bound(s), &Aring; |
| `--lam2` | Configuration dependent | Upper wavelength bound(s), &Aring; |
| `--bg` | Calculated | Total polarimetric background rate, counts/s |
| `--detector` | `ccd097` | Conservative OTS CIS120 QE proxy or `gsense` for an optimistic delta-doped CIS120 proxy |
| `--polarimetric-filter` | Off | Apply the optical blocking filter to the polarimetric response |
| `--zero-obscuration` | Off | Retained for compatibility; grating obscuration is always applied to zeroth order |

| Configuration | Lower-grating spectrum (&Aring;) | Higher-grating spectrum (&Aring;) | Polarized orders |
|---|---|---|---|
| Nominal | 31–62 | 31–62 | First |
| Updated | 21–64 | 17.9–54.7 | First + third |

Wavelength bounds are lower-inclusive and upper-exclusive. Supply one value for both spectra or two values in lower-grating, higher-grating order. These selection bands do not imply nonzero effective area at every wavelength.

```bash
python3 mdp_gosox.py samples --config nominal --mirror-model idl
python3 mdp_gosox.py samples --lam1 35 --lam2 50
```

The zeroth-order response remains independent of the polarimetric configuration and wavelength selection.

## Validation and Benchmark Results

### GOSoX Benchmark Results

The following results were obtained with PyXspec, the updated configuration, detailed mirror, CCD097 QE, no polarimetric filter, 300 s exposure, default wavelength bounds, and calculated background of approximately 0.00086433649 counts/s. The zeroth-order energy range is 0.2–4.0 keV.

| Source | Zero (cts/s) | Pol. (cts/s) | Pol. counts | MDP99 (%) |
|---|---:|---:|---:|---:|
| RX J1856 | 0.0780858 | 0.00976487 | 2.93 | 279.75 |
| RX J0720 | 0.118114 | 0.007227 | 2.17 | 330.00 |
| PSR B0656 | 0.117297 | 0.0133022 | 3.99 | 236.99 |
| Her X-1 | 4.9685 | 0.203491 | 61.05 | 58.92 |
| Mk 421 | 9.38575 | 0.505543 | 151.66 | 37.31 |
| PKS 2155 | 1.60939 | 0.0944301 | 28.33 | 86.63 |
| 3C 273 | 0.129682 | 0.00388387 | 1.17 | 470.36 |
| Ark 564 | 0.390902 | 0.010679 | 3.20 | 266.99 |
| Mk 478 | 0.166794 | 0.0120899 | 3.63 | 249.35 |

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

The `--nh` parameter specifies the hydrogen column density in cm⁻². For power-law models, the normalization is the photon flux density at 1 keV, in photons cm⁻² s⁻¹ keV⁻¹.

The default REDSoX observing parameters are:

| Parameter | Default | Description |
|---|---|---|
| `--lam1` | 32.0 | Lower wavelength bound (&Aring;) |
| `--lam2` | 62.0 | Upper wavelength bound (&Aring;) |
| `--exptime` | 300.0 | Exposure time (s) |
| `--bg` | 0.002 | Background count rate (counts/s) |

GOSoX instead uses the configuration-dependent defaults listed above, with the same 300 s default exposure.

The examples below use the REDSoX script. To perform the corresponding calculation with GOSoX, replace `mdp_redsox.py` with `mdp_gosox.py`.

---

### Single Blackbody

Model:

`F_λ = Ω B_λ(T)`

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
| `--omega1` | Geometric normalization, (R/d)² |
| `--nh` | Hydrogen column density (cm⁻²) |

---

### Single Power Law

Model:

`F(E) = N E^{-Γ}`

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

`F_λ = Ω₁ B_λ(T₁) + Ω₂ B_λ(T₂)`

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

`F(E) = N₁ E^{-Γ₁} + N₂ E^{-Γ₂}`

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

`F(E) = Ω B(E,T) + N E^{-Γ}`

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

Here the XSPEC column density is in units of 10²² cm⁻², unlike the analytical `--nh` argument. The model is evaluated as a photon spectrum, not as counts folded through another telescope's response. The same source model is used for the imaging and polarized responses.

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
| `test_diskbb.xcm` | 8.142351 | 0.000121264 | 0.00413183 | 15008.499 |
| `test_composite.xcm` | 8.847805 | 0.000129601 | 0.00442201 | 13869.005 |

The diskbb XCM benchmark reproduces its manually specified equivalent to the displayed precision, using the default instrument configuration and a 2% target MDP. The composite XCM result is updated; its manual equivalent has not yet been rerun for version 4.0. These are illustrative spectra, not measured source fits.

Use `--xcm-group 2` to select the second data group of a saved fit (default: 1). The importer restores the saved model and parameter values, then reconstructs a photon model without refitting or using the original instrument response. Relative paths are resolved from the XCM file's directory. Full-session saves may require the original spectra and response files. The current importer supports one unnamed source model; multiple-data-group and linked-parameter fits have not yet been validated. Only restore trusted XCM files, which can contain executable XSPEC commands.

---

## Observing Plan (GOSoX)

The `obsplan` mode evaluates the 20-source IDL catalog, comprising 28 visits, with individual target MDPs and visit multiplicities.

```bash
python3 mdp_gosox.py obsplan
python3 mdp_gosox.py obsplan --detector gsense
python3 mdp_gosox.py obsplan --config updated --mirror-model idl
python3 mdp_gosox.py obsplan --config nominal --mirror-model idl
python3 mdp_gosox.py obsplan --obs-efficiency 0.40 --mission-years 1.0
```

The default observing efficiency is 0.35 and allocated mission duration is 0.5 years. The table reports exposure per visit and total science exposure per source. Required mission duration is total science exposure divided by observing efficiency, converted to years of 365 days. The fractional mission margin is `1 - required duration / allocated duration`.

### Observing-plan benchmarks

| Python configuration | Science exposure (ks) | Required duration (yr) | Mission margin (%) |
|---|---:|---:|---:|
| Nominal, IDL mirror | Pending | Pending | Pending |
| Updated, IDL mirror | Pending | Pending | Pending |
| Updated, detailed mirror | 6490.357 | 0.588022 | -17.60 |

The updated detailed-mirror result uses PyXspec absorption, default CCD097 QE and default mission assumptions. IDL-mirror benchmarks are pending for version 4.0. The original IDL durations are 4.160019 and 0.428014 years for nominal and updated configurations, respectively. In pre-4.0 development tests with the IDL mirror, 16 of 20 source exposures agreed within 6% in both configurations. Larger discrepancies for heavily absorbed sources remain unresolved; absorption differences are a leading hypothesis, not a confirmed explanation. These are development benchmarks, not final mission forecasts.

---

## Output

The calculators write response tables in `outputs/` and print sensitivity results to the terminal. Files with the same name are overwritten on subsequent runs; retain copies when comparing configurations.

### GOSoX Response Tables

| File | Columns |
|---|---|
| `effective_area_mirror.txt` | Wavelength (&Aring;), energy (keV), mirror area, area after throughput (cm²) |
| `effective_area_zeroth_order.txt` | Energy (keV), imaging effective area (cm²) |
| `effective_area_first_order.txt` | Wavelength (&Aring;), lower/higher grating spectrum and total first-order areas (cm²) |
| `effective_area_third_order.txt` | Wavelength (&Aring;), lower/higher grating spectrum and total third-order areas (cm²) |
| `effective_area_polarized_total.txt` | Wavelength (&Aring;), lower/higher grating spectrum and total combined areas (cm²) |
| `effective_area.txt` | Wavelength (&Aring;), selected-band low/high first-order areas (cm²); legacy format |
| `modulation_factor.txt` | Wavelength (&Aring;), lower/higher grating spectrum modulation factors |

The order-specific and combined tables contain the full configured response before user-defined wavelength selection. Internally the polarized areas include the wavelength-bin width for count-rate summation; saved areas are in cm². REDSoX retains its existing `effective_area.txt` and `modulation_factor.txt` formats with two polarized-beam columns.

### Console Output

GOSoX reports the instrument configuration, mirror model, detector QE proxies, polarimetric filter status, background, wavelength bounds and integrated effective areas (cm² &Aring; for polarization and cm² keV for imaging). The sample table reports zeroth-order and polarized rates, expected polarized source counts, selected-band MDP and recovered exposure. Custom calculations additionally report first- and third-order rates and both full-band and selected-band MDPs. The observing plan is printed to the terminal.

For REDSoX, the existing `R0`, `R1`, `Counts`, `MDP99` and `T_inv` terminology is retained; `R1` refers to first-order counts per second in the selected band.

---

## Data Files

| File | Purpose |
|---|---|
| `ml_redsox_40.txt` | Higher-grating spectrum multilayer reflectivity |
| `ml_redsox_50.txt` | Lower-grating spectrum multilayer reflectivity |
| `ccd097.txt` | Detector QE; default GOSoX imaging and conservative polarimetric proxy |
| `gsense400sqbsi.txt` | Optional optimistic GOSoX polarimetric detector QE proxy |
| `aluminum_transmission.txt` | Aluminum optical blocking filter transmission |
| `polyimide_transmission.txt` | Polyimide optical blocking filter transmission |
| `Si_4um_deep_for_MDP.tsv` | Legacy CAT-grating diffraction efficiencies |
| `Si_4_v2.tsv` | Updated GOSoX grating efficiencies, orders 0–4 |
| `redsoxAreaInf.txt` | Tabulated mirror effective area |
| `grating_efficiency_extended.txt` | Broadband grating efficiencies; zeroth order used for imaging |
| `test_diskbb.xcm` | Model-only absorbed disk benchmark |
| `test_composite.xcm` | Model-only absorbed disk plus Comptonization benchmark |

### GOSoX Instrument Response Assumptions

* The detailed polarimetric mirror uses the tabulated REDSoX mirror area scaled by 227/409 for the three-shell GOSoX mirror. The table already includes reflectivity, mounting obscuration and contamination losses. The IDL-reference option uses 183.8 cm² below 0.852 keV and zero above the cutoff, with an additional mounting transmission of 0.918. Both apply grating support throughput factors of 0.78 × 0.81 × 0.83.
* The polarimetric response uses CCD097 QE by default as a conservative proxy for the off-the-shelf CIS120. GSENSE QE is selectable as an optimistic proxy for a delta-doped CIS120, with unity QE assumed above 1 keV. Neither curve is a measured CIS120 calibration. Optical blocking filter transmission is excluded by default and can be enabled with `--polarimetric-filter`.
* First-order response is restricted to 31–62 &Aring; in both nominal spectra and 31–64 / 31–54.7 &Aring; in the updated lower/higher grating spectra, with detector gaps at 55.2–57.5 and 46.6–48.6 &Aring; respectively.
* Updated third-order reflectivities increase linearly from 2.25% to 2.8% over 21.2–27 &Aring; (lower gratings) and from 3.1% to 3.9% over 17.9–22.8 &Aring; (higher gratings). The modulation factors are 0.95 and 0.92 for the lower and higher grating spectra, respectively, for both orders.
* Broadband imaging uses the scaled REDSoX mirror table, broadband grating efficiencies, grating support throughput factors, CCD097 QE, and an optical blocking filter consisting of 200 nm aluminum and an 83% transmissive mesh. Mirror area is held constant below 0.3 keV.
* Background is estimated from the IDL particle and sky prescriptions using the nominal response, unless overridden by `--bg`.

### Development Status and Outstanding Calibration Questions

Forward/inverse sensitivity, analytical and PyXspec spectra, model-only XCM import, and observing-plan calculations have been tested. Standalone XSPEC disk photon fluxes agree with the Python evaluation within 0.1%. Absolute instrument calibration and exact IDL numerical equivalence remain unvalidated.

Version 4.0 incorporates the revised mirror, grating, detector and filter prescriptions. The catalog retains the original IDL absorption behavior for QQ Vul and EX Hya and corrects the omitted absorption for 1H 0419. The remaining discrepancies with the original IDL absorption calculations require further investigation. Multiple-data-group XCM validation is deferred.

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
