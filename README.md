# REDSoX / GOSoX EA and MDP Calculators

**REDSoX/GOSoX Effective Area and Minimum Detectable Polarization Calculators**

Version: `3.0`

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

In addition to the dispersed first-order spectropolarimetric response, the calculators support an energy-dependent zeroth-order imaging response. For GOSoX, this response is evaluated over 0.2–4.0 keV.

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
* Separate zeroth-order imaging and first-order dispersed responses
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

If PyXspec is unavailable or its calculation fails, the code automatically falls back to an approximate photoelectric absorption prescription proportional to E⁻³. This approximation does not reproduce detailed absorption-edge structure and may affect predicted count rates, particularly for heavily absorbed sources.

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
│   └── grating_efficiency_extended.txt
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

Both commands evaluate the built-in benchmark sources using the corresponding instrument response. The console output reports:

* Zeroth-order count rate, `R0` (counts/s)
* First-order count rate within the selected wavelength band, `R1` (counts/s)
* First-order source counts for the specified exposure
* Band-limited 99% confidence minimum detectable polarization, `MDP99` (%)
* Inverse exposure time, `T_inv` (ks), calculated from the reported MDP

The default exposure is 300 s, the default wavelength band is 32–62 Å, and the default background rate is 0.002 counts/s.

The first-order count rate and MDP are evaluated within the selected polarimetric wavelength band (32–62 Å by default, corresponding to approximately 0.20–0.39 keV), while the extended GOSoX zeroth-order count rate is evaluated independently over 0.2–4.0 keV.

Before proceeding with custom source models, please check against the following validation table: 

## Validation and Benchmark Results

The following benchmark results provide a reference for checking the current GOSoX implementation.

The calculations use:

* Exposure: 300 s
* Polarimetric wavelength band: 32–62 Å
* Background: 0.002 counts/s
* Extended zeroth-order energy range: 0.2–4.0 keV

### GOSoX Benchmark Results

| Source | R₀ (cts/s) | R₁ (cts/s) | Counts | MDP₉₉,band (%) |
|---|---:|---:|---:|---:|
| RX J1856 | 0.6167 | 0.01352 | 4.05 | 244.34 |
| RX J0720 | 0.7038 | 0.00901 | 2.70 | 308.83 |
| PSR B0656 | 0.8835 | 0.01839 | 5.52 | 205.84 |
| Her X-1 | 26.3618 | 0.23214 | 69.64 | 55.28 |
| Mrk 421 | 52.4122 | 0.65227 | 195.68 | 32.88 |
| PKS 2155-304 | 9.2397 | 0.12334 | 37.00 | 76.10 |
| 3C 273 | 0.6162 | 0.00465 | 1.39 | 465.15 |
| Ark 564 | 1.8647 | 0.01136 | 3.41 | 269.94 |
| Mrk 478 | 1.0302 | 0.01631 | 4.89 | 219.98 |

Where:

* **R₀** = zeroth-order count rate (counts/s)
* **R₁** = first-order count rate in the selected wavelength band (counts/s)
* **Counts** = first-order source counts during the specified exposure
* **MDP₉₉,band** = band-limited 99% confidence minimum detectable polarization, expressed as a percentage

MDP values greater than 100% indicate that the observation does not provide a useful polarization constraint at the specified exposure.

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

The default observing parameters are:

| Parameter | Default | Description |
|---|---|---|
| `--lam1` | 32.0 | Lower wavelength bound (Å) |
| `--lam2` | 62.0 | Upper wavelength bound (Å) |
| `--exptime` | 300.0 | Exposure time (s) |
| `--bg` | 0.002 | Background count rate (counts/s) |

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

The benchmark source table also reports `T_inv (ks)`, the exposure recovered from the reported band-limited MDP. 

---

## Output

The calculators generate effective-area and modulation-factor tables in the `outputs/` directory and print source count rates and polarization sensitivity results to the terminal.

### Effective Area Table

```text
outputs/effective_area.txt
```

Columns:

* Wavelength (Å)
* Lower-beam first-order effective area (cm²)
* Upper-beam first-order effective area (cm²)

The two effective-area columns correspond to the lower and upper polarized beams, not different diffraction orders.

The saved effective areas are expressed in cm². Internally, the corresponding effective-area arrays include the wavelength-bin width for numerical count-rate summation.

### Modulation Factor Table

```text
outputs/modulation_factor.txt
```

Columns:

* Wavelength (Å)
* Lower-beam modulation factor
* Upper-beam modulation factor

### Console Output

The benchmark source table reports:

| Column | Description |
|---|---|
| `R0 (cts/s)` | Zeroth-order count rate |
| `R1 (cts/s)` | First-order count rate in the selected band |
| `Counts` | First-order source counts during the exposure |
| `MDP99 (%)` | Band-limited 99% confidence MDP in percent |
| `T_inv (ks)` | Exposure time recovered by inverting the calculated band-limited MDP |

The code also computes the full-band MDP internally. In the benchmark table, only the band-limited MDP is displayed.

Instrument diagnostics include the geometric collecting area, detector/filter throughput range, and integrated effective-area grasp values.

For GOSoX, the zeroth-order response is calculated independently over 0.2–4.0 keV.

---

## Data Files

The `data/` directory contains the instrument response files used to construct the REDSoX and GOSoX effective areas.

| File | Purpose |
|---|---|
| `ml_redsox_40.txt` | Multilayer reflectivity for one polarized beam |
| `ml_redsox_50.txt` | Multilayer reflectivity for the other polarized beam |
| `ccd097.txt` | Detector quantum efficiency |
| `aluminum_transmission.txt` | Aluminum optical blocking filter transmission |
| `polyimide_transmission.txt` | Polyimide optical blocking filter transmission |
| `Si_4um_deep_for_MDP.tsv` | CAT-grating diffraction efficiencies as a function of wavelength and incidence angle |
| `redsoxAreaInf.txt` | Energy-dependent mirror effective area used for the extended GOSoX zeroth-order response |
| `grating_efficiency_extended.txt` | Energy-dependent zeroth-order grating efficiency |

### Instrument Response Assumptions

The dispersed GOSoX response is constructed using:

* A geometric collecting area incorporating mirror and grating obscuration factors.
* First-order CAT-grating diffraction efficiency evaluated near a 0.7° incidence angle.
* Separate multilayer reflectivities for the two polarized beams.
* Detector quantum efficiency and optical blocking filter transmission.
* Modulation factors for the two polarized beams.

The extended zeroth-order response uses a separate energy-dependent mirror effective-area table and zeroth-order grating efficiency.

Although the grating efficiency table contains additional diffraction-order information, the current dispersed GOSoX MDP calculation uses first order. Higher-order contributions are not included in the standard MDP results.

Please verify that the adopted response files and throughput assumptions are appropriate for the instrument configuration you would like to model.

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
