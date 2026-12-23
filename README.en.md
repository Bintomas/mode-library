<div align="center">

# mode-library

**A waveguide mode library · EME stitching outside the solver**

Solve the modes of each wafer stack and cross-section shape once and store them; after that, changing a device's length or shape is a single matrix product.

<p>
  <a href="LICENSE"><img src="docs/img/badge-code.svg" alt="code: MIT"></a>
  <a href="LICENSE-DATA"><img src="docs/img/badge-data.svg" alt="data and docs: CC BY 4.0"></a>
  <a href="families"><img src="docs/img/badge-families.svg" alt="families"></a>
  <a href="families"><img src="docs/img/badge-sections.svg" alt="cross-sections"></a>
  <a href="modelib/__init__.py"><img src="docs/img/badge-deps.svg" alt="dependencies: NumPy only"></a>
</p>

[简体中文](README.md) · **English**

[Time saved](#how-much-time-it-saves) · [Problem](#what-problem-this-solves) · [Usage](#how-to-use-it) · [Data](#data) · [Method](#method) · [Validation](#how-far-it-has-been-validated) · [Scope](#scope-and-known-limitations) · [Contributing](#contributing-data-and-corrections) · [License](#copyright-and-license)

</div>

<div align="center">
<table>
<tr>
<td align="center"><b>~40&nbsp;000×&nbsp;faster</b><br><sub>one&nbsp;taper,&nbsp;19&nbsp;lengths:<br>4&nbsp;h&nbsp;45&nbsp;min&nbsp;in&nbsp;EME,<br>0.43&nbsp;s&nbsp;here</sub></td>
<td align="center"><b>≤&nbsp;0.002</b><br><sub>power&nbsp;difference&nbsp;from&nbsp;3D&nbsp;FDTD<br>for&nbsp;linear&nbsp;tapers,&nbsp;slope&nbsp;up&nbsp;to&nbsp;0.1</sub></td>
<td align="center"><b>8947&nbsp;cross&#8209;sections</b><br><sub>15&nbsp;families&nbsp;on&nbsp;thin&#8209;film<br>lithium&nbsp;niobate&nbsp;and&nbsp;tantalate</sub></td>
<td align="center"><b>NumPy&nbsp;only</b><br><sub>no&nbsp;solver&nbsp;call<br>at&nbsp;design&nbsp;time</sub></td>
</tr>
</table>
</div>

## How much time it saves

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/time.en.dark.svg">
    <img src="docs/img/time.en.svg" alt="The same task timed both ways: 4 h 45 min in Lumerical EME, 0.43 s with this project, about 40 000 times faster; building the family took 4 h 43 min, once">
  </picture>
</p>

The same task was timed both ways. It is the comparison made before the `ln400_rib_1310` family was released: a linear taper from 0.80 to 3.00 µm top width, 19 lengths (20–200 µm), TE0 and TM0 inputs.

| Approach | Time | Conditions |
|---|---|---|
| Lumerical EME | 4&nbsp;h&nbsp;45&nbsp;min | taper in 100 cells, 20 modes per cell, same mode-solver mesh as the library, one process |
| This project | 0.43&nbsp;s | one Python process, counted from interpreter start-up and loading the data; the numbers are the library values in the family's `validation.json` |
| This project, 1000 lengths of the same taper | 10&nbsp;s | as above, about 10 ms per length |

The two differ by a factor of about 40 000. How far the results agree is in [Validation](#how-far-it-has-been-validated).

The price is building the library: the 783 cross-sections of this family were solved by up to 32 parallel processes in 4 h 43 min in total, once. Building a family therefore costs about as much as this one taper in the solver; after that, no device and no sweep on this wafer stack and cross-section shape needs the modes solved again.

EME and the family build were timed on one desktop, the library on another. EME ran as one process because a single mode-solving task of this size does not get faster with more threads.

## What problem this solves

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/problem.en.dark.svg">
    <img src="docs/img/problem.en.svg" alt="The usual way solves the modes again for every device; this project solves them once, stores them, and each device is then a matrix product">
  </picture>
</p>

Simulating a slowly varying device with the eigenmode expansion (EME) method takes three steps:

1. slice the device into many cells and solve the modes of each cross-section;
2. compute the mode overlaps between neighbouring cells;
3. multiply the propagation phases and the interface overlap matrices to obtain the transmission of the whole device.

In our own design flows for thin-film lithium niobate and thin-film lithium tantalate devices, 75–89&nbsp;% of the EME time goes into step 1. Yet the modes of the same cross-section shape on the same wafer are solved again and again, across devices and across sweeps.

This project does step 1 once, ahead of time, and stores the result:

- for a fixed wafer stack and cross-section shape, lay out a grid over the width (later also gap, bend radius, …) and solve the modes once per grid point with a finite-difference eigenmode (FDE) solver;
- store only two things: the effective indices of the modes, and the overlap matrices between neighbouring grid points;
- at design time a device is a path on the grid plus a length for every step, and its transmission is a matrix product. No solver call is needed.

Changing the length, redistributing the lengths of the sections, or choosing another path only repeats the matrix product, which takes milliseconds, so it fits directly inside sweeps and optimisation loops.

## How to use it

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/usage.en.dark.svg">
    <img src="docs/img/usage.en.svg" alt="Four steps: pick a family, describe the device as a path, multiply to get the transfer matrix, read the power by mode name">
  </picture>
</p>

Clone the repository and run from its root; there is nothing to install. The third line is the self-check and takes about three seconds:

```bash
git clone https://github.com/Bintomas/mode-library.git
cd mode-library
python -m unittest discover -s tests
```

The example below computes a 40 µm long taper whose top width goes linearly from 1.00 µm to 4.00 µm, and reads the power fraction from TM0 in to TE1 out (the result is 0.0976):

```python
from modelib import load_family

family = load_family("families/lt600_ridge_1550")
path = [(0.0, 1.00), (40.0, 4.00)]       # (position along the device, top width) in µm; linear taper between points
matrix = family.transmission(path)        # transfer matrix, one matrix product
print(family.bound_modes(4.00))           # bound modes at this width: name -> column
power = family.power(matrix, 1.00, "TM0", 4.00, "TE1")
```

`bound_modes`, `mode_index` and `power` use bound modes by default. A mode is bound when its $`\mathrm{Re}(n_\mathrm{eff})`$ exceeds both of the following by at least $`10^{-4}`$:

- the slab edge: the largest $`\mathrm{Re}(n_\mathrm{eff})`$ among modes with ridge power fraction below 0.05;
- the SiO₂ index, read from `oxide_index` in the family's `family.json`. A fully etched cross-section has no slab, and the cladding mode that sets the edge in the solver window lies below SiO₂; this second value keeps modes that leak into the buried oxide from counting as bound.

The first call to `transmission` replaces the overlap matrices of all interfaces of the family by their nearest unitary matrices, once (about 0.2 s); every later call is only the matrix product (about 9 ms for the 300-step taper above and about 4 ms for 125 steps; 32 modes per cross-section, measured on our desktop).

The package depends only on NumPy. Repository layout:

| Directory | Contents |
|---|---|
| `modelib/` | the package: load a family, multiply along a path, look up modes by name |
| `families/` | data, one folder per family |
| `tests/` | self-checks (command above) |
| `docs/img/` | figures for this page: the explanatory figures are drawn schematics, the result figures are exported by Lumerical MODE |

## Data

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/data.en.dark.svg">
    <img src="docs/img/data.en.svg" alt="The five files of a family, and the two things stored: the modes of every cross-section and the overlap matrices between neighbours">
  </picture>
</p>

A family is one cross-section shape on one wafer stack. It lives in one folder containing:

- `sections.npz`: the parameter of every cross-section on the grid (e.g. top width), the effective indices of its modes, and labels such as polarization fraction;
- `overlaps.npz`: the overlap matrices between neighbouring cross-sections;
- `family.json`: the full cross-section definition (layer thicknesses, etch depth, sidewall angle, material models), the wavelength, the solver version, and the settings read back from the solver;
- `README.md`: a description of the family, its known numerical properties and its validation results;
- `validation.json`: the point-by-point data of the pre-release comparison.

Mode fields are not stored: for the ridge-waveguide families a single cross-section takes about 200 MB. All settings needed to regenerate them are recorded in `family.json`.

Released families:

<!-- families:start -->
| Family | Film | Cross-section | Top cladding | Wavelength | Sections&nbsp;×&nbsp;modes |
|---|---|---|---|---|---|
| [`ln400_rib_1310`](families/ln400_rib_1310/) | LN&nbsp;400&nbsp;nm | ridge | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_air_1310`](families/ln400_rib_air_1310/) | LN&nbsp;400&nbsp;nm | ridge | none | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_1550`](families/ln400_rib_1550/) | LN&nbsp;400&nbsp;nm | ridge | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_rib_air_1550`](families/ln400_rib_air_1550/) | LN&nbsp;400&nbsp;nm | ridge | none | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_1310`](families/ln400_strip400_1310/) | LN&nbsp;400&nbsp;nm | strip | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_air_1310`](families/ln400_strip400_air_1310/) | LN&nbsp;400&nbsp;nm | strip | none | 1310&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_1550`](families/ln400_strip400_1550/) | LN&nbsp;400&nbsp;nm | strip | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip400_air_1550`](families/ln400_strip400_air_1550/) | LN&nbsp;400&nbsp;nm | strip | none | 1550&nbsp;nm | 783&nbsp;×&nbsp;36 |
| [`ln400_strip200_1310`](families/ln400_strip200_1310/) | LN&nbsp;400&nbsp;nm | thin strip ¹ | SiO₂ | 1310&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`ln400_strip200_clad1_1310`](families/ln400_strip200_clad1_1310/) | LN&nbsp;400&nbsp;nm | thin strip ¹ | SiO₂ (1&nbsp;µm) | 1310&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`ln600_strip300_1550`](families/ln600_strip300_1550/) | LN&nbsp;600&nbsp;nm | thin strip ¹ | SiO₂ | 1550&nbsp;nm | 91&nbsp;×&nbsp;40 |
| [`lt600_ridge_1310`](families/lt600_ridge_1310/) | LT&nbsp;600&nbsp;nm | ridge | SiO₂ | 1310&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_ridge_1550`](families/lt600_ridge_1550/) | LT&nbsp;600&nbsp;nm | ridge | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_zcut_ridge_1550`](families/lt600_zcut_ridge_1550/) | LT&nbsp;600&nbsp;nm (Z&nbsp;cut) | ridge | SiO₂ | 1550&nbsp;nm | 783&nbsp;×&nbsp;32 |
| [`lt600_zcut_strip280s20_1550`](families/lt600_zcut_strip280s20_1550/) | LT&nbsp;600&nbsp;nm (Z&nbsp;cut) | thin strip ¹ | SiO₂ | 1550&nbsp;nm | 61&nbsp;×&nbsp;80 |

- **Film**: LN is thin-film lithium niobate, LT is thin-film lithium tantalate; the number is the film thickness. Families are X-cut (crystal Z in the film plane, across the waveguide) unless marked "Z cut" (crystal Z normal to the film). All families propagate along crystal Y, with a 4.7 µm buried oxide and 70° sidewalls.
- **Cross-section**: a ridge keeps a slab on both sides (LN: 200 nm ridge on a 200 nm slab; LT: 300 nm ridge on a 300 nm slab); a strip is fully etched through the film down to the buried oxide; a thin strip is what remains after the upper half of the film is removed everywhere and the lower half is etched in turn: through to the oxide on LN 400 (200 nm tall) and LN 600 (300 nm tall), or 280 nm deep on Z-cut LT 600, which leaves a 20 nm layer on both sides.
- **Top cladding**: the top of the SiO₂ cladding is 3 µm above the original film surface (1 µm for LN 600, LT and the family marked 1 µm in the table); "none" means air above the film.
- **Grid**: top width 0.18–8.00 µm, one cross-section every 10 nm. ¹ The thin-strip families use non-uniform steps (LN 400: 0.2115–1.20 µm with 3 µm cladding, 0.2017–1.20 µm with 1 µm cladding; LN 600: 0.182–1.00 µm; Z-cut LT 600: 0.2025–1.00 µm). The three LN families keep only the symmetry class that contains TE0; the LT family keeps both classes, 40 modes each.
<!-- families:end -->

The layer stack, wavelength and width range of every family are listed in [`families/index.json`](families/index.json); use it to check whether the cross-section you need is already here.

<p align="center">
  <img src="docs/img/lt600_ridge_1550_neff.jpg" width="820" alt="Real part of the effective index of the first 8 mode columns of lt600_ridge_1550 versus top width">
</p>

<p align="center"><sub>Real part of the effective index of the first 8 mode columns of <code>lt600_ridge_1550</code> versus top width; each curve is one column of the library. Exported directly by Lumerical MODE from the version before the switch to Malitson (SiO₂ from Palik); with the current data the effective indices in the plot change by at most 7e-6, which is not visible.</sub></p>

<!-- materials:start -->
**Material data**: every family uses the four material models below; the values each family uses at its wavelength are also given at the top of its README.

| Material | Used for | Source | 1310&nbsp;nm | 1550&nbsp;nm |
|---|---|---|---|---|
| LiNbO₃ | film of the LN families | Zelmon et al., Sellmeier equations | n<sub>o</sub>&nbsp;2.219967<br>n<sub>e</sub>&nbsp;2.145121 | n<sub>o</sub>&nbsp;2.211111<br>n<sub>e</sub>&nbsp;2.137560 |
| LiTaO₃ | film of the LT family | Bond | n<sub>o</sub>&nbsp;2.12670<br>n<sub>e</sub>&nbsp;2.13036 | n<sub>o</sub>&nbsp;2.11895<br>n<sub>e</sub>&nbsp;2.12280 |
| SiO₂ | buried oxide, top cladding | Malitson, Sellmeier equation for fused silica | 1.446804 | 1.444024 |
| Si | substrate | Palik, from the Lumerical material database | 3.506853 | 3.476380 |

References: D. E. Zelmon, D. L. Small, D. Jundt, *J. Opt. Soc. Am. B* **14**, 3319 (1997); W. L. Bond, *J. Appl. Phys.* **36**, 1674 (1965); I. H. Malitson, *J. Opt. Soc. Am.* **55**, 1205 (1965).

Solver: the FDE solver of Ansys Lumerical MODE 2026 R1; exceptions: `ln400_strip400_1310`, `ln400_strip400_air_1310`, `lt600_ridge_1310` (MODE 2025 R2 FDE); `ln400_strip200_1310`, `ln400_strip200_clad1_1310`, `ln600_strip300_1550`, `lt600_zcut_strip280s20_1550` (modes taken from the EME cell modes of MODE 2025 R2). Each family is solved at a single wavelength.

Exception: `ln600_strip300_1550` uses a constant 1.444 for SiO₂ (the 1550&nbsp;nm value above rounded to three decimals, lower by 0.000024).

The SiO₂ data are for fused silica, not measured values of a deposited film (PECVD, thermal oxide, ...); if your process differs, check the index before using the data.
<!-- materials:end -->

## Method

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/method.en.dark.svg">
    <img src="docs/img/method.en.svg" alt="The device is cut into sections: a propagation phase per mode inside each section, the nearest unitary matrix of the overlap at each interface, all multiplied into the transfer matrix">
  </picture>
</p>

Let the device pass through $`N`$ cross-sections with $`M`$ modes kept in each. The transfer matrix from the input modal amplitudes $`\mathbf{a}_{\text{in}}`$ to the output amplitudes $`\mathbf{a}_{\text{out}}`$ is

```math
\mathbf{T} = \mathbf{P}_N\,\mathbf{U}_{N-1}\,\mathbf{P}_{N-1}\cdots\mathbf{U}_1\,\mathbf{P}_1,
\qquad
\mathbf{P}_k = \mathrm{diag}\!\left(e^{\,i k_0 n_{k,m} L_k}\right)
```

where $`k_0 = 2\pi/\lambda`$ is the vacuum wavenumber, $`n_{k,m}`$ is the effective index of mode $`m`$ in cross-section $`k`$ (complex; the imaginary part gives the loss), $`L_k`$ is the length of cell $`k`$, and $`\mathbf{U}_k`$ is the interface matrix between cross-sections $`k`$ and $`k+1`$. The power transmission from mode $`n`$ to mode $`m`$ is $`|T_{mn}|^2`$.

The interface matrix comes from the overlap between the modes of neighbouring cross-sections. The overlap between mode $`n`$ on the left and mode $`m`$ on the right is

```math
O_{mn} = \frac{\tfrac14\displaystyle\int\left(\mathbf{E}^{L}_{n}\times\mathbf{H}^{R*}_{m} + \mathbf{E}^{R*}_{m}\times\mathbf{H}^{L}_{n}\right)\cdot\hat{\mathbf{x}}\;\mathrm{d}A}{\sqrt{N^{R}_{m}\,N^{L}_{n}}},
\qquad
N = \tfrac12\,\mathrm{Re}\!\int\left(\mathbf{E}\times\mathbf{H}^{*}\right)\cdot\hat{\mathbf{x}}\;\mathrm{d}A
```

where $`\mathbf{E}`$ and $`\mathbf{H}`$ are the modal electric and magnetic fields, the superscripts $`L`$ and $`R`$ denote the left and right cross-sections, $`\hat{\mathbf{x}}`$ is the propagation direction, the integrals run over the whole cross-section, and $`N`$ is the power carried by the mode.

Multiplying the raw $`\mathbf{O}_k`$ does not work. With perfectly matched layers (PML) around the cross-section, most of the $`M`$ modes are radiation modes of the simulation window. They are not power-orthogonal to each other, the singular values of $`\mathbf{O}_k`$ exceed 1 (1.3–1.7 in our validation case), and the product over a hundred-odd interfaces diverges. Here every $`\mathbf{O}_k`$ is replaced by the unitary matrix closest to it:

```math
\mathbf{O}_k = \mathbf{W}\,\boldsymbol{\Sigma}\,\mathbf{V}^{\dagger}
\;\;\Longrightarrow\;\;
\mathbf{U}_k = \mathbf{W}\,\mathbf{V}^{\dagger}
```

that is, take the singular value decomposition of $`\mathbf{O}_k`$, drop the singular values $`\boldsymbol{\Sigma}`$ and keep the product of the two unitary factors. Each interface then neither creates nor loses power; loss comes only from the imaginary part of the effective indices.

Only forward propagation is computed; reflections are not included.

## How far it has been validated

The test case is the taper section of a thin-film lithium tantalate polarization rotator: 125 width steps, 20 modes per cross-section, 1550 nm. Reference values come from the EME solver of Ansys Lumerical MODE. Every "difference" below is an absolute difference of a power transmission (a number between 0 and 1).

| Comparison | Difference between stitching and the solver |
|---|---|
| The selected design, mode conversion efficiency | below 0.0001 |
| Same structure, fundamental-mode through transmission | 0.0001 |
| 9 control structures (3 structures at 0.9×, 1.0× and 1.1× length) | at most 0.0017 |
| 3640 candidate structures at 3 lengths each, 10920 values | median 0.0002–0.0005; 99&nbsp;% within 0.0031; maximum 0.021–0.026, on structures whose conversion efficiency is itself poor |

Timing (measured on our desktop machines):

| Approach | One structure |
|---|---|
| Solve the modes again in the solver, then propagate | about 27 minutes |
| Reuse the solved modes in the solver, propagate only | about 4 s |
| This project, matrix product in single-process Python | 1.0–1.5 ms |

<!-- validation:start -->
Each family was compared again before release; the point-by-point numbers are in each family's `README.md` and `validation.json`. "Slope" is the change in top width of a linear taper divided by its length; "difference" is again the absolute difference in power transmission.

**Thin-film lithium niobate families** against Lumerical EME (taper divided into 100 cells): linear taper 0.80 → 3.00 µm, slopes 0.011–0.11, 19 lengths (20–200 µm); `ln400_strip400_1310` uses 0.80 → 3.50 µm, slopes 0.013–0.14. The table gives the largest difference over the 19 lengths.

| Family | TE0 → TE0 | TM0 → TM0 | TM0 → TE1 |
|---|---|---|---|
| `ln400_rib_1310` | 0.000046 | 0.0017 | 0.0017 |
| `ln400_rib_air_1310` | 0.000082 | 0.0019 | 0.0018 |
| `ln400_rib_1550` | 0.000037 | 0.00089 | 0.00089 |
| `ln400_rib_air_1550` | 0.000068 | 0.0012 | 0.0013 |
| `ln400_strip400_1310` | 0.00042 | 0.00032 | 0.00016 |
| `ln400_strip400_air_1310` | 0.00068 | 0.00066 | 0.00047 |
| `ln400_strip400_1550` | 0.00045 | 0.00028 | 0.00020 |
| `ln400_strip400_air_1550` | 0.00032 | 0.0021 | 0.0015 |

`ln400_strip200_1310` is compared on a three-segment taper (top width 0.21 → 0.30 → 0.60 → 1.20 µm) over 261 combinations of segment lengths: median difference 0.00038, all within 0.0049; within 0.0013 when the first two segments are both longer than 10 µm.

`ln400_strip200_clad1_1310` is compared on a three-segment taper (top width 0.20 → 0.30 → 0.60 → 1.20 µm) over 261 combinations of segment lengths: median difference 0.00043, all within 0.0033; within 0.0014 when the first two segments are both longer than 10 µm.

`ln600_strip300_1550` is compared on a three-segment taper (top width 0.18 → 0.30 → 0.60 → 1.00 µm) over 267 combinations of segment lengths: median difference 0.00067, all within 0.0066; within 0.0046 when the first two segments are both longer than 10 µm.

`lt600_zcut_strip280s20_1550` is compared on a two-segment taper (top width 0.20 → 0.35 → 1.00 µm) over 66 combinations of segment lengths: TE0 median difference 0.00032, all within 0.0014, within 0.00067 when the first segment is at least 40 µm and the second at least 20 µm; TM0 median difference 0.00079, all within 0.0018, within 0.0011 when the first segment is at least 40 µm and the second at least 20 µm.

**The three thin-film lithium tantalate ridge families** against 3D FDTD (core override mesh 40/20/20 nm): three linear tapers (0.50 → 4.00, 1.00 → 4.00, 0.18 → 1.00 µm), 4 lengths each, slopes 0.008–0.7. The difference grows with slope; the table gives the largest difference over all channels in each slope range:

| Family (by slope) | ≤&nbsp;0.09 | 0.15–0.175 | 0.30–0.35 | 0.60–0.70 |
|---|---|---|---|---|
| `lt600_ridge_1310` | 0.0020 | 0.011 | 0.025 | 0.048 |
| `lt600_ridge_1550` | 0.0019 | 0.0066 | 0.020 | 0.037 |
| `lt600_zcut_ridge_1550` | 0.0018 | 0.0064 | 0.019 | 0.037 |
<!-- validation:end -->

<table>
<tr>
<td width="50%" valign="top"><img src="docs/img/ln400_rib_1310_taper_vs_eme.jpg" alt="ln400_rib_1310, linear taper 0.80 to 3.00 µm: stitching (lines) and Lumerical EME (points)"><br><sub><code>ln400_rib_1310</code>: linear taper 0.80 → 3.00 µm. Lines: stitching outside the solver; points: Lumerical EME (taper divided into 100 cells).</sub></td>
<td width="50%" valign="top"><img src="docs/img/lt600_ridge_1550_taper_vs_fdtd.jpg" alt="lt600_ridge_1550, linear taper 1.00 to 4.00 µm, TM0 to TM0: stitching (line) and 3D FDTD (points)"><br><sub><code>lt600_ridge_1550</code>: linear taper 1.00 → 4.00 µm, TM0 in, TM0 out. Line: stitching outside the solver; points: 3D FDTD. From left to right the four points have slopes of 0.6, 0.3, 0.15 and 0.075: the steeper the taper, the larger the difference. Exported from the version before the switch to Malitson; with the current data the line and the points change by at most 4e-5, which is not visible.</sub></td>
</tr>
</table>

<sub>Both figures are exported directly by Lumerical MODE.</sub>

Two findings from building the library:

- **Width step**: with 10 nm between neighbouring cross-sections, the largest difference over the 9 control structures above is 0.0013; with 20–30 nm it reaches 0.0025–0.0027; with 50 nm, 0.0046. The data therefore use one cross-section every 10 nm.
- **Parallel mode solving**: for cross-sections of this size, giving one FDE job more threads does not make it faster. Running 32 single-threaded jobs at once on a 16-core, 32-thread desktop solves about 1500 cross-sections per hour, 10 times the single-job rate.

## Scope and known limitations

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/scope.en.dark.svg">
    <img src="docs/img/scope.en.svg" alt="Linear tapers by slope: up to 0.1 use directly, 0.1 to 0.2 for screening only, steeper is out of scope; plus four reminders">
  </picture>
</p>

- All released families are **width tapers of a single waveguide**. Two-waveguide cross-sections, bends and other wafers each need a comparison against a known answer before use. Bent waveguides are covered by the sister project [bend-library](https://github.com/Bintomas/bend-library) (under construction).
- For linear tapers, judge by the slope (change in top width divided by length): up to a slope of 0.1 the stitched result is within 0.002 of 3D FDTD and can be used directly; 0.1–0.2 is suitable for screening, with a solver re-check before sign-off; steeper tapers are out of scope.
- The nearest unitary matrix forces every interface to conserve power, so radiation into modes outside the stored set is not counted. **Structures whose key figure is radiation loss** (very steep tapers, facets, tight bends) will look better than they are: tapers with a slope of 0.6–0.7 differ by 0.017–0.037.
- **Phase**: the transfer matrix is complex and carries phase.
  - The phase at a single port has no meaning on its own (the overall phase of a mode field is arbitrary); compare phase differences between the same pair of ports, for example between two lengths of one device or between the two arms of an interferometer.
  - The change of the stitched phase with length has been checked against Lumerical EME: for the 0.80 → 3.00 µm taper at lengths of 20–200 µm, TE0 differs by at most 0.008 rad (`ln400_rib_1550`, `ln400_rib_air_1550`).
  - The effective indices themselves still carry the error of the mode-solver mesh, which the library and EME share and the comparison above cannot reveal. On `ln400_rib_1310`, refining the vertical mesh from 10 nm to 5 nm changes the effective index by 4–9 × 10⁻⁵ for TE0 and about 2 × 10⁻⁴ for TM0, i.e. 0.2–1 rad per millimetre. In interferometers whose two arms share the same cross-section this cancels; with unequal arm lengths, or when absolute phase matters (for example a resonance position), it has to be included.
  - Each family has one wavelength, so the group index is not available.
- **Long tapers through a polarization-hybridization region**: where the effective-index curves of two modes avoid each other, the amount of mode conversion is very sensitive to the minimum gap between the curves. Fundamental-mode transmission is not affected.
  - The mode-solver mesh near the ridge is 10 nm × 10 nm; the position of the ridge sidewall within a mesh cell cycles with the top width, which leaves 0.4–0.5&nbsp;% uncertainty in that gap.
  - Computing the same taper from four different "one cross-section every 40 nm" subsets changes the conversion by at most: 0.0024 for the 1.00 → 4.00 µm taper of `lt600_ridge_1550` at a length of 160 µm; 0.0033 at 150 µm and 0.0028 at 200 µm for the 0.80 → 3.00 µm taper of `ln400_rib_1310`.
  - In the subset table of each family's `README.md`, the minimum gap in the "all cross-sections" row is the smallest sampled value, while each subset row gives a three-point interpolated value; the two cannot be compared directly.
- Mode names follow the polarization fraction of each cross-section. Inside a hybridization region the names are unreliable, and at a few cross-sections a name lands on a different column; do not place the input or output of a device inside such a region. The affected widths are listed in each family's `README.md`.
- For structures close to a specification threshold, the stitched result and the solver result may fall on opposite sides of the threshold (about 5&nbsp;% of our sample). **Re-check the final design once in a full solver.**
- Each family of data is valid only for the layer stack, material model and wavelength recorded with it.

## How the library is maintained

- Every family is generated by scripts that drive the solver. The solver version and the settings read back from the solver are published with the data; the generating scripts will be added once they are cleaned up.
- Two checks before a release: first, the overlap matrices are recomputed from the exported mode fields with independently written code and compared with the stored values; second, a device with a known answer is recomputed from the family.
- Data are versioned per family. Released data are never changed silently: a problem leads to a new version, and the changelog states what changed and by how much.
- Files beyond the repository size limits go into Releases.

## Contributing data and corrections

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/img/contribute.en.dark.svg">
    <img src="docs/img/contribute.en.svg" alt="How a new family gets in: open an issue, submit the data, two checks, release">
  </picture>
</p>

Three kinds of contribution are welcome. All of them start with an Issue:

- **Report an error**: a number disagrees with your result. Please state the family, the cross-section or device, how your reference was computed (solver, version, settings) and the size of the difference.
- **Add data**: a new wafer, cross-section shape or wavelength. Please open an Issue first describing the layer stack, material models, wavelength and grid range; submit the generating script, the solver settings read back, and one comparison against a known answer with the data.
- **Improve the method**: changes to the stitching code go through a Pull Request, with regression test results attached.

Please do not submit process information you are not entitled to publish, or data whose origin cannot be stated.

## Related work

Precomputing modes and overlap integrals into a dataset and running the eigenmode expansion on that dataset has been published:

> J. Song, Y.-I. Sohn, "Ultra-fast and accurate multimode waveguide design based on a dataset-based eigenmode expansion method," *Opt. Express* **33**(22), 46815 (2025). doi:[10.1364/OE.567425](https://doi.org/10.1364/OE.567425), arXiv:[2504.11801](https://arxiv.org/abs/2504.11801)

The code in this repository was written independently and uses no code from that work.

## Copyright and license

Copyright © 2026 Bintomas and contributors.

- Code is released under the [MIT License](LICENSE).
- Data and documentation are released under the [Creative Commons Attribution 4.0 International License (CC BY 4.0)](LICENSE-DATA): free to use, modify and redistribute, with attribution:

> Bintomas, mode-library, https://github.com/Bintomas/mode-library

The data are simulation results, not measurements, and are provided as is, without warranty of any kind.

Ansys and Lumerical are trademarks of Ansys, Inc. This project is not affiliated with Ansys. The repository contains no Ansys software or files shipped with it; regenerating the data requires your own software license.
