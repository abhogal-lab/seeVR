[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
![MATLAB](https://img.shields.io/badge/MATLAB-R2020+-orange.svg)
[![GitHub release](https://img.shields.io/github/v/release/abhogal-lab/seeVR)](https://github.com/abhogal-lab/seeVR/releases)
[![Hits](https://hits.sh/github.com/abhogal-lab/seeVR.svg?style=flat-square&color=blue&label=views)](https://hits.sh/github.com/abhogal-lab/seeVR/)

# seeVR — cerebrovascular MRI analysis toolbox

**seeVR** is an open-source MATLAB toolbox for analyzing cerebrovascular imaging data — especially CVR (cerebrovascular reactivity) based on BOLD/fMRI. It ships with ready-to-use functions for CVR mapping, lag analysis, HRF modeling, denoising, spectral metrics (e.g., fALFF), plus a 3-D/4-D viewer (**seeVieweR**) for high-quality visualization and export.

---

<img src="docs/logo.png" alt="Logo" width="300"/>

---

## Tutorials

Sign in with a MathWorks account and open a tutorial in MATLAB Online. Run the first section to download the demo data into your workspace. The script reuses a complete local copy on later runs.

| Tutorial | What you will do | Launch |
| --- | --- | --- |
| 1. CVR using hypercapnia | Align measured CO₂ with BOLD MRI and compare CVR and lag maps. | [![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=abhogal-lab/seeVR&file=tutorials/seeVR_DEMO1.mlx) |
| 2. CVR without respiratory traces | Use a BOLD reference to estimate relative CVR and lag without a measured CO₂ trace. | [![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=abhogal-lab/seeVR&file=tutorials/seeVR_DEMO2.mlx) |
| 3. Dispersion mapping | Estimate how the BOLD response spreads over time and compare dispersion with lag and CVR. | [![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=abhogal-lab/seeVR&file=tutorials/seeVR_DEMO3.mlx) |

Visit the [seeVR tutorial pages](https://www.seevr.nl/tutorials/) for interactive explanations, example results, and manual dataset downloads.

## Getting started

Clone the toolbox or download and extract the repository.

```bash
git clone https://github.com/abhogal-lab/seeVR.git
```

In MATLAB, add the toolbox root (the folder containing `setup_seeVR.m`) to your
path. Replace the example path with the location of your checkout.

```matlab
addpath('path/to/seeVR');
```

### Start each pipeline with setup and options

Begin each analysis script by running `setup_seeVR` and declaring the options
for that run. Setup adds the toolbox's runtime folders to the MATLAB path.
`seeVRInitOpts()` creates an empty MATLAB struct. Set shared options such as
`opts.resultsdir` and any workflow-specific settings together at the top of
the script.

```matlab
setup_seeVR;

opts = seeVRInitOpts();
opts.resultsdir = fullfile(pwd, 'RESULTS');
opts.plot_qc = false;
% opts.TR = 2;  % Set the actual TR in seconds if the NIfTI header lacks it.

% Use your own data folder, filenames, and baseline frame range.
dataDir = 'path/to/data';
[bold, ~, ~, opts] = loadDataSeeVR(dataDir, 'bold.nii.gz', opts, 'type', 'ts');
[mask, ~, ~, opts] = loadDataSeeVR(dataDir, 'mask.nii.gz', opts, 'type', 'mask');
[normalized, opts] = normTimeseries(bold, mask, [1 20], opts);
```

Pass `opts` explicitly from one step to the next. Each function reads the
fields it needs, applies its own defaults where applicable, and may add
metadata or derived settings. Functions that use `seeVRApplyDefaults` fill
missing or empty fields and keep values you set, including `false` and `0`.
Supply the required fields for your workflow. For example, the BOLD loader
reads `TR` from the NIfTI header when available, and analyses such as `basicCVR`
require `opts.resultsdir`.

When a function returns `opts`, capture it as the final output and pass it
on. This carries forward the BOLD header and timing information from
`loadDataSeeVR` and the selected baseline frames from `normTimeseries`.
Use `help loadDataSeeVR` or the help for your analysis function to check its
supported options and argument order.

### Options for batch workflows

- Set `opts.qc_visible = false` to export supported quality-control figures
  without displaying them. Those figures are saved as PNG and MATLAB FIG files
  under `opts.resultsdir/plotting`. Set `opts.qc_pdf = true` to also save PDFs
  or `opts.plot_qc = false` to skip supported quality-control plots.
- When using the GLM in `lagCVR`, set `opts.glm_batch_voxels` to a smaller
  positive integer, such as `128`, to reduce working memory during the lag
  search.

---

## Why use seeVR?

- **Purpose-built for CVR & hemodynamics**: pipelines and helpers aimed at hypercapnia/breath-hold/resting-state use cases - goto www.seeVR.nl.  
- **From data to maps**: CVR, lag-corrected CVR, HRF/dispersion/onset metrics, spectral features (fALFF), plus utilities (regression, filtering, masks).  
- **Batteries included**: seeVieweR 3-D/4-D viewer for overlays, masks, erosion, slice controls, and movie/snapshot export.  

---

## Features

### Analysis functions
- **CVR mapping**: basic/GLM CVR indices, lag-aware CVR. (`basicCVR`, `gasslessCVRx`, `lagCVR`) 

<img src="docs/CVR.png" alt="Logo" width="800"/>

- **HRF modeling**: convolve and fit (onset/dispersion) via HRF/EXP kernels. (`fitTau`, `convHRF`, `fitHRF`)  

<img src="docs/dispersion.png" alt="Logo" width="800"/>

- **Aligment of physiological traces**: manual or automatic. (`autoAlign`, `trAlign`)  
- **Spectral metrics**: fALFF and frequency spectra. (`fALFF`, `freqSpec`)  
- **Preprocess & cleanup**: nuisance regression, scrubbing, band-pass, normalization, timeseries utilities. (`filtRegressor`, `scrubData`, `genGS`, `remLV`, `smthData`, `denoiseData`, `grabTimeseries`, `normTimeseries`, `chopTimeseries`, `demeanData`, `trAlign`)  
- **I/O & helpers**: NIfTI handling (via built-in functions or Jimmy Shen’s toolbox), plotting, registration helpers, and more.  

### Visualization (seeVieweR)
- **3-D/4-D volume viewer** with overlays, color/alpha control, slice masks (X/Y/Z), vessel erosion (skeleton protection), colormap flipping, lighting/denoising toggles, background, and export (PNG/SVG/GIF/MP4).  

![LOGO](docs/volumetric.png)

### Bug Reporting
- contact me if you need some advice on how to put together a pipeline
- functions have been developped on a Windows machine, they probably work in Linux environment, but no guarantees for MAC. That said, I will work through errors in any case.

---

## Repository layout (high level)

- `main_functions/`, `functions/`, `helper/`, `plotting/`, `read_write/`, `registration/` — analysis code, utilities & helpers.  
- `seeVieweR/` — [Visualization tool](https://github.com/abhogal-lab/seeVieweR) (3-D/4-D).  
- `gas_import/`, `resources/` — domain-specific helpers/resources.  
