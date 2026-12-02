# Code repository for: *Tracing Dissolved Iridium in Proton Exchange Membrane Water Electrolysis Using Operando Hard-X-Ray Fluorescence*

This is the accompanying code repository for the research article: 
Nico C. Röttcher, Lukas Löttert, Michael Buchhorn, Martha Y. Stando, Yi-Hsuan Wu, Andreas Körner, Simon Thiele, Karl J.J. Mayrhofer, Andreas Hutzler, Serhiy Cherevko, Dominik Dworschak,Jakub Drnec, Anna T.S. Freiberg,
*Tracing Dissolved Iridium in Proton Exchange Membrane Water Electrolysis Using Operando Hard-X-Ray Fluorescence*, **2026**, _Advanced Science_.

It contains:
- Script to fetch raw data from corresponding Zenodo data repository
- Data analysis routines
- Visualization routines for the figures of the manuscript and supplemental information
- Installation guide to set it up on your computer

## 1. Installation

### Prerequisites

- Python ≥ 3.11
- [uv](https://docs.astral.sh/uv/) as python package manager ([how to install](https://docs.astral.sh/uv/getting-started/installation/))
- free disk space: ~10GB
- available RAM: ~2GB
- Network access to download from zenodo data repository


### Setup code repository

```bash
# download this code repository
git clone https://github.com/NicoRottcher/rottcher-tracing-2026.git
cd rottcher-tracing-2026
# install required python libraries
uv venv
uv sync
```
Register a Jupyter kernel (once):

```bash
uv run python -m ipykernel install --user --name rottcher-tracing
```
Data processing is performed using Jupyter notebooks. To start a jupyterhub:
```bash
uv run jupyter lab
```

### Download data repository

Downloads data from corresponding Zenodo repository to fetch raw and processed data, required to regenerate the published figures. 
```bash
uv run python scripts/download_data.py --repo zenodo
```
To download the 2D-WAXS images not included in the data repository, download the raw data from the respective ESRF repo:
```bash
uv run python scripts/download_data.py --repo esrf
```

## Data pipeline

### Raw data to processed data

The schema underneath describes data analysis steps. As processed data (`data/EXPERIMENTAL_PROCESSED`) are shipped with the repo, thus the procedure in the schema does not have to be repeated, only if changes in the analysis parameters are of interest. To directly reproduce figures, see section below.

```mermaid
flowchart TB
Lit[Literature WAXS/XRF data]
Mot["`Motor positions @ *data/interim/WAXS_XRF*`"]
WAXS[WAXS 2D-detector images \n @ ESRf repo] 
XRF1[XRF line spectrum @data/interim/WAXS_XRF]


aux1["`
Electrochemistry
Temperature, 
Cathode gas flow,
@ *data/interim/...* 
`"]

B["`WAXS line pattern @ *data/WAXS_XRF_integrated*`"]
C["`integrated WAXS/XRF peaks @ *data/WAXS_XRF_integrated*`"]
E["`processed WAXS/XRF/EC/T/GAS data @ *data/EXPERIMENTAL_PROCESSED*`"]

a1(["
Azimuthal integration 
using CeO2 calibration
normalized with scaled_mondio 
ID31 in-house script
(not included in this repo)
"])
a2(["`identification of components and selection of WAXS/XRF peaks *notebooks/02_WAXS/XRF_component_identification.ipynb*`"])

a21([integration of selected peaks:
run: notebooks/03_Peaks_integration_WAXS_XRF.ipynb
params: src/rottcher_tracing/analysis_parameters.py
])
a3([translate motor positions to cell coordinates using cell alignment experiments:
script: noteboks/01_cell_alignment_xxx.ipynb
])
a4([loading parameter from raw/interim files to pandas.DataFrame and store as csv-file for faster loading:
script: notebooks/04_Update_processed_csv_files.ipynb
])


WAXS --> a1 --> B --> a3 <--> a2 --> a21 --> C --> a4 --> E

Mot ----> a3

XRF1 ----> a3

Lit -----> a2

%%Mot -------> a3

aux1 --------> a4

style a1 fill:#966b4eff
style a2 fill:#555
style a21 fill:#555
style a3 fill:#555
style a4 fill:#555
```

### Processed data to visualization
Routines to generate figures can be found in `notebooks/10_main_figures.ipynb` and `notebooks/11_SI_figures.ipynb`. Some further processing steps are executed in the plotting routines. The scheme below givens an overview of the different routines performed.
```mermaid
flowchart TB

%% types of data
d0[WAXS 2D-detector image]
d01[WAXS pattern]

d1[map scans]
d2[line scans 
at channel, land]

d3[short line scans 
around CCL at channel]


%% arrows
a0(["angle-dependent intensity in Pt q-range 
(not included in this repo)"])
c0["Variance in attenuation of the beam with angle 
(see Fig. S22)"]

a01(["comparison at different positions in cell"])
c01["Shift of the peak 
--> Parallax effect 
--> Tilt of the cell around x_cell 
(see Fig. S18/19)"]

a2(["Ir/water maps integration along y"])
c2["Ir/water distribution along land-channel
(see Fig. 2-3, S10-S13)"] 

a1(["Intensity threshold in Pt maps + spline
params: src/rottcher-tracing/analysis_parametrs.py"])
c1["CCL positions 
(cyan dashed lines)
(see Fig. 1-3, S10-S13)"]



a3(["integration of linescans in specifc z-region
params: src/rottcher-tracing/analysis_parametrs.py"])
c3["Amount of Ir in CCL, Ir in PEM, Pt in CCL, ... over time (see Fig. S8/9)"] 


d0-->a0-->c0
d01-->a01-->c01

d1-->a2-->c2
d1-->a1-->c1

d2-->a3-->c3
d3-->a3

style a0 fill:#966b4eff
style a01 fill:#555
style a1 fill:#555
style a2 fill:#555
style a3 fill:#555
```


## Project layout

```
src/rottcher_tracing/   importable package (io, processing, plotting)
notebooks/              thin orchestration notebooks
scripts/                CLI entry points
config/                 paths.yaml
data/                   to be downloaded from Zenodo (gitignored)
figures/                figures from main manuscript and SI
```

## Release workflow (v1.0.0)

1. Process data locally → `data/`.
2. `uv run python scripts/build_manifest.py --version v1.0.0`
3. Upload `data/` to Zenodo.
4. Tag `v1.0.0` on GitHub; update `CITATION.cff` and `config/paths.yaml` with DOIs/URLs.

## Citation

See [CITATION.cff](CITATION.cff).
