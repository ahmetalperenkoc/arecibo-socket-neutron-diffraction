# Neutron diffraction analysis of the Arecibo Telescope cable sockets

## Overview

This repository contains the neutron diffraction data and analysis code used to evaluate axial residual strain, radial residual strain, gauge-volume alignment sensitivity, and crystallographic texture (pole figures) in wires of the recovered Arecibo Telescope socket sections M8N and B12W and in a d₀ cut wire piece. The scripts reproduce Fig. 3, B and D, Fig. 4A, and figs. S3 and S4 of the accompanying paper.

The Bragg-edge imaging analysis of the same socket sections is in the companion repository [arecibo-socket-bragg-edge-imaging](https://github.com/ahmetalperenkoc/arecibo-socket-bragg-edge-imaging).

The corresponding autoreduced HIDRA diffraction data are publicly available through ORNL's ONCat system:

- DOI: [10.14461/oncat.data/3419321](https://doi.org/10.14461/oncat.data/3419321)
- ONCat: [https://oncat.ornl.gov/dois/6a7b8429ad0a3672374c8379](https://oncat.ornl.gov/dois/6a7b8429ad0a3672374c8379)

## Repository contents

- `reduced_diffraction_data.h5` contains a lossless-compressed copy of the reduced one-dimensional diffraction data in a format convenient for analysis. The data are organized by run number (`/runs/run_<run number>`). Each run keeps the dataset names of the original pyRS project files on ONCat: `2theta`, `main` and `main_var` (from `reduced diffraction data`), and `sub-runs`, `sx`, `sy`, `sz`, `vx`, `vy`, `vz`, `chi`, `phi` and `omega` (from `raw data/logs`). Arrays have one row per subrun and are identical to those in the ONCat files.
- `run_catalog.csv` maps each published run to its analysis set, physical specimen, wire, measurement direction, reflection, and position. The `oncat_run_title` column gives the run title recorded in ONCat. These titles use the logbook wire names: "Wire A-E" is wire F, "Wire B-F" is wire E, "Wire J-K" is wire C, "Wire L-M" is wire B, and "Wire D-H" is wire D.
- `fitted_values.csv` contains the fitted d-spacings, uncertainties, and peak-fitting bounds used in the analyses.
- `alignment-sensitivity/` contains the four-location gauge-volume shift table and Python plot.
- `axial-residual-strain/` contains the axial fitted values, d₀ reference values, plotting order, and MATLAB plot.
- `radial-residual-strain/` contains the paired axial/radial fitted values and MATLAB comparison plot.
- `pole-figures/` contains the texture measurements and MTEX MATLAB script.

## HDF5 datasets

The HDF5 file stores no attributes; units are listed here. `2theta` is the scattering angle in degrees. `main` is the reduced intensity as written by the HIDRA autoreduction. `main_var` is the uncertainty of `main` as written by pyRS; despite its name, it is a standard deviation, and pyRS uses it as the uncertainty of each point when fitting. `sub-runs` is the subrun number. `sx`, `sy`, `sz`, `vx`, `vy` and `vz` are stage positions in mm (NaN where a stage was not recorded). `chi`, `phi` and `omega` are goniometer angles in degrees.

## HDF5 compression

The numerical datasets in `reduced_diffraction_data.h5` use lossless gzip compression. Compression does not change the array values, dimensions, data types, or numerical precision, and `h5py` and MATLAB decompress the data transparently when read.

## Peak fitting with pyRS

[pyRS](https://doi.org/10.1107/S1600576721010554) is open-source neutron-diffraction reduction and analysis software developed for the High Intensity Diffractometer for Residual Stress Analysis (HIDRA) at Oak Ridge National Laboratory. Single-peak analyses were carried out using pyRS with individual pseudo-Voigt peak functions and linear backgrounds. The pseudo-Voigt mixing parameter (the Gaussian fraction) was refined for each spectrum from a starting value of 0.6.

The lower and upper $2\theta$ fitting boundaries, fitted d-spacings, and fitting uncertainties are provided in the relevant `fitted_values.csv` files. `reduced_diffraction_data.h5` contains the corresponding diffraction arrays so users can inspect the patterns and independently repeat or modify the fits.

The MATLAB and Python scripts perform the downstream calculations and visualizations after peak fitting. The repository scripts begin from the exported fitted-value tables and do not invoke pyRS.

## Reading the reduced diffraction data

### Python

```python
import h5py
import matplotlib.pyplot as plt

with h5py.File("reduced_diffraction_data.h5", "r") as h5:
    print(list(h5["runs"]))
    two_theta = h5["runs/run_4394/2theta"][0]
    intensity = h5["runs/run_4394/main"][0]

plt.plot(two_theta, intensity)
plt.xlabel(r"$2\theta$ (degrees)")
plt.ylabel("Intensity (arb. units)")
plt.show()
```

### MATLAB

```matlab
info = h5info('reduced_diffraction_data.h5', '/runs');
disp({info.Groups.Name}');
two_theta = h5read('reduced_diffraction_data.h5', '/runs/run_4394/2theta');
intensity = h5read('reduced_diffraction_data.h5', '/runs/run_4394/main');
plot(two_theta(:, 1), intensity(:, 1));
xlabel('2\theta (degrees)');
ylabel('Intensity (arb. units)');
```

## Running the analyses

From the repository root:

```text
python alignment-sensitivity/alignment_sensitivity.py
matlab -batch "run('axial-residual-strain/axial_residual_strain.m')"
matlab -batch "run('radial-residual-strain/radial_residual_strain.m')"
matlab -batch "run('pole-figures/pole_figures.m')"
```

Each script saves its figure next to itself in the size and style of the published panels: `Fig3B_M8N` and `Fig3D_B12W` (axial residual strain), `Fig4A_radial_residual_strain`, `FigS3_alignment_sensitivity` (SVG and PNG), and `FigS4_pole_figure_211` and `FigS4_pole_figure_220` (PDF and PNG unless noted). These figure files are not version-controlled. The pole-figure analysis requires MTEX to be installed separately and available on the MATLAB path.

## Software requirements

- Python 3.10 or newer with `h5py`, `numpy`, `scipy` and `matplotlib`
- MATLAB R2020a or newer for the MATLAB analyses
- MTEX for the pole figures

Tested with Python 3.11 (NumPy 1.24, SciPy 1.15, Matplotlib 3.10, h5py 3.10), MATLAB R2025b and MTEX 6.2.beta.3.

## Acknowledgment

This research used resources at the High Flux Isotope Reactor, a DOE Office of Science User Facility operated by Oak Ridge National Laboratory. Beam time was allocated to HIDRA under proposal IPTS-32250.0, *Arecibo Telescope Failure: Validating BEI readings through Strain Mapping*.

## Citation

Machine-readable citation metadata are provided in `CITATION.cff`.

A. A. Koç, *Neutron diffraction analysis of the Arecibo Telescope cable sockets*, version 2.0.0 (2026), https://github.com/ahmetalperenkoc/arecibo-socket-neutron-diffraction.

For the autoreduced neutron diffraction data, cite the ONCat dataset listed above.

## Licenses

- Software and analysis scripts: BSD 3-Clause. See `LICENSE.txt`.
- Data files and fitted-data tables: CC BY 4.0. See `DATA_LICENSE.txt`.
