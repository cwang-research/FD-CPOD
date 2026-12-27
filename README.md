# FD-CPOD

Frequency-Domain Complex Proper Orthogonal Decomposition (FD-CPOD) for circular cylinder flow and a subsonic jet.

## Examples

| Folder | Input | Truncation ranks |
| --- | --- | --- |
| CircularCylinderFlow | `VORTALL.mat` (vorticity) | 5, 10, 15 |
| SubsonicJet | `jet_data/jetLES.mat` (axisymmetric pressure) | 30, 150, 300 |

## Running the examples

Use MATLAB R2021a or later. Open either example folder as the current folder and run `FD_CPOD.m`. Keep the input files in their original locations. Each script clears the workspace and closes open figures.

The scripts plot the modal energy distribution and cumulative energy ratio, compare original and reconstructed amplitude spectra, phase spectra and time histories at probe P1, and display the real and imaginary parts of the first four complex spatial modes.

Set `savePNG = true` near the top of the script to export the figures at 600 dpi.

## Data sources

- Circular cylinder flow: the vorticity snapshots are resampled from the cylinder wake benchmark of Kutz et al., *Dynamic Mode Decomposition: Data-Driven Modeling of Complex Systems* (2016).
- Subsonic jet: the [SPOD benchmark repository](https://github.com/SpectralPOD/spod_matlab) provides the jet data. The example uses a jet Mach number of 0.4 as described in the accompanying manuscript.
