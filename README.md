# AzDebye

Free, open-source Windows program (Python and PySide6) that fits the lattice thermal conductivity of a solid with the Debye-Callaway model. It reads a spreadsheet in almost any layout, checks the data against the physics, fits the scattering strengths with an error estimate, and draws the contribution of each mechanism across the phonon spectrum.

Version 1.7. Licence: GNU Affero General Public License v3.0 (see LICENSE). The program is free to use, copy and modify.

## Mechanisms (12)
N normal, U Umklapp, B grain boundary, PD point defects, EP electron-phonon, NI nano-inclusions, VAC vacancies, DC dislocation core, DS dislocation strain (phenomenological, prefactor A in m^2/s), SF stacking faults, RES resonant scattering, FP four-phonon.

## Install
* Windows: download `AzDebyeSetup.exe` from the Releases page (built automatically by GitHub Actions at every push). No Python needed.
* From source: `python -m pip install PySide6 numpy pandas scipy matplotlib openpyxl xlsxwriter xlrd odfpy`, then `python debye_callaway_gui.py`.
* Without the window: `python debye_callaway_gui.py --run examples/Ag2Se_real_data_Jiang2026_transcribed.xlsx result.xlsx`.

## What is checked before a fit
Fewer data points than free parameters, measured kappa_L below the minimum thermal conductivity (the program then offers a switch to turn the floor off), strongly correlated fitted strengths, an upturn at high temperature, and phase transitions of known materials.

## Data and paper
`examples/` holds the input files; `examples/DATA_PROVENANCE.md` says where each one comes from and which are synthetic or dummy. `paper/` holds the scripts that draw the figures of the manuscript (`fig_combined.py`, `fig_spectral.py`), the numerical checks (`validation_tests.py`), an independent implementation of the Su et al. model (`su_model.py`) and the audit report. Run them from the repository root, e.g. `python paper/validation_tests.py`.

## Limits
Single-relaxation-time model with one average sound velocity and a Debye cut-off; no Callaway correction term for normal processes; no bipolar term. A good fit does not prove a mechanism: strengths such as U and PD can be almost collinear. The mechanism shares shown in the figures describe the fitted model, they are not measurements.

## Citation and credit
The method follows Kahiu and Lee, npj Comput. Mater. 12, 118 (2026), doi 10.1038/s41524-026-01992-4, whose simulator is released under AGPL-3.0 (Zenodo 10.5281/zenodo.17662313). AzDebye adds spreadsheet import, input checks, uncertainty and identifiability reports, twelve mechanisms and the spectral plots. If you use AzDebye, cite both.

Author, affiliation and archive DOI: to be added.

## Archive

Version 1.7 is archived on Zenodo: https://doi.org/10.5281/zenodo.24865229
