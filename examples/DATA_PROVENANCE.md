# Data provenance

| File | What it is | Source | Status |
|---|---|---|---|
| Ag2Se_real_data_Jiang2026_transcribed.xlsx | 5 samples x 5 points, kappa_L | Jiang et al., Sci. Technol. Adv. Mater. 27, 2641882 (2026); dataset DOI 10.48505/nims.6231 (CC BY 4.0) | Hand-transcribed from images of the authors' Origin worksheets. Transcription error not quantified. |
| SnSe_Research2025_digitized_FigS18A.xlsx | 15 points, kappa_L, 305-880 K | Su et al., Research (2025), Supplementary Fig. S18A (DOI 10.34133/research.0962 as listed in a press release; check against the publisher) | Digitized from a plot; about +-0.01 W/mK and +-5 K. Velocities, grain size and density are from the paper's supplementary table. |
| BTS_Chen2022_Adv_Sci_published_readings.xlsx | Readings of plotted markers, tables of the Hall data and of the fitted parameters | Chen et al., Adv. Sci. 9, 2201353 (2022), doi 10.1002/advs.202201353 (open access, CC BY 4.0) | Approximate manual readings, rounded. The cell volume (506.7 A^3) and vs = 1786 m/s used with it are assumptions of this work. |
| BTS_Chen2022_Adv_Sci_readings_input.xlsx | The same readings arranged as an AzDebye input file | as above | Derived file. |
| Ag2Se_input_DEMO_synthetic.xlsx, PbTe_DEMO_simple_synthetic.xlsx | Synthetic demonstrations | none | Not measured data. |
| Bi2Te3_example_input.xlsx | Layout example for a doped series | none | The numbers are DUMMY (the file says so in its Data sheet). Do not cite them. |
| *_TEMPLATE_*.xlsx, messy_example_*.xlsx | Blank templates and layout tests | none | No scientific content. |

Known problem in a source: the supplementary Table S3 of Su et al. lists a Burgers vector of 11.6 A, close to the lattice parameter a = 11.42 A. With that value, equations S12-S18 give kappa_L far below the measured values (see paper/AUDIT_REPORT.md). It is not used here.
