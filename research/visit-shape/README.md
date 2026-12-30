# TRAPPIST-1 e: matched-bin visit-shape sensitivity

**Question:** Does the ordering of spectral differences between visits survive removing constant depth offsets and changing wavelength support and weights?

![Six pairwise spectral contrasts](visit_shape.png)
![Pairwise RMS matrix](pair_matrix.png)

The four 2023 JWST/NIRSpec PRISM visits were reduced by six teams. We use the 24 released spectra already archived in this repository, matching the exact wavelength center and both half-widths. Of the valid bins, 59 occur in all 24 files (centers 0.6926–5.2084 µm). Their combined LF-normalized SHA-256 matches the documented source digest. No rebinning or extrapolation was performed.

For each visit pair and reduction, subtract the first depth spectrum from the second on the common grid, subtract its bin-width-weighted mean, and calculate the weighted RMS. The reduction median and min–max range describe algorithm sensitivity, not confidence bounds. The 15 analysis designs vary five wavelength windows and three weighting choices (width, equal, inverse sum of reported squared errors). All selected bins must lie completely within the chosen window. The related reductions are never pooled as independent observations.

| Visit pair | Median RMS (ppm) | Six-reduction range (ppm) |
|---|---:|---:|
| 001–002 | 254.17 | 185.47–377.71 |
| 001–003 | 191.89 | 147.01–419.43 |
| 001–104 | 245.02 | 212.47–390.34 |
| 002–003 | 233.73 | 166.06–632.87 |
| 002–104 | 185.94 | 138.63–282.09 |
| 003–104 | 246.19 | 170.05–465.19 |

The largest full-range width-weighted contrast is 001–002; under inverse variance weighting it is 002–003. In the 3–5 µm window, all three weighting schemes rank 001–003 largest instead (153.8–186.0 ppm). No unique ordering is robust across the tested designs. The full-range curves show why low-wavelength outliers can strongly affect the unweighted or wavelength-weighted RMS.

These are **observed differences including noise**, not estimates of intrinsic stellar variability, detection significance, or atmospheric features. No joint covariance is available, and inverse-variance weighting here is conditional on the published marginal errors and independent visits. The published authors use Gaussian-process contamination marginalization; this audit does not replace that procedure. The source paper's identification of quieter first visits uses information beyond this descriptive metric. Allen et al. (2026) develop a separate near-contemporaneous e/b-transit method to address stellar contamination.

## Reproduce

From repository root: `python research/visit-shape/analyze.py` and `python research/visit-shape/test_analysis.py`. Requires NumPy and Matplotlib. Data provenance: [original notes](../../data/pipeline_visits/SOURCE.md). Output: [summary](summary.json), [36 pair metrics](pairwise_metrics.csv), [540 sensitivity rows](sensitivity.csv), [spectral envelopes](shape_envelopes.csv), [vector plot](visit_shape.pdf), [vector matrix](pair_matrix.pdf).

Sources: [Espinoza et al. (2025)](https://arxiv.org/abs/2509.05414), [Glidden et al. (2025)](https://doi.org/10.3847/2041-8213/adf62e), [Allen et al. (2026)](https://doi.org/10.3847/1538-3881/ae28cb). This exploratory analysis and code were developed with AI assistance; review and reproduce before claiming the analysis as personal expertise.
