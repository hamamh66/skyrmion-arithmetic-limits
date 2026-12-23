# Optical skyrmion readout and local degree checks

H. Hamam · v1.0.0 · MIT

[Open the interactive demonstration](https://hamamh66.github.io/skyrmion-arithmetic-limits/) or download index.html and open it offline. No dependencies are needed for the interface. These are idealized models, with no experimental data.

## Two checks in under a minute

1. Keep the meron and the +2 shift. North transmission gives 2 after addition, compared with 3 from the parallel prescription. South transmission reverses the predictions. Switch the field to see how the same equatorial rim allows different absolute degrees.
2. In the angular map choose order 2 and rotation 0°. At colatitude and azimuth (90°,180°), the two outputs are antipodal. Vary the rotation. The location moves but the maximum remains 180°. Use Save SVG to export each plot. The default plots are the figure sources.

The readout panel uses component phase windings. verify.py independently counts oriented preimages on the full disc. Angles are in degrees in the interface. The error is filtered minus predicted.

## Reproduction

Run `python verify.py` with Python 3.12 and NumPy 2.3.5, or execute Skyrmion_Readout.ipynb independently. Each overwrites the five CSVs in the working directory. Seed 20261222. Complex coefficients use Python notation.

* arrays.csv gives the imposed rim winding h, four real phase parameters and the counts for −1, 0, 1. All 1,000 arrays gave n+h.
* filters.csv lists each retained draw, two regional counts, two output degrees and coefficients in the basis (1,z,conjugate z). Of 3,625 trials, 1,000 passed sampled norm and rim margins. In 560 the two regions differed. Both outputs agreed with the opposite region in all 1,000. The fraction is specific to the generator and selection.
* mesh.csv tests two ideal filters on azimuthally modulated fields over four meshes. Every row gives (0,k).
* extinction.csv contains analytic open areas for the meron at 10 to 60 dB. These are not integer degrees without boundary closure.
* angles.csv tracks six refinements of equatorial angular error for k = 2 through 6. Identity is the local comparator. Finite sampling illustrates a particular case and cannot prove the general theorem.

The triangulation assumes minor triangles with targets off edges. Sampled margins do not certify the continuum. For context see A. A. Wang et al., [Nature Photonics 19, 1367–1375 (2025)](https://doi.org/10.1038/s41566-025-01779-x), especially the last paragraph of the generalized-adder Methods and Supplementary Note 2. The simulations do not reproduce experimental measurements.
