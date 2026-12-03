# Barycentric Rational Fitting for Nonlinear Vibration Decay

MATLAB implementation of barycentric rational interpolation with greedy 
support-point selection, applied to experimental vibration decay data 
for nonlinear system identification.

## Background

This work follows the approach proposed by Hugh Goyder (Cranfield University) 
for identifying differential equations from measured decay responses of 
nonlinear structures. The core idea: the Fourier spectrum of a nonlinear 
decay can be approximated by a sum of linear basis functions, fitted via 
barycentric rational interpolation on the complex plane. The greedy 
selection of support points, with the weights taken from the SVD null space 
of a Loewner matrix, follows the AAA algorithm (Nakatsukasa, Sète & 
Trefethen, 2018).

## Files

- `src/real_data_barycentric_fit.m` — main MATLAB script
- `results/barycentric_fit_result.png` — example result: Fourier spectrum of a 
  free decay measured on the lab test rig (accelerometer 1, 3–9 Hz), fitted 
  with 9 greedy support points
- `references/README.md` — BibTeX entries for the references below

## Usage

1. Place your `.mat` data file in the working directory
2. Adjust `Fs`, `fc`, `f_min`, `f_max`, and `Nsupport_target` in the script
3. Run `real_data_barycentric_fit.m` in MATLAB

## Method

1. FFT of the decay signal → complex spectrum H(s) on s = iω
2. Initial support points: edges + peak of |H|
3. Iterative greedy selection:
   - Solve weights via SVD null-space (Loewner matrix)
   - Evaluate barycentric model
   - Add support point at max absolute error
4. Stop when reaching noise floor (~1/1000 of max |H|)

## References

- Goyder, H. (2023). *Determining differential equations from measured decay 
  responses for nonlinear systems.* Unpublished presentation notes, 
  Cranfield University.
- Goyder, H. (2023). *Exploring nonlinear systems on the complex plane by 
  looking into the forbidden zone.* Unpublished presentation notes, 
  Cranfield University.
- Goyder, H. G. D., & Lancereau, D. P. T. (2018). Extracting natural frequencies 
  and damping from time histories. Better than the frequency domain? 
  *Proceedings of ISMA 2018.*
- Nakatsukasa, Y., Sète, O., & Trefethen, L. N. (2018). The AAA algorithm for 
  rational approximation. *SIAM Journal on Scientific Computing*, 40(3), 
  A1494–A1522. https://doi.org/10.1137/16M1106122
- Berrut, J.-P., & Trefethen, L. N. (2004). Barycentric Lagrange interpolation. 
  *SIAM Review*, 46(3), 501–517. https://doi.org/10.1137/S0036144502417715

## License

MIT
