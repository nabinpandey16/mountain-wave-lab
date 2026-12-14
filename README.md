# Mountain Wave Lab

**Quantifying the breakdown of hydrostatic linear mountain-wave theory.**

![Mountain wave benchmark](results/mountain_wave_benchmark.svg)

## Research question

How do horizontal terrain wavelength and vertical atmospheric stability
determine whether stationary mountain waves propagate vertically, decay, or
are confined primarily below a stability transition? This idealized
benchmark connects fluid dynamics and atmospheric physics without claiming
to model actual Himalayan weather.

### Physical model

For a small sinusoidal ridge with height amplitude $h$, horizontal
wavenumber $k=2\pi/\lambda$, constant positive background wind $U$ and
stratification $N(z)$ (Brunt–Väisälä frequency), the linear dry,
inviscid, nonrotating, 2-D Boussinesq stationary-wave equation is

$$\frac{d^2\hat w}{dz^2}+m^2(z)\hat w=0,\qquad
m^2(z)=\frac{N(z)^2}{U^2}-k^2.$$

The lower boundary uses linearized terrain-following kinematics:
$\hat w(0)=ikUh$; the physical vertical velocity is the real part of
$\hat w(z)e^{ikx}$. At the upper boundary assume an outgoing wave or
exponentially decaying solution in a uniform upper half-space.
For uniform stratification the exact solution is
$\hat w(z)=ikUh\exp(imz)$, choosing nonnegative real or imaginary $m$.
Hydrostatic theory neglects $k^2$, so it cannot represent wavelength-driven
evanescence in this constant-wind model.

### Computational experiment

- Uniform test: $U=15$ m/s, $N=0.012$ s⁻¹, $h=50$ m, 80 logarithmically
  spaced wavelengths (4–80 km). Compute the relative L2 error of the
  hydrostatic solution on 481 vertical levels up to 12 km.
- Layered test: smooth tanh transition near 3 km from lower stability
  0.014 s⁻¹ to upper stability 0.008 s⁻¹, transition scale 500 m.
  Analyze 6, 9, 15, and 30 km wavelength forcing.
- Integrate downward with SciPy adaptive Runge–Kutta (rtol 1e−8,
  atol 1e−10), then normalize to the lower boundary.
- Monitor conservation of the Wronskian flux proxy
  $\operatorname{Im}(\hat w^*d\hat w/dz)$ for real $m^2$.
  It is a conservation diagnostic, not a calibrated momentum-flux measurement.

## Results (executed benchmark)

The uniform-model propagation cutoff is **7.854 km** ($2\pi U/N$):
shorter wavelengths are evanescent. The layered upper region has a
larger threshold of 11.78 km, so shorter modes decay aloft.

| Wavelength (km) | Layered amplitude at 12 km / surface amplitude | Normalized flux drift |
|---:|---:|---:|
| 6 | 0.000049 | 0 |
| 9 | 0.0337 | 0 |
| 15 | 1.278 | 4.09 × 10⁻⁸ |
| 30 | 1.126 | 5.99 × 10⁻⁸ |

A real-decaying upper boundary gives zero Wronskian flux analytically,
including the evanescent cases. Amplitude ratios above unity are allowed
in a variable-stability wave response and do not imply energy creation.
The 9 km case propagates locally near the lower boundary but decays
above the stability transition. This comparison isolates limitations of
hydrostatic theory.

## Reproduce

Python 3.12; from the repository root:

```bash
python -m venv .venv
source .venv/bin/activate   # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python experiment.py
```

The script produces `results/uniform_sweep.csv`,
`results/layered_profiles.csv`, and the SVG evidence figure. All profiles
are generated from declared model parameters, not measured data.

## Verification and limitations

Tests compare the solver with exact propagating and evanescent solutions,
verify the boundary condition and flux conservation, and assess the
hydrostatic long-wavelength limit. This benchmark assumes constant wind,
small terrain perturbations, constant reference density, no moisture,
no background rotation, and no nonlinear breaking. It excludes shear
and critical layers. A 50 m sinusoidal perturbation is intentionally
idealized, not Nepal's steep topography or a forecast. Near a resonance
the linear model and downward normalization can be ill-conditioned.

## Extend the study

Fit wind and stability profiles to quality-controlled sounding or reanalysis
data, investigate uncertainty in N(z), add vertical shear through the
Taylor–Goldstein equation with appropriate critical-layer treatment, and
compare with a numerical atmospheric model. Treat these as independent
research extensions; don't infer observational validation from the
synthetic results.

## Reference

Scorer, R. S. (1949). Theory of waves in the lee of mountains.
*Quarterly Journal of the Royal Meteorological Society*, 75, 41–56.
[DOI](https://doi.org/10.1002/qj.49707532308).
For the simplified wave equation, see Gisinger, S.,
*Gravity Waves in the Lower Atmosphere in Mountainous Regions and the Role
of the Tropopause*, chapter 2.
[Thesis](https://edoc.ub.uni-muenchen.de/22450/7/Gisinger_Sonja.pdf).

## Provenance

Initial implementation and documentation were prepared with AI assistance.
The experiment and tests were executed during preparation. Independently
reproduce, review and extend the analysis before claiming personal research
contributions or using it as evidence of independent work.
