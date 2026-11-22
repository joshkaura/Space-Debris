# Space-Debris

Simulates how a piece of debris moves relative to a circular reference orbit 500 km above Earth, by integrating the two-body equations of motion in a co-rotating frame with a fixed-step fourth-order Runge-Kutta (RK4) integrator written in plain Python and NumPy.

![Debris orbit after a 100 m/s prograde kick at 500 km, in the inertial frame and relative to the reference orbit](assets/orbit.png)

A 100 m/s prograde kick at 500 km puts the debris on an ellipse whose highest point is 373,100.1 m above the reference orbit. The vis-viva equation predicts the same height; the two differ by 1.9e-7 m.

## Results

All numbers come from `uv run python make_figures.py`, which drives the unchanged `Gravity` and `CyclotronRK4` classes and checks them against analytic results.

| Check | How it's measured | Result |
|---|---|---|
| Height gained after a +100 m/s kick | Max of z over 12,000 s at dt = 0.1 s, against vis-viva | 373,100.1 m vs 373,100.1 m (difference 1.9e-7 m) |
| Energy conservation | Max relative error in specific orbital energy over 12,000 s, dt = 0.1 s | 3.8e-15 |
| Angular momentum conservation | Same run, specific angular momentum | 1.8e-15 |
| Energy over ten orbits | Max relative energy error, dt = 0.1 / 10 / 100 s | 1.3e-14 / 1.2e-12 / 1.5e-8 |
| Order of accuracy | Position error at t = 12,000 s against the exact Kepler solution, dt = 100, 50, 20, 10 s | 4.97 m, 0.30 m, 7.6 mm, 0.47 mm: observed order 4.04, 4.02, 4.01 |
| Cyclotron (side example) | Proton, B = 1 T, 2 MV across the gap, 0.5 µs | 0.100 MeV to 31.1 MeV, maximum radius 0.815 m inside 1 m Ds |

![Relative energy error over ten orbits for three step sizes](assets/energy_drift.png)

At the default dt = 0.1 s the energy error is pure floating-point round-off: it sits between machine epsilon and about 1e-14. At 10 s and 100 s the RK4 truncation error shows up as a once-per-orbit oscillation, and it shrinks by about 10^4 for a 10x smaller step, as a fourth-order method should. Over ten orbits the peaks don't grow steadily, but RK4 isn't symplectic, so over much longer runs I'd expect a slow drift.

The convergence test is the stronger check: halving the step cuts the error against the exact solution by 2^4 = 16. A mistake in any of the four RK4 stages would normally drop the order to 1 or 2. It also shows that dt = 0.1 s in `run_gravity.py` is about 100x smaller than it needs to be: dt = 10 s already lands within half a millimetre after two orbits.

## Run it

```bash
uv sync
uv run python run_gravity.py          # three scenarios: prints start and end states, then shows z(t), phi(t), z(phi) for each
uv run python run_cyclotron.py        # integrates the proton and writes cyclotron.pdf
uv run python fit_high_atmosphere.py  # fits atmospheric density (see Limitations); press a key in the plot window to finish
uv run python make_figures.py         # regenerates assets/ and prints every number in Results
```

Run them from the repo root, since the scripts import the modules by name. With a desktop Matplotlib backend each `plt.show()` opens a window, and the script carries on when you close it (`run_gravity.py` opens nine in turn).

Timed on an Apple M6 (12 cores, 32 GB) with Python 3.14, NumPy 2.5, Matplotlib 3.11 and SciPy 1.18, headless (`MPLBACKEND=Agg`): `make_figures.py` 7 s, `run_gravity.py` 3 s, `run_cyclotron.py` 1 s.

## How it works

The state is measured relative to a reference satellite on a circular orbit of radius r0 = R_E + h, which goes round at ω0 = √(GM/r0³). The debris sits at radius r0 + z and angle φ ahead of the reference, so the state vector is (z, ż, φ, φ̇). Newton's law in polar coordinates, written in that rotating frame, gives four first-order ODEs (`gravity.py`, `Gravity.F`):

```
z̈ = −GM/(r0 + z)² + (r0 + z)(ω0 + φ̇)² + F_r/m
φ̈ = −2(ω0 + φ̇)ż/(r0 + z) + F_θ/(m(r0 + z))
```

Working relative to the reference orbit makes the interesting quantity, how far the debris is from where it "should" be, the thing you integrate directly. F_r and F_θ are hooks for thrust or drag; they're zero in every run here.

`ode_rk4.py` holds a generic fixed-step RK4 class. A subclass only supplies `F(t, V)`, so the same integrator drives the orbit and the cyclotron. Earth's constants are textbook values (G = 6.673e-11, M = 5.97e24 kg, R_E = 6370 km), which give a 500 km reference period of 5,668.5 s (94.5 minutes).

`run_gravity.py` integrates three scenarios for 12,000 s (about 2.1 reference orbits):

- (a) debris on the reference orbit stays there: z = −1.6e-9 m at the end;
- (b) debris on a circular orbit 1 km higher keeps z = 1000.0 m but falls behind, since higher orbits are slower: φ = −0.0029 rad, about 20 km, after 12,000 s;
- (c) a 100 m/s prograde kick gives the ellipse in the figure above.

To check the integrator I don't compare it with itself. `make_figures.py` computes energy and angular momentum from the state at every step, and compares the end position in scenario (c) with the exact solution of Kepler's equation.

### Side example: a cyclotron

![Proton spiralling outwards inside the cyclotron's two Ds](assets/cyclotron.png)

`cyclotron.py` reuses the same RK4 class for a proton in a uniform 1 T field inside two 1 m D-shaped electrodes, with 2 MV across the 2 cm gap. Instead of an oscillating voltage, the gap field is static and flips sign between the left and right halves, so the proton is pushed forwards on every crossing. That stands in for an RF field synchronised to the orbit, which is only valid non-relativistically: the proton ends at v/c = 0.257 (γ ≈ 1.035), where a real fixed-frequency cyclotron would already be about 3.5% out of step.

## How this evolved

This began in January 2022 as a computational physics coursework exercise on space debris. The course provided the scaffolding: the `ODE_RK4` base class, skeletons of `Gravity` and `CyclotronRK4` with blanks to fill in, the `run_*.py` driver scripts and the plotting helpers. I derived the equations of motion and wrote `Gravity.F`, the closest-approach tracking (`dist_2_reference`, `post_integration_step`, `min_min`) and `fit_high_atmosphere.py`. I finished the cyclotron's Lorentz force, gap field and starting conditions in September 2025, when I uploaded the code (commit `53de21e`). The exercise also had a rendezvous part, a thrust manoeuvre to reach the debris, which I removed at that point because it was unfinished. In November 2026 I added `make_figures.py` with the checks above, these figures and this README; the physics code is unchanged apart from deleting the template's "add your code here" comments.

## Limitations and next steps

- The debris-to-reference distance is wrong. In `gravity.py:62-63` a bracket closes the square root too early, so it computes √(r0² + r²) − 2·r0·r·cos φ instead of √(r0² + r² − 2·r0·r·cos φ). The closest-approach tracking built on it (`post_integration_step`, `min_min`) gives meaningless numbers. Nothing in Results uses it.
- The atmospheric density fit fails without saying so. `fit_high_atmosphere.py` fits ρ(h) = a·e^(−λh) + B·h^(−s) to 23 density points from 20 to 1,000 km in linear space with no starting values. `a` never moves from 1.0, the exponential term vanishes, and what's left is a power law that is off by up to a factor of 137. The plot shows the log density but not the fit, and the printed λ uses the wrong unit conversion.
- The physics is planar two-body motion around a point-mass Earth: no drag (the density is never connected to F_r and F_θ), no J2, no Sun or Moon.
- Fixed-step RK4 isn't symplectic, and the step size is hard-coded rather than chosen from an error target.
- There are no tests, the plots block in windows, and the scripts only run from the repo root.

Next, I want to fix the distance function and finish the rendezvous problem, then propagate real debris from CelesTrak orbital elements with SGP4 alongside my own integrator, and add drag with a standard atmosphere model, validated against the dates of real re-entries.

## Credits

- The `ODE_RK4` class, class skeletons and driver scripts come from the 2022 course template. The MIT licence covers my own code.
- `data/AthmDensity.csv`: a table of atmospheric density against altitude from the coursework. Its original source wasn't recorded.
- [NumPy](https://numpy.org) (BSD-3-Clause), [SciPy](https://scipy.org) (BSD-3-Clause), [Matplotlib](https://matplotlib.org) (Matplotlib licence, PSF-based).
