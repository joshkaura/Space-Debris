# Space-Debris

A hand-written RK4 orbit integrator, checked against SGP4 on 2,681 pieces of real debris from the Fengyun-1C, Cosmos 2251 and Iridium 33 breakups, with a drag model tested against real re-entry dates.

![Debris from three breakups, propagated with SGP4 from CelesTrak elements dated 29 October to 27 November 2026](assets/debris_clouds.gif)

Each dot is one tracked fragment: Fengyun-1C (1,989 objects, orange), Cosmos 2251 (582, cyan) and Iridium 33 (110, magenta), at 07:39 UTC on 27 November 2026. The elements are CelesTrak's current GP data, fetched on 27 November 2026; individual element sets are between 0 and 29 days old, and SGP4 loses accuracy as they age, so positions are good to a few kilometres at best. [A still](assets/debris_clouds.png) is in `assets/`.

## Results

Everything below comes from a run of the commands in "Run it". The first block is the 2022 coursework integrator, unchanged. The rest is new.

### The integrator

All numbers come from `uv run python make_figures.py`, which drives the `Gravity` and `CyclotronRK4` classes and checks them against analytic results.

| Check | How it's measured | Result |
|---|---|---|
| Height gained after a +100 m/s kick | Max of z over 12,000 s at dt = 0.1 s, against vis-viva | 373,100.1 m vs 373,100.1 m (difference 1.9e-7 m) |
| Energy conservation | Max relative error in specific orbital energy over 12,000 s, dt = 0.1 s | 3.8e-15 |
| Angular momentum conservation | Same run, specific angular momentum | 1.8e-15 |
| Energy over ten orbits | Max relative energy error, dt = 0.1 / 10 / 100 s | 1.3e-14 / 1.2e-12 / 1.5e-8 |
| Order of accuracy | Position error at t = 12,000 s against the exact Kepler solution, dt = 100, 50, 20, 10 s | 4.97 m, 0.30 m, 7.6 mm, 0.47 mm: observed order 4.04, 4.02, 4.01 |
| Cyclotron (side example) | Proton, B = 1 T, 2 MV across the gap, 0.5 µs | 0.100 MeV to 31.1 MeV, maximum radius 0.815 m inside 1 m Ds |

![Relative energy error over ten orbits for three step sizes](assets/energy_drift.png)

At dt = 0.1 s the energy error is round-off, between machine epsilon and about 1e-14. At 10 s and 100 s the RK4 truncation error shows up as a once-per-orbit oscillation, and it shrinks by about 10^4 for a 10x smaller step, as a fourth-order method should. RK4 isn't symplectic, so over much longer runs I'd expect a slow drift; I haven't run one. The convergence test is the stronger check: halving the step cuts the error against the exact solution by about 16. It also shows dt = 0.1 s is roughly 100x smaller than needed.

The same orbit and cyclotron numbers are now asserted in `tests/`, along with the fixed debris-to-reference distance (see "How this evolved").

### My integrator against SGP4

I took SGP4's position and velocity at the element epoch for three Fengyun-1C fragments and integrated them for three days with `Orbit3D` (`debris/orbit3d.py`): my RK4 class on a 3D point-mass Earth, with J2 and drag as options, dt = 10 s. SGP4 is the reference only in the sense that it is what the catalogue uses; it is not truth. Distance from the SGP4 position, in km, after 1 day and after 3 days:

| Object (perigee) | Two-body | + J2 | + J2 and drag (MSIS) | + J2 and drag, speed matched on day 1 |
|---|---|---|---|---|
| 32203 (276 km) | 594 / 2,258 | 83 / 724 | 56 / 475 | 12 / 343 |
| 30392 (735 km) | 130 / 365 | 13.3 / 41.2 | 13.3 / 41.1 | 1.0 / 1.9 |
| 29931 (857 km) | 1,242 / 3,696 | 1.2 / 5.4 | 1.2 / 5.4 | 0.5 / 1.3 |

![Distance between my RK4 positions and SGP4 over three days, for three objects and four model variants](assets/rk4_vs_sgp4.png)

What this shows:

- J2 matters most. Without it the error is thousands of kilometres after three days, because the orbit plane turns by about a degree a day and the perigee by more. Adding it cuts the 857 km error by a factor of about 700.
- Drag matters only for the 276 km object (475 km against 724 km). Its B comes from the element set's B* (B = 12.74 x B*, m²/kg), and I don't know how good that is. The 735 km and 857 km objects have a B* too small to matter over three days.
- Over 97% of the remaining error is along-track, the direction the orbit is travelling: I'm early or late on the same path rather than on a different one. That is what a small mean-motion mismatch looks like. SGP4 starts from its own osculating state; the mean elements it propagates are not the same thing, and it carries J3, J4 and short-period terms that I leave out.
- The last column tests that reading. One scalar, the initial speed, is fitted to SGP4's first day, and days 2 and 3 are then compared. For the 735 km object the speed changes by a factor of 1 - 7.2e-6 (about 5 cm/s) and the three-day error falls from 41 km to 1.9 km. The day-1 figure is in-sample, the day-3 figure is not. I haven't separated how much of the remaining 1 to 2 km is J3/J4, short-period terms or SGP4's own drag model.
- For the 276 km object the speed fit doesn't rescue it (343 km), which points at the drag model: B from B* and a density averaged over the globe are probably too crude for an object that low. I haven't isolated which.

### Atmospheric density

The 2022 fit failed silently (see "How this evolved"). `debris/atmosphere.py` replaces it with a log-space fit, and `uv run debris atmosphere` prints the comparison below. Error is the largest gap in log10 density against the coursework table (a gap of 1 is a factor of 10).

| Model | Max error, 20-1,000 km | Max error, 150-1,000 km |
|---|---|---|
| 2022 fit, a·exp(-λh) + B·h^-s, linear space | 2.14 (a factor of 137) | 2.14 |
| One exponential above 150 km, scale height 63.6 km | n/a | 0.87 (a factor of 7) |
| Piecewise exponential, nine bands (scale heights 6.7 to 130 km) | 0.11 | 0.03 (8%) |

![Density against altitude: the coursework table, the failed 2022 fit, two working fits and MSIS at solar minimum and maximum](assets/density.png)

The piecewise fit reproduces the table, but the table is only one atmosphere. MSIS 2.1 (through `pymsis`, with observed F10.7 and Ap, averaged over longitude and latitude) gives densities that differ from it with the date: between 300 and 600 km the table is 2.0 to 3.5 times MSIS in December 2020 and 0.19 to 0.47 times MSIS in October 2024. At 400 km the ratios are 2.9 and 0.36. The coursework table has no date, so it can't be right for both, and for decay work I use MSIS.

### Decay against real re-entries

`debris/decay.py` predicts how long an object takes to come down. It integrates the orbit-averaged drag rates da/dt and de/dt (from the Gauss equations, 64 points round the orbit) with my RK4 class, using MSIS density with the Sun's observed F10.7 and Ap up to the end of the forecast in CelesTrak's space-weather file (9 January 2027 here). It stops when perigee reaches 120 km.

The test set is a rule, not a pick: every rocket body in CelesTrak's SATCAT launched since 1 June 2025 that decayed 40 to 500 days after launch and was last seen in a low orbit (apogee 400 km or less). That gives 24 objects, of which 23 have a first element set in CelesTrak (the 24th returns a 404). Each is propagated from its first element set and the predicted decay is compared with the SATCAT decay date. Ballistic coefficient B is the unknown, and I tried two ways to get it from that same first element set:

- from its B* (B = 12.74 x B*);
- from its MEAN_MOTION_DOT, by choosing B so my averaged da/dt matches the decay rate that field implies at the epoch.

Both leave four of the 23 with B of zero or less, which can't be predicted.

| B taken from | Usable | Decayed within 1,000 days | Predicted / actual lifetime, median | Within a factor of 2 | Within 25% |
|---|---|---|---|---|---|
| B* | 19 of 23 | 16 | 2.46 | 5 of 19 | 0 |
| MEAN_MOTION_DOT | 19 of 23 | 17 | 1.32 | 9 of 19 | 7 |

![Predicted against actual days from first element set to decay for 23 rocket bodies](assets/decay_check.png)

So drag-driven decay works to within a factor of two for about half the objects when B is taken from the rate of decay, and the B* route is worse: it systematically overestimates the lifetime, which is what a too-small B would do (SGP4's B* absorbs SGP4's own density model, so converting it to a different atmosphere isn't clean). The scatter is large. The objects are tumbling stages whose area changes, first element sets are the least reliable of a stage's life, and decay times of 40 to 100 days run through a changing solar cycle. SATCAT's decay date is the day tracking ended, and my 120 km criterion is within about a day of that. Fitting B to the first element set means the test checks the altitude and solar-activity dependence of the model, not its absolute density.

I first tried the Cosmos 2251 and Fengyun-1C fragments that SATCAT lists as decayed in 2025 and 2026. Their first element sets are from November 2020, and for the four I tested my model could not bring them down even with B* multiplied by 8, while SATCAT's last perigees for most of them were 400 to 640 km. I suspect these are administrative decays of lost objects, not drag, and I dropped them without investigating further.

## Run it

```bash
uv sync
uv run debris fetch        # three CelesTrak groups into data/cache (3 requests)
uv run debris render       # assets/debris_clouds.gif and .png
uv run debris atmosphere   # density fits and MSIS comparison, assets/density.png
uv run debris compare      # RK4 against SGP4, assets/rk4_vs_sgp4.png
uv run debris decay        # SATCAT re-entry check, assets/decay_check.png
uv run pytest              # 20 tests, no network
uv run python make_figures.py   # the original integrator checks and figures
uv run python run_gravity.py    # the original three scenarios (opens plot windows)
```

The data goes into `data/` and is not committed. `debris fetch` follows CelesTrak's guidance: one request per group, JSON from the `.org` domain, files cached and reused, and a refresh refused inside two hours (CelesTrak publishes new elements every two hours). A 403 or 404 stops that request without a retry. `debris decay` makes one SATCAT request (`NAME=R/B`, 2.4 MB) plus one `gp-first` request for each of the 23 objects, 3 seconds apart, and caches every answer. `pymsis` downloads CelesTrak's space-weather file `SW-All.csv` the first time MSIS runs.

Timed on an Apple M6 (12 cores, 32 GB) with Python 3.14, NumPy 2.5, SciPy 1.18, sgp4 2.27 and pymsis 0.13, threads capped at 4, while other jobs were using the machine: `fetch` 3 s (cached), `render` about 85 s, `atmosphere` 34 s the first time, `decay` 1 min 54 s with the element sets cached, `compare` 5 min 35 s, `pytest` under 5 s, `make_figures.py` 1 min 43 s.

## How it works

The original integrator (`debris/gravity.py`) measures the state relative to a reference satellite on a circular orbit of radius r0 = R_E + h, which goes round at ω0 = √(GM/r0³). The debris sits at radius r0 + z and angle φ ahead of the reference, so the state is (z, ż, φ, φ̇). Newton's law in polar coordinates, written in that rotating frame, gives four first-order ODEs (`Gravity.F`):

```
z̈ = −GM/(r0 + z)² + (r0 + z)(ω0 + φ̇)² + F_r/m
φ̈ = −2(ω0 + φ̇)ż/(r0 + z) + F_θ/(m(r0 + z))
```

Working relative to the reference orbit makes the interesting quantity, how far the debris is from where it should be, the thing you integrate directly. `debris/ode_rk4.py` is a generic fixed-step RK4 class: a subclass only supplies `F(t, V)`. The same class drives the cyclotron, the 3D orbit and the decay integration. Earth's constants in `gravity.py` are textbook values (G = 6.673e-11, M = 5.97e24 kg, R_E = 6370 km), which give a 500 km reference period of 5,668.5 s.

`run_gravity.py` integrates three scenarios for 12,000 s (about 2.1 reference orbits): debris on the reference orbit stays there (z = -1.6e-9 m); debris on a circular orbit 1 km higher keeps z = 1000.0 m but falls about 20 km behind; and a 100 m/s prograde kick gives the ellipse below.

![Debris orbit after a 100 m/s prograde kick at 500 km, in the inertial frame and relative to the reference orbit](assets/orbit.png)

A real object is not near any reference orbit, so `debris/orbit3d.py` uses inertial Cartesian coordinates instead. It uses WGS72 constants because SGP4 does. J2 is the standard zonal acceleration. Drag is -½ B ρ |v_rel| v_rel with B = Cd·A/m and the atmosphere turning with the Earth.

`debris/sgp.py` wraps the `sgp4` library, which reads CelesTrak's JSON (CCSDS OMM fields) directly. Positions are in the TEME frame; the pictures use them as if inertial, which is fine at this scale.

`debris/decay.py` doesn't integrate the orbit step by step, which would be about 860,000 steps at 10 s for a 100-day life. It integrates the orbit-averaged semi-major axis and eccentricity instead, with a step that shrinks as perigee falls. The averaging includes the Earth's rotation (a factor (1 - ωr cos i / v)²) and the oblate surface (a mean radius correction by inclination). It ignores J2's effect on perigee, which changes the height at which the density is sampled.

### Side example: a cyclotron

![Proton spiralling outwards inside the cyclotron's two Ds](assets/cyclotron.png)

`debris/cyclotron.py` reuses the RK4 class for a proton in a uniform 1 T field inside two 1 m D-shaped electrodes, with 2 MV across the 2 cm gap. Instead of an oscillating voltage, the gap field is static and flips sign between the left and right halves, which stands in for an RF field synchronised to the orbit. That is only valid non-relativistically: the proton ends at v/c = 0.257 (γ ≈ 1.035), where a real fixed-frequency cyclotron would already be about 3.5% out of step.

## How this evolved

This began in January 2022 as a computational physics coursework exercise on space debris. The course provided the scaffolding: the `ODE_RK4` base class, skeletons of `Gravity` and `CyclotronRK4` with blanks to fill in, the `run_*.py` driver scripts and the plotting helpers. I derived the equations of motion and wrote `Gravity.F`, the closest-approach tracking (`dist_2_reference`, `post_integration_step`, `min_min`) and `fit_high_atmosphere.py`. I finished the cyclotron in September 2025, when I uploaded the code, and removed an unfinished rendezvous part of the exercise.

In November 2026 I added the integrator checks above, then this round of work:

- The debris-to-reference distance was wrong. A bracket closed the square root too early, so it computed √(r0² + r²) − 2·r0·r·cos φ instead of √(r0² + r² − 2·r0·r·cos φ). At φ = 0 it returned about −9.4e13 m for a debris on the reference orbit instead of 0. I fixed the bracket and rewrote `min_min`, which also indexed a flattened array in a way that could return a distance in place of a time, and added tests at φ = 0, π/2 and π and against a brute-force minimum.
- The 2022 atmosphere fit never worked: `curve_fit` with no starting values, in linear space, on densities spanning 14 orders of magnitude, left `a` at 1.0 and the exponential term at zero, so what remained was a power law that was off by up to a factor of 137. It also never plotted the fit. I replaced the script with the log-space fits above.
- I added the 3D integrator, the SGP4 comparison, the decay estimate, the CLI, tests (the order of convergence, conservation, the distance function, the density fit on synthetic data, J2 nodal regression against the analytic rate, the CelesTrak cache, the decay rate) and CI.
- The course files moved into the `debris/` package with no other change to the physics.

## Limitations and next steps

- The three-day comparison is three objects, all Fengyun-1C fragments. Three is too few to quote a typical error; it shows the size of the effects and where they come from.
- 3D propagation uses SGP4's osculating state as the starting point, so a mean-motion offset of a few parts per million appears. I haven't tried converting to SGP4's mean elements or adding J3, J4 and short-period terms to see how much of the last 1 to 2 km goes.
- Decay uses a globally averaged density, a ballistic coefficient fixed for the life of the object and no J2 coupling. It is tested on rocket bodies launched since June 2025 and says nothing about long lifetimes, nor about objects above about 600 km, where solar activity and the exponential atmosphere matter more.
- The test set is 23 rocket bodies and 19 of them gave a usable B. The result (median 1.3x, half within a factor of 2) has wide error bars and I haven't put an interval on it.
- The debris pictures use graticule lines, not coastlines, and a simple Lambert shading with the Sun from a low-precision formula. The Earth is not rotated to match the date.
- Fixed-step RK4 isn't symplectic and the step size is chosen by hand.

Next, I'd like to compare with `scipy.integrate.solve_ivp` (DOP853) and a symplectic integrator over thousands of orbits, restore the rendezvous problem the course set, and extend the decay test to objects with a known ballistic coefficient so that B isn't fitted at all.

## Credits

- The `ODE_RK4` class, class skeletons and driver scripts come from the 2022 course template. The MIT licence covers my own code.
- Orbital elements and decay dates: [CelesTrak](https://celestrak.org) (T. S. Kelso), GP data and SATCAT, fetched 27 November 2026. The data comes from the US Space Force's 18th Space Defense Squadron and is not redistributed in this repo.
- [sgp4](https://github.com/brandon-rhodes/python-sgp4) by Brandon Rhodes (MIT), a port of the Vallado, Crawford, Hujsak and Kelso reference code (Spacetrack Report 3 revisited, 2006).
- NRLMSIS 2.1 (Emmert et al., 2021), through [pymsis](https://github.com/SWxTREC/pymsis) (MIT), with observed and predicted F10.7 and Ap from CelesTrak's `SW-All.csv`.
- `data/AthmDensity.csv`: a table of atmospheric density against altitude from the coursework. Its original source wasn't recorded.
- [NumPy](https://numpy.org) (BSD-3-Clause), [SciPy](https://scipy.org) (BSD-3-Clause), [Matplotlib](https://matplotlib.org) (Matplotlib licence, PSF-based), [Pillow](https://python-pillow.org) (MIT-CMU).
