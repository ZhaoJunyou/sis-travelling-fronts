# Arithmetic and numerical checks

**Repeated changes in speed selection and front reversal in a diffusive SIS model with vaccination**  
Junyou Zhao, School of Mathematical Sciences, Nankai University

The main results are analytic. These files reproduce the finite inequalities, rational comparison functions, stationary enclosures and examples. The scripts check specified calculations. They cannot verify a maximum principle, an existence argument, an asymptotic remainder in function space or the novelty of a theorem.

## Running the checks

Unpack the entire directory. Work in the directory containing this file and `verify.py`. With a standard Python 3 installation, run

```sh
python -B verify.py
```

This recomputes all 40 points of Figure 2. For a shorter run, use `python -B verify.py --brief` to omit that recomputation. To check the printed coordinates and table entries directly as well, pass the path to the paper source. In the arXiv archive the command is

```sh
python -B verify.py --tex ../main.tex
```

With SymPy installed, add `--all` to include the symbolic checks. The option can be combined with `--tex`. The optional collocation run below is separate. A failing test raises an exception and returns a nonzero status. The programs read local data, use no network and write results to standard output. Keep the folder layout unchanged.

The release was tested with CPython 3.13.15 and, for the optional modules, SymPy 1.14.0, NumPy 2.5.5 and SciPy 1.18.1. The rational and interval tests use the Python standard library. Floating-point conversions of margins in the terminal output are for display only. The comparisons in the last part of `reported.py` inspect already rounded numerical data.

## Map to the manuscript

| Result | Files and checks |
|---|---|
| Theorem 2.1 and Sections 3 to 6 | `uniform/check.py` evaluates 102 scalar inequalities. `uniform/identities.py` checks 58 symbolic identities. Some are auxiliary consistency checks. |
| Table 2, Appendix B | `speed/witnesses.json` gives three pairs of comparison profiles. `speed/polynomial.py` works in the shifted Chebyshev basis. `speed/independent.py` differentiates the original profiles in powers and uses Bernstein subdivision. |
| Table 3 | `speed/speed.py` and `speed/speeds.json` treat 13 rates, including the six printed rows. At each rate two functions bound the normalized speed to within 10^-8 of the given center. |
| Zero growth and zero speed | `speed/endpoint.py` and `speed/endpoint.json` check two trial speeds at zero growth and two direct comparisons at speed zero. The saddle-node bracket comes from the discriminant. |
| Merger in Section 14.1 | `speed/fold.py` and `speed/fold.json` test three profiles at the same parameter. The sign pattern and the curvature estimates in Section 6 confine the merger to an interval of width 2 times 10^-24. |
| Theorems 2.3 and 2.4 | `standing/window.py` evaluates 44 inequalities for the crossing. `standing/symbolic.py` checks 58 identities for stationary profiles, moments and related expansions. `spacing.py` checks 35 identities for the local cutoffs, including their equality cases. |
| Theorem 2.5 and Section 13 | `ordering.py` verifies 57 scalar tests, including the three disjoint intervals in Section 14.1. Run `python -B ordering.py --symbolic` for 14 identities for the derivative, the dilation and the asymptotic locations. |
| Standing rate, Appendix A | `standing/certify.py` evaluates moments in a quadratic field using exact fractions. `standing/intervals.py` independently differentiates and multiplies polynomials with outward rounding on a 10^-94 grid. |
| Example in Section 14.2 | `standing/cross.py` searches for the crossing with order 14, checks the signs again with order 18 and independently encloses the rate at order 16. `standing/regression.py` checks additional examples and rejected inputs. |
| Figure 2 | `guide/points.csv` lists the endpoints for 10^16 times the difference between the reversal fraction and 8/9. The order-12 recomputation is `python -B standing/cross.py --points`. |
| Rounding and independent diagnostics | `reported.py` checks the two ratios, explicit brackets, speed conversion and the finite-domain summary. When given `main.tex`, it also compares the source of the numerical tables and the plotted points. |

### Reading the profile data

Within each JSON record, all coefficient vectors are in ascending order of shifted Chebyshev degree with common denominator `10**decimals`. The field `power` is the exponent in `y=X**power`. The speed-two records use `phi` for the correction to the unit slope and `Z=z0+X**Ypower*Y` for the second profile correction. The fixed-speed records use `Q` and `Z` directly. The physical endpoint profiles additionally scale the amplitude by 0.004, the inverse length by 0.0016 and the correction by 0.0016 squared. See Appendix B and the exact residuals in `speed/endpoint.py`.

Positive signed margins are required on the entire closed interval after removing the specified endpoint factors. The two polynomial bases use the same input coefficients. Agreement checks the algebra through two implementations. The validity of comparison still depends on the analysis in the paper.

### Reproducing the stationary bracket

```sh
python -B standing/certify.py
python -B standing/intervals.py
python -B standing/enclose.py --order 24
```

These commands use the first parameter set of Section 14. The first two calculations certify opposite moment signs at the stated endpoints, separated by 10^-30. The third solves directly for an enclosure using the derivative bounds. To change parameters pass exact decimals or fractions to `--sigma`, `--mu`, `--gamma` and `--omega`. The solver enforces the sufficient conditions in Appendix A. A rejected parameter set makes no statement about the existence of a stationary front outside that regime.

### Optional independent collocation

```sh
python -B standing/bvp.py > bvp-new.csv
```

This requires NumPy and SciPy. The reference output is `standing/bvp-check.csv`. For each of 48 parameter sets the solver fits the stationary parameter on three finite domains, with half-lengths 20, 28 and 40. It uses the two cooperative equations and an integral phase condition. The largest change from 28 to 40 was below 2 times 10^-11 on the reference run. Mesh sizes and last digits can change across environments. These finite-domain observations are separate from the error bounds proved in Appendix A.
