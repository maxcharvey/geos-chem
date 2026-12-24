# Classic fullchem retry regression

Run from the science repository root with Python 3, Git, and gfortran with OpenMP support.

```sh
python3 -B test/kpp-recovery/check.py
```

The default test uses a synthetic HBr decay. It compiles the retry sections from the working tree and the pinned 14.8.1 release against the same generated fullchem solver. The test checks source identity and uses saved, constant reaction rates. In a coupled run GEOS-Chem recomputes rates before each retry.

The first two attempts keep the release settings. Only a pair of step underflows with standard Classic fullchem and Rodas3.1, auto-reduction off and valid starting inputs is eligible for one extra call. The third call starts from the original state and limits internal steps to 10 s. Its status is logged with the grid indices. A failed or invalid recovery still takes the fatal path.

Pass one or more local files as positional arguments to compare additional frozen states. Each file begins with a case count, followed by five whitespace-delimited records per case.

1. Label without spaces and starting step in seconds. Extra fields are ignored.
2. Twenty integer KPP controls.
3. All 362 initial concentrations in KPP order.
4. The 359 absolute tolerances.
5. All 1067 reaction constants.

Use only the 14.8.1 fullchem mechanism and the standard 1200 s interval with relative tolerance 0.005. The comparison requires successful baseline completion. It covers the concentrations before the driver clips negatives, solver status and controls, predicted next step and retry accounting. For single-state files the harness also injects two failures, then compares the rescue against a direct capped solve. Choose single-state fixtures where that solve should succeed.

The fault tests cover ineligible settings, mixed errors, failed or invalid endpoints and recovery followed by a clean cell. Fault injection exercises control flow, without establishing that an atmospheric double failure will recover. The harness runs sequentially. Validate the complete threaded driver and restart continuity separately.

The default suite also contains a synthetic two-reaction test. Only HOBr + BrSALA (819) and HBr uptake (825) have nonzero rates. With a 900 s initial proposal the solver itself returns two step underflows on the release path. The candidate must reach 1200 s, match a direct capped solve, conserve bromine and agree with an independent solution for all four bromine species. With x = HOBr, y = BrSALA and z = HBr, the sum y − x + z is constant and z decays exponentially. The linear differential equation for 1/x then gives a scalar integral evaluated by Simpson quadrature on two grids. The test requires a peak absolute difference below 0.05 times the species tolerance scale. This constructed state tests numerical recovery. It supplies no estimate of the frequency or cause of atmospheric failures.
