# Changelog

Notable solver, configuration and workflow changes. Validation evidence is in
[tests/VALIDATION.md](tests/VALIDATION.md).

## December 2026

| Area | Change |
| --- | --- |
| Coupling | Volume, surface and battery coupling are `couplingModel` strategies selected from `constant/cellProperties`; the selection is logged at startup. |
| Coupling controls | `nCouplingIter` and the new `couplingTolerance` [V] in the main `fvSolution` are re-read every step. Volume coupling logs each iteration's maximum potential change and stops below the tolerance; the default 0 keeps the previous fixed count. |
| Main thermal equation | `EEqns.H` became `fuelCellSystem::solveThermal()`, which owns the `thermalSecant` state. |
| Region interface | Sub-mesh dispatch uses `regionType` virtual functions instead of type-name comparisons. |
| Input checks | Misspelled `electricControls` entries are rejected; entries for the inactive control mode produce a warning. |
| Maintenance | GitLab CI runs the lightweight checks; `tests/check_bundled_tools.py` keeps tutorial helper copies identical to `run/tools`. |

## October 2026

The current checkout includes the following solver and case-workflow changes:

| Area | Change |
| --- | --- |
| Electric solution | Newton-linearized reaction sources and voltage-step-limited galvanostatic control; additional coupling iterations re-solve only electric regions. |
| Coupled thermodynamics | Continuous-phase temperature follows the main mesh through composition changes. Electric current and Joule heat use the potential equation's discrete face flux. |
| Reactions | Named electrochemical pathways can share potential equations and run alongside native OpenFOAM chemical reactions. SOFC_CO_H2 demonstrates H2/CO pathways and water-gas-shift chemistry. |
| Surface electrochemistry | Independent paired-face kinetics and scalar current/voltage control run inside the same `openFuelCell` executable, without potential equations. Configure `surfaceElectroChemistry` in main `constant/cellProperties`; SOFC_surface provides an example. |
| Low-temperature surface reactions | PEMFC_surface couples cathode gas/liquid flow, membrane-water diffusion/drag, finite-rate sorption and hydration-dependent membrane resistance without potential equations. |
| Isothermal battery | LIB_DFN adds binary-electrolyte concentration/potential transport, spherical active-material diffusion and paired intercalation reactions inside the existing executable. Its parameters are illustrative. |
| Ion transport | LIB_NP uses ideal dilute multi-ion Nernst-Planck equations, electroneutrality and charge-conservative face fluxes. The electrode potential reference includes the reacting ion's activity. |
| Configuration | Collector controls live in main `constant/regionProperties`; regional model settings live in `constant/<region>/regionProperties`. Electrochemical and ordinary chemical reaction dictionaries have separate names. |
| Porous species transport | `dustyGas` uses coupled `general` transport by default; `wilke` explicitly selects its scalar approximation in the same `diffusivityModel` dictionary. |
| Composition inputs | Missing native mass-fraction files can be initialized from `X.<species>` mole-fraction fields, including supported inlet boundary values. Existing mass-fraction files take precedence. |
| Inlet velocity | `utilizationInletVelocity` computes reactant feed from prescribed current, reactant composition and utilization, using global patch sums in parallel. |
| Case preparation | Each case has a complete Makefile and bundled Python mesh tools. The main mesh is partitioned once; sub-meshes inherit processor IDs. Reconstruction and export cover the main mesh and all named regions. |
| Maintenance | Case-insensitive source/include naming, repository-local agent instructions and regression guides support subsequent development. |

Detailed configuration interfaces are described in the
[README](README.md#current-numerical-and-development-notes). Restart after model or
dictionary changes. Use `make parallel` to regenerate coupled partitions after
remeshing.

The [composition and inlet guide](tests/inlets/README.md) documents X conversion
and utilization settings. X conversion generates only
missing working Y files and supports static boundary types; complex time-varying
X conditions require native Y inputs. Utilization specifies Faradaic feed sizing;
users must allocate current among multiple inlets or reaction pathways.

The [test index](tests/README.md) lists focused regression commands for source
checks, configuration, composition inputs, DGM and Nernst pressure conventions.
Current v2606 verification is recorded in [tests/VALIDATION.md](tests/VALIDATION.md),
including SOFC serial/two-rank startup, Y-based restart and the four-species
SOFC_CO_H2 X/Y comparison with ordinary chemistry enabled.
Short startup tests establish configuration and numerical behavior; steady-state
convergence and physical calibration require separate checks. Mixture/phase-change
model completeness is not established by these tests.
