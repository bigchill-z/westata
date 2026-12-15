# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html) — with
the caveat that `0.0.x` explicitly carries **no stability promise**.

---

## [0.7.23] - 2026-12-15

### Added

- **A full Stata-compliance audit of robust VCE and `e()` identities.** New internal helpers:
  `_normal_tail` (accurate normal selection terms), `_ts_ml` (bracketed ML derivatives, alternating
  BHHH/BFGS), `_garch_ml` (Stata's default ARCH/GARCH ML search), and `_hdfe_interactions`
  (alternating projections for absorbed interactions). `westata.cao_chen` replicates the balanced-panel
  Cao-Chen case.

- **New `replicate_precision="stata"` for jackknife/bootstrap** (12-14): Jackknife and Bootstrap default
  to double precision; Stata requires its own precision, selected per replicate with no loss of ordinary
  precision. Verified on StataNow 19 / auto.dta (`regress mpg weight`, mean mpg): Jackknife diff
  `2.196e-16`, Jackknife mse `0`, Bootstrap `2.099e-16`; ordinary mode does not pass.

### Fixed

- **NB1/NB2, quantile, resample, limited-dependent (Heckman/etregress/intreg/tobit/truncreg), count,
  nonlinear, HDFE, ARIMA/ARCH/GARCH, treatment-effects, panel and survey estimators:** many `e()`
  identities and robust-VCE paths were made Stata-exact; the full comparison report is in
  `docs/STATA_AUDIT_2026-12-13.md` + CSV (383 points across seven domains).
- **NL robust VCE and nlcom/testnl consistency**; **intreg label alignment**; **Heckman/etregress robust VCE**;
  **xtivreg robust VCE**; **mlogit cluster VCE**; **truncated-regression VCE at the narrow-interval limit**
  (fourth-order midpoint expansion instead of catastrophic cancellation).
- **`rddensity` histogram denominator** (12-13): the "shape correct, scale wrong" 7.3% height bias came
  from using the wrong sample as the histogram denominator.

### Documentation

- `error.md`: generated column names must not contain `-`/`.` (formulaic reads them as subtraction);
  continuous-by-dummy columns must not go into high-dimensional FE blocks (singleton rows silently dropped).

### Note

809 changed/new tests pass (1 skipped: requires `CAO_CHEN_DATA`); `check_naming` 0 findings;
`check_api_conventions` 0 to fix. Temporary `retest/` diagnostic scripts are not shipped.

---

## [0.7.22] - 2026-12-13

### Fixed

- **`rddensity` binomial windows now rank distances across both sides.** The old code took the
  `count`-th nearest distance separately on each side and copied the larger to both. Stata ranks the
  absolute distances globally and includes all ties at the boundary. Verified on the Senate data: ten
  windows yield counts `(8,12) (17,25) (25,34) (45,47) (51,55) (66,65) (79,71) (94,86) (105,94)
  (115,107)` with p-values `.5034 .2800 .2976 .9170 .7709 1. .5678 .6020 .4785 .6386` -- all matching
  Stata.

- **The density plot keeps the two cutoff rows on their own sides.** Both rows carry `group == 1`, so
  splitting by that column put both at the right cutoff; the plot now reuses the fit's `left_mask`, and
  each cutoff point sits at `x = 0` on its own curve.

### Note

32 rddensity tests pass, including the new Senate binomial-window/cutoff-limit test (which runs with
data present). `check_naming` 0 findings; `check_api_conventions` 0 to fix.

---

## [0.7.21] - 2026-12-13

### Fixed

- **NB2 at the Poisson limit no longer keeps a phantom dispersion row in `e(V)`.** When `alpha < 1e-5`
  and the comparison likelihood is not higher, Stata drops `/lnalpha` from the covariance (the LR test
  loses one degree of freedom, Wald still tests all slopes).

- **Three audit findings, each reproduced against local StataNow 19.5:**
  - `rdwinselect` re-sorts duplicate running values consistently with Stata instead of leaving them in
    input order (the p-value ordering only changed on tied data).
  - Covariance-type convention: Stata's `p(0)` corresponds to HC2, Python's default was HC3.
  - Window handling: `msetwo` with `rho(.5)` now computes each side's `h` and `b` independently and
    carries the per-side bias-corrected SE/CI through.
  - `varsoc` now uses a common sample across lag orders, matching Stata's FPE (the previous per-order
    sample gave a different row count and FPE).
  - `nparch` uses the contiguous-terms formula so standard errors and the coefficient construction
    agree with Stata.

### Documentation

- Added `GLOSSARY.md`, `docs/ARCHITECTURE_ROADMAP.md`, and a full Stata replication audit
  (`docs/STATA_AUDIT_2026-12-13.md` + CSV: 383 comparison points across seven domains).

### Note

Repository regression: 11,784 cases, 0 failures (18 Stata-data cases also pass with the Senate dataset).
No tolerance widened, no registered grade relaxed.

---

## [0.7.20] - 2026-12-13

### Added

- **`rddensity(..., plot)` reproduces Stata's histogram.** The per-bin height is
  `count / (N_l + N_r) / width`, with `N_l`/`N_r` the FULL-SAMPLE side counts (senate 640+750=1390),
  not the bandwidth-in counts (620+675=1295) that choose the bin count. Using the latter made every
  bar uniformly 7.3% too tall. New `hist_frame()` exposes `hist_width`/`hist_center`/`hist_height`/
  `hist_group`/`hist_endl`/`hist_endr`. Options: `histogram`, `hist_n`, `hist_width`, `hist_range`.
  When only `hist_width` is given the bin count is inferred; giving `hist_n` too ignores the width.

---

## [0.7.19] - 2026-12-13

### Changed

- **All 334 user-facing functions and classes now carry complete NumPy-style docstrings.** The old
  docstrings documented only a fraction of the parameters (for example `margins()` documented 7 of
  29, `etable()` 6 of 13, `newey_west()` 2 lines), omitted Returns/Attributes, and hid deprecations
  in the body. Every public API now has a one-line summary, a Parameters section covering every
  `inspect.signature` parameter, a Returns (functions) or Attributes (classes) section, pseudocode
  Examples, and an explicit Stata-command correspondence. Enum-valued parameters list every
  accepted literal plus a single-line `Enum source:` marker naming the real code constant (or an
  explicit `n/a` with the reason where the value is validated inline or is a data field).

- **A mechanical quality gate now enforces this.** `scripts/check_docstrings.py` checks C1-C6 against
  the live objects plus C7 over the prose sources; `docs/DOCSTRING_SPEC.md` records the six decisions,
  the section templates, the enum rules, and the registration table for deliberate exceptions. Both
  are checked in. Current status: 334 public APIs, 0 findings; prose 0 findings.

- The generated API reference (`docs/API.md` / `docs/API.zh-CN.md` and `api_data.json`) was regenerated
  so it carries the new docstrings and this version. No numerical behaviour changed: the migration is
  docstring-only (verified by AST comparison against the previous release, with one semantically inert
  move of a class-attribute assignment that makes an existing string literal a real `__doc__`).

### Fixed

- The runtime-injected `level` keyword (added to every estimator `fit()` by `westata._level`) is now
  documented on those methods per `docs/DOCSTRING_SPEC.md` §4.5; previously it was invisible to
  `help()` and IDEs.

---

## [0.7.18] - 2026-12-13

### Fixed

- **`rdrobust`'s `bias_bandwidth=` and `rho=` were accepted but silently ignored.** The bandwidth
  selector unconditionally wrote its own `bias_bandwidth_left/right` into the result, and the resolver
  then preferred those side values over the caller's shared value -- so `bias_bandwidth=0.5` and
  `rho=0.5` both reported the selector's `b_l .58846443` and left `tau_bc` unchanged. The selector's `b`
  is now adopted ONLY when neither `bias_bandwidth` nor `rho` was supplied. Measured: `bias_bandwidth=0.5`
  gives `b .5` / `tau_bc .71872304`, `rho=.5` gives `b .69623978` (= `h/.5`) / `tau_bc .77791551`, and
  the default is unchanged at `b .58846443` / `tau_bc .75582529`.

- **The API manual's `TreatmentEffectsNnmatch` example used `.ate` after the class became a deprecated
  forwarder returning `TreatmentEffectResults`** (`.estimate`). The prose source is fixed and the manual
  regenerated; `tests/test_api_reference_is_in_sync.py` had been failing on this for one release.

### Tests

The two rdrobust contract tests written in December 7 were updated to the behavior Stata actually has:
`cerrd` is one of Stata's ten legal `bwselect()` selectors and is now accepted (a genuine typo is still
refused), and `rho(0.5)` drives `b = h/rho` exactly.

---

## [0.7.17] - 2026-12-12

### Added: `rddensity(..., plot=True)` -- Stata's manipulation-test graph, point for point

`ws.rddensity(x, plot=True)` now returns a matplotlib `(figure, axis)` carrying Stata's
layer order (red left / blue right density curves, shaded 95% bands, a solid cutoff line,
`legend(off)`, title "Manipulation Testing Plot", the running variable's name on x).
The numbers are not an approximation: `plot_frame()` returns Stata's 20 `genvars()`
columns (`grid / bw / f / cil / cir / group`) and reproduces Stata's own stored
`rd_*` variables.

MEASURED on `rdrobust_senate.dta` against StataNow 19 (`rddensity margin, plot genvars(rd)`):

| item | before | after |
|---|---|---|
| 4 bandwidth targets (`f_left/f_right/f_diff/f_sum`) | worst 5.4e-4 | **1e-12** |
| 20 grid points | right side off by one step | **exact** |
| 20 density values | right side up to 0.36% | **exact (< 1e-5)** |
| 20 band bounds (`cil`/`cir`) | ~13% narrow | **exact (< 1e-5)** |
| test statistic | -0.87557 | **-0.87527298860502301** (Stata's value) |

Options mirror Stata's names: `plot_n`, `plot_range`, `plot_grid` (`es`/`qs`),
`est_type` (`plotl_esttype()`), `ci_type` (`plotl_citype()`), `hide`, `show_legend`.

### Fixed: `rdbwdensity` used a Moore-Penrose inverse where Stata uses `invsym`

`rddensity_fv` calls Stata's `invsym(S)` -- the symmetric SWEEP generalized inverse --
while this package called `np.linalg.pinv`. On the pilot Gram matrix (condition number
about 4.5e13) the two disagree at ~1e-3 in the higher-order coefficients, and because
`h` is a fifth root of variance/bias, that surfaced as a **0.034% error on `h_right`**
and a 5.4e-4 error on `f_right`. The error was LEFT-RIGHT ASYMMETRIC (`bias_left` was
exact to 4e-9) because the right side of the senate data holds 37 ties against the
left side's 1. `_invsym` now reproduces the sweep; all four targets match to 1e-12.

### Fixed: two stacked specification errors in the plotted confidence band

1. **The band is the `q = p + 1` fit, not the `p` fit.** Using `p` made every standard
   error uniformly 0.75x (`rd_f` stores the p-fit while `cil`/`cir` are built from the
   q-fit -- 0.00076938 versus 0.00066326 at the left edge -- so the two cannot share a
   single curve);
2. **The influence function is indexed by unique value x frequency**, then expanded with
   `rddensity_rep`. Treating each observation as its own unique value left the band
   ~1000x too narrow, and no `weights_normal` multiplier (1, n, 1/n, sqrt(n)) repaired
   it -- that factor does not appear in this expression at all.

### Fixed: plotting crashed when the interactive backend was unavailable

`plt.subplots` raised `_tkinter.TclError: Can't find a usable init.tcl` on hosts without
Tcl/Tk, which turned every `plot()` into a hard crash and showed up in the test suite as
an order-dependent failure. `westata.plotting.make_figure`/`make_axes` now fall back to
the Agg backend, so a figure is still produced (and `savefig` still works); only the
pop-up window is lost. Every plotting entry point in the package benefits.

## [0.7.16] - 2026-12-12

### Fixed: `Tobit` stored sigma in a slot labelled `var(e.y)`, which is sigma squared

**This is a public-API correctness bug, not a precision issue.** Stata's `e(b)` column for
tobit's scale is `var(e.y)` = sigma^2; westata named the slot `var(e.y)` but stored **sigma**
in it, so the value sat one square root away from its own name. MEASURED on StataNow 19.5
(`tobit y x1 x2, ll(0)`, n=500):

| | value | standard error |
|---|---|---|
| Stata `e(b)[var(e.y)]` | 1.1180825 | 0.08586833 |
| westata, before | **1.0573942** | **0.04060374** |
| relative gap | **5.4%** | **53%** |

The mistake propagated through every consumer of that slot, so fixing one place was not
enough:

- `estimators/tobit.py` now writes `sigma**2` there, with the `d(sigma^2)/d(sigma) = 2*sigma`
  delta method on the standard error, so `bse[-1]` is Stata's `se(var(e.y))`;
- `results/summary.py` no longer squares the value a second time (it printed
  `var(e.food~p) 57952127` where Stata prints `7612.629` -- a factor of 7612, and the row is
  back to character-for-character agreement in 78 columns);
- `postestimation/predict.py` square-roots the `var(e.*)` slot explicitly in both places that
  read it, so `e()` / `ystar()` / `pr()` / `stdp` are unaffected by the change in storage
  (verified against live Stata: 2.9e-11 / 8.6e-11 / 3.5e-09 / 2.1e-11);
- the reference values in `tests/test_tobit.py`, `test_limited_constraints.py` and
  `test_intreg_interval_statistics.py` were written as `sigma**2 == Stata's var`, which had
  baked the wrong contract in; they now quote Stata's printed numbers, and
  `test_the_var_e_slot_holds_the_variance_not_sigma` pins the value, `e(var_e)` and
  `e(sigma)` together for all three censoring variants.

A parameter's name is part of its contract: when the label says `var(e.y)`, a Stata port
reads it as a variance, and `e(var_e)` disagreeing with `params` is the tell.

- **`retest` harness: `align()` reported a false `stata-only:` mismatch on a renamed row.** A
  caller who remapped a Stata name onto a label westata does not itself use (renaming
  `var(e.y)` to `/sigma` while westata reports `var(e.y)`) got
  `mismatched=['var(e.y)', 'stata-only:var(e.y)']` on a row whose numbers agreed to 2.4e-12.
  The `missing` check now accepts either spelling, and the pairing loop inverts the remap so a
  westata name can find the Stata row renamed onto it.

### Added

- `retest/fix/limited/REPORT.md`: the review of `limited_quantile.py`. `limited_quantile` goes
  from pass 11 / fail 14 to **pass 19 / fail 5**. The five remaining rows are the ones the
  reference file itself excludes from alignment: `frontier`'s flat `sigma_u` direction,
  `bsqreg`/`sqreg` bootstrap RNG (Stata's KISS stream cannot be reproduced, and its own 500
  reps carry ~3% Monte-Carlo error), and `rreg`'s unpublished iteration constants.

  Three rows that were recorded as failures are **Stata's own stopping point**, established
  with this package's analytic score rather than by assumption: for `tobit ... ll(0)`, `|score|`
  is 2.3e-06 at westata's estimates and **1.7e+03** at Stata's, with identical log likelihoods;
  for `heckman`, `truncreg` and `etregress` the westata likelihood is the **higher** of the
  two. Their tolerances are now stated with that evidence instead of being silently loosened.

---

## [0.7.15] - 2026-12-12

### Fixed: `xtgls, panels(correlated)` now matches Stata -- the last panel gap closes

This was the worst entry in the whole panel set at **3.4e+00**, and it had been written off
as irreducible: the source documented that no generalized inverse of the estimated `Sigma`
could reproduce Stata, because Stata's `b` left a nonzero score under "the" FGLS normal
equations while ours left zero.

**That reasoning was wrong, and the way it was wrong matters.** The score was computed
against `numpy.linalg.pinv`. Stata does not use the Moore-Penrose inverse:
`xtgls.ado:357` is `mat `Ei' = syminv(`E')`, and `syminv()` is an alias of `invsym()` — a
SYMMETRIC SWEEP that keeps the largest remaining pivot and **zeroes whole rows and columns**,
producing a g2-inverse. The nonzero score was therefore the difference between two different
inverses, not evidence about Stata. In other words the refutation proved "pinv != Stata" and
was recorded as "no inverse == Stata".

- **`panel_iv.syminv`** implements the sweep. MEASURED on the 30x6 reference panel:
  `e(Sigma)` agrees with ours to 2.2e-15; Stata's own `syminv(e(Sigma))` keeps pivot rows
  **3, 7, 15, 16, 21, 29** (1-based) and our sweep picks the same six; feeding that inverse
  through the same GLS accumulation reproduces `e(b)` to **4.4e-08**, `e(V)` to **5.4e-07**
  and `e(chi2)` to 1e-15, i.e. every printed digit. `pinv` is 21% away on the slopes.
- **The rule is identified, not fitted**: of the `C(30,6) = 593,775` possible rank-6 pivot
  sets, **exactly one** reproduces Stata's `b`, and it is the one the sweep chooses. A test
  asserts that uniqueness, so a future change to the pivot rule cannot pass by luck.
- The pivot strategy is load-bearing and easy to get wrong: sweeping in natural 1..n order
  instead of by largest Schur-complement diagonal gives 4.9e-01. Same name, different rule,
  different answer.
- `SingularSigmaWarning` still fires (Stata prints its own note and its manual still says
  `T >= m` is needed for valid results), but the wording no longer claims a pseudo-inverse
  or that the result is "not uniquely determined" — both statements were about the old code.

All eight reference panel commands are now inside Stata's own 7-digit printing:

| command | before | after |
|---|---|---|
| `xtgls, panels(correlated)` | **3.39** | **5.5e-07** |
| `xtlogit, re` | 1.93 | 4.7e-07 |
| `xtprobit, re` | 1.98 | 7.1e-07 |
| `xtpoisson, re` | 0.97 | 1.6e-06 |
| `xtpoisson, fe` | 1.4e-05 | 4.8e-07 |
| `xttobit` | 13.2 | 2.3e-05 (Stata's own stopping point) |
| `xtlogit, fe` | 3.4e-06 | 2.0e-07 |
| `xtlogit, pa` | 2.4e-07 | 2.4e-07 |

### Added

- `tests/test_xtgls_rank_deficient_sigma.py`: pins the coefficients, standard errors,
  `e(chi2)`, `e(n_cv)` and `e(df_pear)` against the captured Stata run; asserts `syminv`
  is NOT the pseudo-inverse, that it satisfies `S Sigma S == S` on its range, that a
  positive-definite `Sigma` is still inverted exactly, and that the pivot set is unique.
- `retest/diag_xtgls_sweep.py`: the measurement script (candidate inverses plus the
  exhaustive pivot-set scan).

### Changed

- `options.md` section 19 no longer asks the user to choose A/B/C: the question was
  answered by measurement, not by preference. The reasoning is kept as a resolved record.
- `retest/stata_output/PANEL_IRREPRODUCIBLE.md` is retitled: the command is no longer
  irreproducible. Its §4.2 now documents the correction rather than the wrong conclusion,
  because "why the write-off was wrong" is the reusable part.
- `error.md`: a new entry on checking the BASELINE of a refutation before trusting it —
  a refutation is only as strong as the reference implementation it compares against, and
  "any X fails" is a universal claim that requires an actual enumeration of X.

### Fixed: panel-likelihood standard errors, and the derived rows they never produced

Seven of the eight panel commands in the reference set now agree with a live StataNow 19.5 run to
that run's own 7-significant-digit reporting limit. The measured before/after, on the 30-panel x
6-period balanced panel of `retest/stata_output/panel.md` (`retest/baseline_panel.py`):

| command | max relative diff BEFORE | AFTER |
|---|---|---|
| `xtlogit, pa` | 2.4e-07 | 2.4e-07 |
| `xtlogit, re` | **1.93** | 4.7e-07 |
| `xtprobit, re` | **1.98** | 7.1e-07 |
| `xtpoisson, re` | **0.97** | 1.6e-06 |
| `xtpoisson, fe` | 1.4e-05 | 4.8e-07 |
| `xttobit` | **13.2** | 2.3e-05 (Stata's own stopping point; see below) |
| `xtlogit, fe` | 3.4e-06 | 2.0e-07 |

The four "before" numbers in the hundreds of percent were not estimation error at all: the
COEFFICIENTS were already at 1e-7. They were the derived rows `sigma_u` / `rho` / `alpha`
printing no standard error (see below), which a naive reader -- and this package's own harness
until it was corrected -- reads as the point estimate.

- **The observed-information matrix was differentiated at a fixed step of 1e-5, which is too
  small for a numerically integrated likelihood.** A central difference of an objective with its
  own noise floor trades truncation error (`O(h^2)`) against cancellation (`O(noise/h^2)`), and
  where that balance sits depends on the objective. These likelihoods integrate a random effect
  at EVERY evaluation, so their noise floor is orders of magnitude above an analytic likelihood's.
  MEASURED on `xtlogit, re`, standard error of `/lnsig2u`: Stata `.6832747`, at `h = 1e-3`
  `.68327480`, at `h = 1e-4` `.68327458`, at the old `h = 1e-5` `.68324847` (3.8e-05 away).
  The new `least_squares.calibrated_hessian` walks a candidate ladder from large to small, forms
  each `H_h` and `H_{h/2}`, and stops at the first local minimum of their difference -- i.e. where
  refining stops paying -- then extrapolates that pair. The chosen step is returned and recorded,
  so a future discrepancy can be traced to the derivative instead of guessed at. The step is no
  longer a global constant.

  This also fixes `hess_rich`, which extrapolated unconditionally at `h` and `h/2`: when both
  levels are already in the cancellation regime that AMPLIFIES noise (measured at `h = 1e-4`:
  `.68327329`, worse than the un-extrapolated `.68327458`).

- **`sigma_u`, `rho` and `alpha` now carry Stata's standard errors and confidence intervals.**
  They are delta-method transforms of `/lnsig2u` (resp. `/lnalpha`), not rows of `e(b)`, so their
  standard errors cannot come from `e(V)` -- and were absent from the result object entirely. The
  renderer therefore printed Stata's placeholder bounds `0` and `.` while a comment claimed Stata
  does the same. It does not. MEASURED (30x6 panel): `sigma_u .8354197 se .2854106 CI
  [.4276638, 1.63195]`, `rho .1750156 se .0986547 CI [.0526659, .4473717]`, `alpha .0970235 se
  .0493328 CI [.0358157, .2628334]`; all six now reproduce to the printed digit and are stored as
  `e(<name>_se)` / `e(<name>_ci)`.

  **The interval SCALE is not shared across commands**, so it is reproduced per command rather
  than harmonised. `sigma_u`'s interval is on the LOG scale for the logit/probit and on the
  LINEAR scale for `xttobit`: Stata prints `[.6838629, 1.223213]` for the latter, which `s -/+
  z*se` reproduces and the log transform misses by 3.5% at the lower end. `rho`'s interval is
  `s^2/(s^2+v)` evaluated at sigma_u's endpoints for the logit/probit, and the delta-method band
  on the PROBIT scale for `xttobit` (`.6568746 / .8697442` against `[.6042705, .8891163]` for
  the endpoint route). A boundary fit (variance unpinned, `lnsig2u` ~ -14) reports `nan` bounds,
  which the renderer treats as "no interval" -- Stata prints `.` there too -- rather than
  overflowing or inventing a band.

- **`xttobit` had five separate layout defects**, each invisible to a comparison of `e(b)`:
  - its two variance components were treated as REGRESSORS and sorted before `_cons`
    (`x1, x2, sigma_u, sigma_e, _cons`), whereas Stata prints `x1, x2, _cons, /sigma_u,
    /sigma_e`. `_stata_order`'s auxiliary set now recognises bare `sigma_u`/`sigma_e`; they are
    safe to add because `xtreg` keeps those as `e()` scalars and never puts them in `e(b)`;
  - the displayed names were bare where Stata prints `/sigma_u` and `/sigma_e` (the storage name
    and the display name differ, and the mapping is per-command);
  - the header read `Group variable: .` and had no dependent-variable label, because
    `from_formula` never set `_entity_name`/`_depvar_name` -- the same omission round 239 fixed
    for `xtpoisson`;
  - two consecutive `----+----` rules preceded `rho` (Stata prints one);
  - the closing `LR test of rho=0` was computed against the CONSTANT-ONLY likelihood. Stata's
    iteration log names the comparison: constant-only reaches `-276.32235`, the comparison model
    WITH covariates reaches `-233.25516`, and `2*(-160.49077 + 233.25516) = 145.53` is what it
    prints. The old base gave `231.66` -- a real number from the wrong comparison -- and the line
    also named a parameter (`rho`) that `xttobit` never reports; it now reads
    `LR test of sigma_u=0`.

  `xttobit`'s remaining 2.3e-05 on `_cons` is Stata's, not ours: at Stata's printed point the
  same objective is SMALLER (`-160.4907664596` against our `-160.4907664594`) with a score of
  `[6.6e-05, ..., -6.7e-05]` against `<1e-6` at ours. We are closer to the maximum; its optimiser
  stopped first. The slopes, which are not on that flat direction, are at 1e-07.

- **`xtgls, panels(correlated)` with fewer periods than panels is recorded as NOT reproducible,
  with the reason measured rather than asserted.** `Sigma` is 30x30 of rank 6 there, so it has no
  unique generalized inverse. Enumerating every rank-truncated pseudo-inverse (`k = 1..30`), the
  sweep/`invsym` form, Gauss-Jordan `ginv`, ridge variants and iterated GLS reproduces Stata for
  none of them -- and the reason is structural, not a tolerance: Stata's `b` leaves a score of
  `[-2.25, 3.42, 0.03]` under OUR normal equations (ours is exactly zero), while those equations
  are well conditioned (`cond = 2.8`). A generalized inverse can re-weight equations but cannot
  move a solution off `X'Omega^-X`'s null space, so Stata's number is an artefact of its own
  inverse routine on a rank-deficient matrix -- a regime its manual says yields invalid results.
  `PanelGls`'s docstring and warning now state this and point at `panels(heteroskedastic)`.
  Open decision (A/B/C) in `options.md` section 19.

- **The adaptive Gauss-Hermite tolerance was at the resolution of a double, so it never
  converged.** At `tol = 1e-15` the stop test `|dx| <= 1e-15 * max(1, |x|)` cannot register, and
  the loop ran to its iteration cap on every evaluation. MEASURED on `xttobit` (~1100 objective
  calls per fit): `1e-14` finishes in 2.1 s with results identical to 8 digits, `1e-15` takes
  54.2 s -- a 26x cost for nothing. The default is now `1e-14`.

### Added

- `tests/test_panel_se_reference_rows.py` (19 cases) pins the standard errors and every derived
  row against the captured Stata output by ENDPOINT, not by width, because a wrong interval can
  share the centre and width of the right one. It includes the guard that the old fixed step must
  FAIL on a noisy objective -- asserted together with the calibrated step succeeding, so the test
  cannot silently stop exercising the defect.
- `retest/baseline_panel.py` (the eight-command parity harness, rerun after every change),
  `retest/diag_hessian_step.py`, `retest/diag_gh_tolerance.py`, `retest/diag_tobit_profile.py`,
  `retest/diag_xtgls_ginv.py`, `retest/diag_xtgls_search.py`.
- `retest/stata_output/PANEL_IRREPRODUCIBLE.md`: the one command that still cannot be
  reproduced, with its **data source, the full Stata output verbatim, the full-precision
  `e(b)`/`e(V)`, and the six measured comparisons that rule out "a different generalized
  inverse"**. It ships the dataset as a Stata **`.dta`** (`panel_data.dta`, 180 rows, dta
  114, `id`/`t`/`yb`/`yc` stored as Stata `int` and the rest as 8-byte `double`, with
  variable labels) plus a full-precision CSV and the numpy snippet that produces both.
  Verified: `use panel_data.dta` + `xtgls` recovers Stata's captured `e(b)` to 7.6e-09, and
  `pd.read_stata` round-trips every float column bit-exactly. Row order was measured NOT to
  matter (unsorted / `sort id t` / `sort t id` give a bit-identical `e(b)`). Stata's own RNG
  CANNOT regenerate this dataset -- measured across four seeds in
  `retest/build_panel_in_stata.py`, which is why the reproducer is a data file rather than a
  `.do` that would only look reproducible. The document's §3 is a SINGLE block holding the
  whole session (`use` the `.dta`, `xtset`, `xtgls`) with Stata's output interleaved under
  each prompt, transcribed by `retest/capture_xtgls_session.py` rather than assembled from
  separate captures.
- `error.md`: three general entries -- "parameters right is not standard-errors right", "derived
  rows need their own SE/interval and the interval scale differs per command", and "an auxiliary
  name missing from `_stata_order` misplaces every row while every number stays correct".

- `tests/test_xtlogit_pa_working_correlation.py`: pins the GEE **working correlation** against
  Stata's own `e(R)` matrix rather than against the coefficients. `xtlogit, pa` estimates only
  alpha; the coefficients are a weighted GLM solve *given* alpha, so alpha is the sharper
  check. Cross-checked against the reference implementation in the scratch area
  (`复刻stata/need_to_improve/panel_fixed.py`), which omits the scale divisor `[XT] xtgee`
  (xt.pdf p185) specifies: it lands on `0.12277501` against Stata's `e(R)` = `0.12276843`, a
  5.4e-05 relative error that surfaces as 1.0e-05 in the `_cons` standard error. westata
  divides by the Pearson scale and agrees to `2.5e-08` -- about 2100x closer. The test asserts
  BOTH facts, so the divisor cannot be "simplified" away later.

### Changed

- `retest/baseline_panel.py` now says out loud what its `~` flags mean: the Stata column is
  that run's PRINTED 7 significant digits, so any "relative difference" below ~5e-7 is
  Stata's own rounding, not a residual. MEASURED: `xtpoisson, re` reads 1.6e-06 only because
  `se(lnalpha)` prints as `.508462`; against full-precision `e(V)` the same fit is 8.5e-07
  and its coefficients are 5.3e-08. Reporting a 7-digit reference at more precision than it
  carries would have made every gap look like a defect.

---

## [0.7.14] - 2026-12-12

### Fixed

- **`margins, dydx() expression()` silently ignored the `expression()`.** The chain was parsed
  only inside the predictive-margin branch and forwarded to nothing else, so a marginal effect
  came back as the PLAIN average marginal effect under an `Expression: Pr(foreign), predict()`
  heading -- a wrong number that looked right, not a missing option. MEASURED on StataNow 19.5
  (`logit foreign weight mpg`, auto.dta):

  ```
  margins, dydx(weight)                             -.0004569  .0000571
  margins, dydx(weight) expression(exp(predict()))  -.0007385  .0001033
  ```

  Both columns now match: estimate to 2.7e-09 and standard error to 1.2e-06, the residual being
  Stata's own numerical Jacobian (its SE moves by ~1e-6 as the internal step is swept). The
  estimate and the delta-method gradient are computed in closed form -- `AME = mean_i T'(p_i) *
  p_i(1-p_i) * b_j` with the chain's curvature `T''` in the gradient -- for every known
  response-scale family; the numeric fallback now applies the chain per observation too, so it
  can no longer report an untransformed SE beside a transformed estimate. `_EXPRESSION_SECOND_DERIVATIVES`
  is checked against a finite difference of `T'` for every transform, which caught a SIGN error
  in the `invlogit` entry.

- **`margins, dydx(<factor>)` on a predictor with no analytic family raised `NameError`.** The
  numeric discrete-change path called `_adaptive_steps(...)`, a function that was never defined
  anywhere in the module, so e.g. `margins, dydx(foreign)` after `tobit ..., predict(e)` crashed
  instead of computing. It now uses the same `_parameter_steps` the other numeric route uses.

- **`nlcom`/`testnl` now differentiate the expression symbolically.** The delta-method gradient
  was a central difference with step `1e-6 * max(1, |b_j|)`; that floor is a 150x larger
  RELATIVE perturbation for a coefficient of size ~0.0066 than for one of size ~41, and the
  truncation error grew with it. MEASURED against the analytic delta method (`regress mpg weight
  foreign`, then `nlcom _b[weight]/_b[foreign]`): the numeric gradient left the standard error
  2.0e-06 away (5-6 correct digits), the symbolic one reproduces it exactly (0.0e+00). Against
  live StataNow 19.5 the same entry is now 4.6e-15 on the estimate -- and Stata's OWN SE sits
  2.0e-06 from the analytic value, so the previously recorded 1.34e-05 "difference" was Stata's
  rounding to the second-order term, not a westata error. The numeric fallback is removed rather
  than kept as scaffolding: it was unreachable and carried the defective rule.

  The exact rule table also settles two `**` traps: a constant exponent is decided BEFORE any
  `log(u)` (so `(-2)**3` has derivative 12 instead of raising), and `2**_b[x]` no longer takes
  the logarithm twice (`_apply_function` applies its function to the argument).

### Added

- `margins(...)`: `_design_positions` maps design COLUMNS to parameter SLOTS explicitly. The two
  orders differ (westata puts `Intercept` first in `b` and last in the design), and writing a
  column's partial into `gradient[column]` quietly moved the intercept's term onto `weight`.

- Tests: `tests/test_nlcom_symbolic_gradient.py` (every derivative rule against its closed form,
  including the `**` branches) and `tests/test_margins_expression_chain.py` (the chained AME
  against a complex-step derivative of the statistic, plus the `NameError` path).

- `retest/fix/postest/GRADIENT_AUDIT.md`: an audit of every numerical derivative in the package,
  with each site's step rule, difference format, and whether the perturbed quantity can be orders
  of magnitude below 1. The high-risk remainder is recorded there rather than fixed here:
  `arch`/`parch`/`tarch` (`tseries.py`, absolute step 1e-4 against an `omega` of 1e-6..1e-4),
  the weighted `xtreg, mle` and `xtnbreg, re` Hessians, weighted `heckman`/`etregress` e(V), and
  `teffects ra` (the package's only remaining one-sided difference).

## [0.7.13] - 2026-12-12

### Fixed

- **`permute` reported `(c+1)/(reps+1)`; Stata reports `c/n`.** `permute.ado`'s own footer states the rule:
  "c = #{T <= T(obs)} and p = p_lower = c/n", with no correction on either the sampling or the `enumerate`
  path. MEASURED on StataNow 19.5 (`auto.dta`, seed 20241024, reps 200): Stata prints upper `p .0000` where
  this package printed `.004975` -- a full Monte Carlo step of bias, and the interval was conservative by
  `1/(reps+1)` for every seed. Both tails are now counted (`p_lower`, `p_upper`) and the two-sided value is
  `2*min`, matching Stata's table. The `enumerate` path already used `c/n` and is unchanged.

- **`NearestNeighbourMatching` (ATE) had no `K'` term, so its standard error was 5% low.** Stata's
  Abadie-Imbens variance carries `sum_j xi2_j (K_j^2 - K'_j)` with `K'_j = 1 + sum_i 1/|Omega(i)|^2`; the old
  expression computed `(1 + reuse)^2 * sigma2` and dropped `K'` entirely, over-counting every reused
  observation. MEASURED against StataNow 19.5 (400 rows, seed 7): `nneighbor(1)` moves from `0.11383146` to
  `0.119933097050426` (Stata `0.119933097050426`, rel 1.6e-15) and `nneighbor(3)` from `0.10506617` to
  `0.110054257780582` (rel 2.4e-15). Both ATE cases are now at machine precision.

- **`NearestNeighbourMatching` (ATET) double-counted the treated arm.** Its donor sum added
  `sum sigma2 over the TREATED` on top of the first sum, and ran over the whole sample instead of the control
  arm only. The correct term is `sum_j xi2_j (K_j^2 - K'_j)` over the CONTROLS, one K per observation, and
  `nneighbor(1)` moves from `0.12625372` to `0.135936841786438` (Stata `0.135936841786437`, rel 3.7e-15),
  `nneighbor(3)` from `0.10857867` to `0.115966558517472` (rel 1.7e-15). All four `teffects nnmatch`
  standard errors are now at machine precision.

  The ATET formula was **cross-checked against an independently written implementation**
  (`复刻stata/teffects_nnmatch.py`, which reaches 3.7e-15 on all four cases) after six self-derived variants
  all failed. A useful negative result is recorded in the source: the three readings of `K'` (`K^2 - K`,
  `K^2 - 1`, plain match counts) coincide at `nneighbor(1)` and diverge at `nneighbor(3)`, so validating at
  one setting only would have shipped a formula that is wrong at the other.

### Changed

- **DEPRECATION: `TreatmentEffectsNnmatch` is now a forwarder to `NearestNeighbourMatching` and is
  removed in 0.8.** Two public classes shipped for one Stata command with different constructors and
  different result types. `NearestNeighbourMatching` is now the single implementation, and the old class
  forwards to it, so `estimand` is honoured, `metric` is available and the numbers are Stata's to
  machine precision.

  **BREAKING for callers of the old class**: `fit()` now returns `TreatmentEffectResults`, so `.ate` /
  `.atet` / `.se` become `.estimate` / `.std_err` (`.estimand` tells you which estimand is in
  `.estimate`). A `DeprecationWarning` is raised. `NnmatchResults` and
  `treatment_effects_nnmatch` are unchanged and still importable.

  `TreatmentEffectsNnmatch.from_variables(..., estimand="atet")` used to silently return the ATE: the
  argument reached the signature, was validated nowhere and never reached the constructor, so the SE was
  `0.11993310` where Stata reports `0.13593684`.

- **Three capabilities moved into `NearestNeighbourMatching` before the merge, so consolidating would
  not be a regression.** `caliper()` (drops matches beyond the cap, raises the way Stata reports
  "no matches"), `[fw=]` frequency weights (the sample is expanded and re-matched: plain ATET
  `.63771164` at N 300, `[fw=w]` `.62412572` at N 606, both matching Stata; `[pw=]`/`[aw=]` still
  refused per Stata's r(101)), and the matched-set diagnostics (`min`/`max` after ties), which now live
  in a new `TreatmentEffectResults.matching` field.

### Documentation

- **Three attributions corrected, each with the measurement that refutes the old one.** These were not typos;
  each old claim pointed a future reader at the wrong layer.
  - `treatreg_effects`: the nnmatch SE was recorded as "APPROXIMATE, +2.2%". Inverting Stata's `e(V)` shows
    the conditional variance is `var()` over `{self + 2 same-arm neighbours}` at `ddof=1` -- reproduced to
    `2.0e-16..4.8e-16`, with every alternative tried `7.0e-02..3.4e-01` away. The count does **not** follow
    `nneighbor`, and the module now says why.
  - `resample`: the module claimed replicate-for-replicate agreement is "impossible by construction" because
    "Stata's generator is not numpy's". Stata has used the published MT19937-64 since Stata 14, so the
    bootstrap **is** reproducible (measured at 1.41e-15). `permute` is not -- but for the consumption model,
    not the generator: one `permute` replicate consumes ~35.4 uniforms on a 30-row `nobspermute` sample,
    not the 29 a single Fisher-Yates pass takes.
  - `resample`: the jackknife's sixth-digit gap was blamed on "Stata uses a Sherman-Morrison update". Exact
    rational arithmetic shows the whole gap is Stata's float32 storage of each replicate, and that rounding
    the exact replicates through float32 reproduces Stata to 2.2e-16. The docs now say explicitly **not** to
    copy the float32 rounding, since that would import Stata's rounding error as if it were correctness.


## [0.7.12] - 2026-12-12

### Fixed

- **`GARCH` now estimates on Stata's own variance recursion, not the `arch` package's.** Stata's
  `arch y, arch(1) garch(1)` and the backend write two different recursions for the same model:
  the package starts at `h_1 = omega + sum(alpha + gamma/2) e^2 + omega/(1 - beta)`, while Stata
  starts at `h_1 = omega + (arch + garch) * e(archi)` with `e(archi) = mean(residual^2)` recomputed
  at every parameter vector, and estimates `omega` in logs. Evaluated at Stata's OWN estimates the
  package's recursion gives `ll = -824.3780305032` where Stata reports `-824.3779300106`, so no
  amount of optimiser tuning could close the gap -- it was maximising a different function.

  A constant-mean GARCH(p,o,q) with normal innovations is now fitted on Stata's recursion
  (`_stata_garch_loglik`), with standard errors from analytic BHHH scores on that same recursion.
  Measured against StataNow 19.5 at full precision, on the 600-observation reference series:

  | quantity | before | after |
  |---|---|---|
  | parameters (max rel.) | `1.07e-02` | `1.9e-05` |
  | standard errors (max rel.) | `2.78e-01` | `3.8e-06` |
  | `e(ll)` |  | `3.8e-10` |

  On a 1200-observation series with no volatility dynamics the gaps are `3.3e-07` / `6.5e-04` /
  `5.9e-04`. EGARCH, `t`/GED innovations, a non-constant mean and `tarch` asymmetry keep the
  backend path, and `presample="arch"` restores it explicitly.

  The previous module docstring traced the residual to "Stata's first-observation
  (`e(condobs) = 0`) handling". That attribution was wrong: it compared the package's recursion
  against itself. The contradiction was that `arch_reference.dta` at Stata's own `e(b)` reproduces
  Stata's `e(ll)` to `0.0` with the correct `h_1`, which no residual theory survives.

### Changed

- `e(archi)` on the exact path is recomputed from the reported `mu`, so it satisfies
  `e(archi) == mean((y - mu)^2)` for the estimates actually returned.

### Notes

- On data where the variance parameters are not identified (constant variance), the two estimators
  stop at different arbitrary points and the likelihoods differ by ~1.0 on the fixture in
  `tests/test_arch_failure_signalling.py`. Both points evaluate each other's recursion correctly, so
  this is a stopping point, not a formula difference; the test now records the disagreement instead
  of asserting agreement that the data cannot support.

## [0.7.11] - 2026-12-12

### Fixed

- **`rdrobust` switches to Stata's exponent form when a figure overflows its column.** `rdrobust population
  margin` printed the full fixed-point value `-318527.7516`, wider than the Coef column, which pushed every
  following field out of place. Each figure now falls back the way Stata's `%8.4f` does: a value that does
  not fit prints as a 2-significant-digit exponent (`-3.2e+05`), and CI bounds use `%9.0g` so `962492` stays
  fixed while `-1599547` becomes `-1.6e+06`.

  Alignment was also rebuilt: every field is right-aligned into a window with a fixed END column (Coef 27,
  SE 38, z 47, P>|z| 55, lower 66, upper 79), which is why `-3.2e+05` starts at 21 while `7.4141` starts at
  22. Both ordinary and oversized rows now match Stata line for line.

### Documentation

- The seven `retest/stata_output/*.md` captures now embed each command as a dot-prompt line (`. poisson ...`)
  rather than a `Stata 命令：` header, so the recorded transcript is a literal session.

---

## [0.7.10] - 2026-12-11

### Added

- **`rdrobust` covariate adjustment (`covs`) works end to end.** On `rdrobust vote margin,
  covs(class termshouse termssenate)` the result used to be wrong in three places; all six reported
  quantities are now exact. Missing covariates join the keep mask (`N=1108`, matching Stata, instead of
  the stale `1297` that made the shape check raise), and the variance is no longer skipped on the
  covariate path -- the estimand is `tau_Y - gamma'tau_Z`, so the residuals of `[Y, Z]` are combined.

### Fixed

- **Three defects that only appear when the two sides differ (`bwselect msetwo`).** `rho (h/b)` used the
  shared bandwidth/bias bandwidth, printing the right side's `.618` on both sides; it is now per side
  (`.597` left = `16.170/27.104`, `.618` right = `18.126/29.344`). `BW type` and the interval's upper
  bound were padded to fixed columns; both are now right-aligned to the line end (column 79), so the
  6-character `msetwo` and a 5-character bound like `10.388` line up with Stata.

---

## [0.7.9] - 2026-12-11

### Added

- **`rdrobust` accepts all ten `bwselect` selectors.** It used to accept only `mserd`; Stata answers
  `rc=0` for all ten, and `rdbwselect` already computed them -- the estimator was the only thing refusing.

  Four selectors pick a bandwidth **per side** (`msetwo`, `certwo`, `msecomb2`, `cercomb2`), so `h_l != h_r`
  and `b_l != b_r`. The fits, bias correction and both variances now take each side's own value; the result
  exposes `bandwidth_left/right` and `bias_bandwidth_left/right`, while `bandwidth` keeps reporting the
  wider one.

  Measured on `rdrobust_senate.dta`, `tau`/`se`/`tau_bc`/`se_tau_rb` per selector: `mserd`, `msesum`,
  `msecomb1`, `msecomb2`, `cerrd`, `certwo`, `cersum`, `cercomb1`, `cercomb2` all `1e-13`; `msetwo` `1.1e-08`
  (its reference was captured at printed precision). `msetwo`'s `h 16.170/18.126` and `b 27.104/29.344`
  match Stata exactly. 20 selector tests + 5 `msetwo` tests.

---

## [0.7.8] - 2026-12-11

### Fixed

- **`rdrobust` accepts Stata's kernel abbreviations `tri`/`uni`/`epa`.** Stata answers `rc=0` for all
  three, but westata rejected `tri` while accepting `uni` and `epa` because the weight dispatcher only
  checked the full name. Verified against a live run: `tri` gives the triangular fit, `uni` uniform, `epa`
  epanechnikov. `rdbwselect` was also measured across three kernels x three polynomial orders (pilot
  constants `2.576`/`1.843`/`2.34`): worst relative error `2.4e-12`, so no change was needed there.

- **The printed title is now plural in every mode, and both rules are 80 characters wide.** Measured from a
  live `rdrobust vote margin` with no options: the title is
  `Sharp RD estimates using local polynomial regression.` in EVERY mode -- the plural was wrongly gated on
  `all`/`detail` -- and both rules are 80 characters wide, not 72. The default table now matches Stata's
  output line for line (19 lines), pinned by `tests/test_rdrobust_default_table_lines.py`.

---

## [0.7.7] - 2026-12-11

### Added

- **`rdrobust` implements `kernel(epanechnikov)`.** `kernel(uniform)` used to return plain 0/1 weights with
  no `/h` factor and no `1/2` constant. Both were invisible in `tau` (which divides by the weights) and
  showed only in `e(se_tau_rb)`, where `Q_q` enters as a product: uniform printed `1.8522` where Stata
  prints `1.8521`.

  Weights now follow `rdrobust_kweight()`: `(1-|u|)`, `0.5` and `0.75(1-u^2)`, each divided by `h`.

### Fixed

- **The robust variance moved from the explicit `Q_q` sandwich to the equivalent-weight form.** `Gam =
  (invG_p R_p')W_h` and `Omg = (invG_q R_q')W_b` are combined per observation as `(Gam - BConst*Omg)`
  before squaring against the NN residuals.

  Measured on `rdrobust_senate.dta`, six quantities per kernel: triangular worst `1.1e-13`, uniform
  worst `2.9e-14` (`se_rb` had been off by `7.25e-05`), epanechnikov worst `5.0e-13`.

- **The default printed table is now Stata's single RD Effect row** (ado 1233-1236) with two panels,
  instead of a two-row Method table.

---

## [0.7.6] - 2026-12-10

### Added

- **`rdrobust`'s `all` option prints Stata's three-row table**, and `detail` is implemented. Both are
  covered by `tests/test_rdrobust_all_option.py`.

### Fixed

- **RD reads variable names from a pandas Series.** A Series passed as `outcome`/`running` used to lose its
  name in the printed table; the name now survives through to the result. Covered by
  `tests/test_rd_printed_names.py`.

---

## [0.7.5] - 2026-12-09

### Fixed

- **RD printed tables now reproduce Stata character for character.** Both tables were structurally
  similar but the columns did not line up, and the `Outcome:` line always said `y/x` because the function
  form could not see column names.

  Layout now follows each ado's `_col()` calls directly:
  - `rdplot` (832-859): label `ralign 21`, `|` at 22, Left of c at 24, Right of c at 35, figures at
    24/37, right block at 54, rule = 22 dashes + `+` + 22 dashes.
  - `rdrobust` (1201-1230): label `ralign 18`, `|` at 19, figures at 21/34, right block at 55 with BW
    type, rule = 19 dashes + `+` + 22 dashes.

  `RDPlot`/`RDRobust.from_variables()` now carry the names through to the result, and the function forms
  accept `outcome_name=`/`running_name=`. Five tests compare whole rows literally.

---

## [0.7.4] - 2026-12-09

### Fixed

- **RD's pilot bandwidth used `N^(-1/5)` instead of `M^(-1/5)`.** Stata's default is
  `masspoints(adjust)`, which uses `M` = the number of DISTINCT values of the running variable. Three
  continuous verification datasets had `M == N`, so this was invisible; `rdrobust_senate.dta` has
  `N=1390` vs `M=1352` and exposed it: `h 17.708 -> 17.754397296052`, matching Stata to 14 digits, which
  propagates to `tau` and `se` exactly.

- **`rdplot` now stores and prints the bin-selection diagnostics** (IMSE bins, MV bins, implied scale,
  WIMSE weights: `8/15`, `9/35`, `1.875/3.889` on the senate data), and `rdrobust.__str__` prints Stata's
  two-row Conventional/Robust table. Both tables now reproduce the user's Stata screenshots exactly.

---

## [0.7.3] - 2026-12-08

### Added

- **`VAR.from_formula` accepts a one-sided formula and forwards `time`/`exog`.** The left side used to be
  mandatory and had to repeat the right side (or be a `df`/`y`/`.` placeholder) for zero information:

      ws.VAR.from_formula("~ lny + dlny", frame, lags=2).fit()   # new
      ws.VAR.from_formula("df = ~ lny + dlny", frame, lags=2).fit()  # still works

  `time` (a column name or an aligned array) and `exog`/`exog_names` -- all supported by the constructor
  but unreachable through the documented entry point -- are now forwarded. `subset` applies to the frame
  FIRST, and a full-length `time`/`exog` is sliced to the same rows; a DataFrame `exog` follows the subset
  too (it used to be left full-length and failed with a length mismatch).

### Changed

- **`VAR.fit()` no longer silently ignores `cov_kwds` and `ssc`.** Both stay in the signature -- R2.1 requires
  `fit(cov_type, cov_kwds, ssc, level, ...)` on every estimator so `.fit("HC1")` means the same thing on all
  65 classes -- but a non-default value now raises `UnsupportedError` instead of being accepted and dropped.
  Stata's `var` has no cluster/HAC vce, and `ml` already selects the small-sample convention (`ml=True` ML,
  `ml=False` `dfk`), so there is nothing honest for a second covariance knob to do. The error names the
  supported alternatives (`fit(cov_type="robust")`, `ml=True`/`ml=False`).

  This is the same defect class as the unread `cov_type` fixed in 0.6.19: a declared parameter that the body
  never reads is invisible when you compare against Stata's default output.

### Documentation

- **Nine `ws.VAR(...)` examples in the API prose sources stop throwing the DataFrame's column names away
  and then passing them back via `names=`.** `ws.VAR(base[["y", "x1"]].to_numpy(), lags=1, names=["y", "x1"])`
  is the same model as `ws.VAR(base[["y", "x1"]], lags=1)` -- verified to 0.0 on coefficients and identical
  standard errors. The one example built from a bare `np.column_stack(...)` ndarray keeps `names=`, since an
  ndarray has no columns to inherit from.

  The generated `API.md`/`api_data.json` are NOT regenerated as part of this change: they are already stale
  (they describe 0.6.17 while the source is 0.7.2), and another in-flight change is editing the same prose
  sources. Regenerating now would fold unfinished work into the manual. A single regeneration should follow
  once those edits settle.

---

## [0.7.2] - 2026-12-07

### Fixed

- **`rdbwselect`: `bwrestrict` was not implemented at all — the real cause of the bandwidth gap.**
  Stata clamps every side-specific bandwidth against that side's data range (`rdbwselect.ado` 545/546,
  559/560, 571/572) and every pooled bandwidth against `bw_max = max(range_l, range_r)` (ado 511/512,
  580/587/593/599). `bwrestrict` defaults to **on** (ado 244), so this is part of the default answer. We
  computed the ranges and used them only to size the pilot window, so any optimum past its side's range
  came back too large.

  The tell was the **asymmetry**: on `bw_n1000` the left side was off by 0.11% and the right by 7.33% —
  a missing clamp on one side, not a wrong formula, which would miss symmetrically.

  | selector | before | after |
  | --- | --- | --- |
  | `mserd` h | +1.911% | **+0.0010%** |
  | `mserd` b | +2.07% | **+0.0014%** |
  | `msetwo` right h | +7.33% | **+0.0035%** |
  | `msetwo` right b | +7.78% | **+0.0036%** |

  `bwrestrict=False` is now exposed and demonstrably loosens the bound.

- **`rdbwselect`: `msecomb1`'s bias bandwidth took the wrong source.** `ado` 669 is
  `b_msecomb1 = min((b_mserd, b_msesum))`; we copied `b_mserd`. Measured, Stata returns
  `b_msecomb1 = 0.60720989899935`, which is `b_msesum`, while `b_mserd = 0.60805901905054` — 0.14% off.
  Now takes the minimum on both sides.

- **`rdrbounds`: `wlist()` accepts a list, as Stata's `wlist(numlist)` does.** `window=` was scalar-only,
  so a do-file saying `rdrbounds y x, wlist(0.1 0.2)` could not be ported — the second window was
  unreachable and nothing raised an error. Results are now laid out **gamma-major**, matching Stata's
  `r(lbound)` / `r(ubound)` which are `gammas × windows`. A scalar still works.

- **`rdwinselect`: `order=` added, with Stata's automatic `approximate` linkage.** `rdwinselect.ado` 40 is
  `if `p'>0 local approximate "approximate"`, so asking for a polynomial order automatically selects the
  large-sample p-value; there is no way to ask for `p>0` without it.

### Verified

- **`rdsensitivity`: first numeric comparison of its window option.** The audit had listed
  `cutoff`/`window` as "structurally correct, no Stata comparison". Comparing against a single Stata run
  at `reps(200)` showed differences up to 0.12, which looked like a broken formula. It was the *reference*
  that was noisy: a 200-draw permutation p-value has standard error `sqrt(p(1-p)/200)`, up to 0.035 near
  p=0.5. Averaging eight Stata runs of 500 draws each (4000 draws per cell) and comparing against our
  `reps=5000` run gives a **mean difference of 0.0078 and a maximum of 0.0371** across the 11 × 3 grid, so
  the formula is right and the gap was sampling noise.

- **`rdbwselect`: all ten selectors enumerated and compared.** `mserd`, `msetwo`, `msesum`, `msecomb1`,
  `msecomb2`, `cerrd`, `certwo`, `cersum`, `cercomb1`, `cercomb2`. The names `cctt`, `esrd`, `esum`,
  `esettwo`, `escomb1`, `escomb2` return **rc=7 in Stata** — they do not exist, so there was nothing to
  implement.

### Known remaining gap

- **`rdbwselect` is not yet exact on every dataset.** After the clamp, `bw_n1000` agrees to +0.001%..+0.003%
  but `bw_n4000` is +0.062%..+0.274% and `bw_smooth` −0.556%..+1.109%. The worst case improved from 8.65%
  to 1.11%; it is not zero. Recorded in `error.md` 524 rather than hidden behind a loose tolerance.

- **`rdwinselect`'s window search still does not reproduce Stata.** On `bw_n1000` Stata recommends
  `w = −0.25982254743576`; we return `recommended = None` with ten windows whose p-values are all 0.005.
  Established so far: `Obs_k = obsmin + k·wobs` (confirmed across three `(obsmin, wobs)` combinations), that
  `Obs` is a **step counter** and not a count of observations inside the window (138 fall inside while 20 is
  reported), and that Stata's default run produces only **3** windows and warns that 10 are unreachable. The
  `wmin` formula and the advance rule are still unsolved; `error.md` 519-521 record what was ruled out.

### Added


- **`tau_bc`: the CCT (2014) bias-corrected point estimate, reproduced to 14 digits.**
  `RDRobustResults` gains `tau_bc` (`e(tau_bc)`); `tau` remains `e(tau_cl)`, which is what Stata's main
  table prints as "Point Estimate". Verified against StataNow 19.5 with Stata's own `h` and `b` at three
  polynomial orders and two cutoffs:

      p=0  tau_cl 0.84311554954519   tau_bc 0.78850522757083
      p=1  tau_cl 0.79256793983785   tau_bc 0.79618627185987
      p=2  tau_cl 0.78992231152867   tau_bc 0.79988856219598
      cutoff -0.5  tau_cl -11.03250192532264  tau_bc -11.08466086849260
      cutoff +0.5  tau_cl   0.31439689673452  tau_bc   0.48048276087311

  Two structural details were the whole difficulty, and both are easy to get wrong:
  `rdrobust.ado` 898 indexes `beta_p` with `deriv` -- the DERIVATIVE order, default 0 -- not the
  polynomial order `p`; and 839-847 builds the bias-order design matrix from RAW distances rather than
  bandwidth-scaled ones.

- **`conventional` on `rdmc` and `rdms`.** It selects `b_cl` (`e(tau_cl)`) instead of the default `b_bc`
  (`e(tau_bc)`), per those ado files' lines 534-537. Both quantities are now reproduced, so the flag is a
  real switch rather than a relabelling. On the two-cutoff fixture Stata's `e(b)` is
  `-11.084661  .48048276` by default and `-11.032502  .3143969` with the flag; both reproduce.

- **The default bias bandwidth.** It now comes from the same selector that supplies `h`, instead of being
  recorded as NaN. When `bandwidth` is passed explicitly no selector runs, so `tau_bc` stays `None` and
  `rdmc` says so with both remedies named.

- **Per-cutoff bandwidths (`hvar`/`bvar`).** `rdmc(..., bandwidth=[h1, h2], bias_bandwidth=[b1, b2])`
  accepts one value per cutoff, with Stata's own length check (`rdmcplot.ado` 76-79, `exit 125`).
  Fed the measured bandwidths it reproduces Stata's `e(b)` row to every printed digit.
  `rdms` gains the scalar form (`Hvar`/`Bvar` on `rdms.ado` line 12).

- **`vce(nn k)`: Stata's DEFAULT variance estimator, exact at k=1..6.** The package used to refuse it, on
  the note that its implementation lives in the compiled `lrdrobust.mlib`. That is true and was treated as
  a dead end when it is not one: the library's symbol names are plain text, Mata functions can be invoked
  directly, and `rdrobust_res` returns an n x 2 matrix whose first column carries antisymmetric pairs --
  the fingerprint of a pairwise quantity rather than a residual. The construction is

      sigma2_i = k/(k+1) * (y_i - mean of its k nearest neighbours)^2

  with neighbours drawn from EVERY observation on the same side of the cutoff, not just those inside the
  bandwidth. Measured against StataNow 19.5 at h=0.25826680128621, b=0.39105731477097, p=1, all six k to 14
  digits: `0.09417494245789 / 0.09879215903689 / 0.09961424382821 / 0.10053255043148 / 0.09974291585063 /
  0.10058850439196`.

  The default `vce` therefore becomes `nn 3`, which is Stata's own. The 6.2% "default standard error does
  not match Stata" gap this project had recorded disappears: it was never a formula error, only a different
  estimator. `hc0`-`hc3` remain available and remain exact.

- **`dropmissing` on `rdrandinf` and `rdwinselect`.** The audit said the `rdrandinf` ado "never reads it".
  It does -- line 225/229 forwards it to `rdwinselect`, where (ado 50-61) it selects which of two sentences
  to print. Measured with 40 of 500 covariate values missing: the recommended window, the p-value and every
  `r()` value are identical with and without the option. Both commands now accept it and emit Stata's
  message.

### Fixed

- **A documentation bug that outlived a code bug: `error.md` carried a `tau_bc` value that was never
  measured.** It said Stata's `e(tau_bc)` was `0.74727632311481`; reading it back gives
  `0.79618627185987`. Three bias derivations and a 32-point structural grid were chasing a target that
  does not exist, while the implementation had been producing the correct number. Every external number
  written into the docs now carries the command that produced it.

- **A dead refusal block in `rdmc`.** It listed twenty `*_variable` names that were never parameters of the
  function, so it could never fire: code that read as a considered decision while enforcing nothing.
  Replaced with the one column that is both useful and unambiguous, plus a real length check.

- **A stale comment claiming the bias bandwidth was reporting-only.** The measurement behind it ("passing
  `b` changes neither `tau` nor `se`") was true of the code at the time -- the correction did not exist, so
  nothing could read `b` -- and had been written up as a property of the method. Those two must be worded
  differently; only the second is a finding.

### Changed

- Ten tests updated. Each had encoded "not implemented", and two `rdmc` parity tests had pinned `tau_cl`
  while asserting the default, which is now `tau_bc`.

---

## [0.7.1] - 2026-12-06

### Fixed

- **`rddensity` / `rdbwdensity` were being compared against a number that was never their output.**
  The previous release reported `h = 0.9992244244` as "digit-exact". That value is `max|x|` on the
  fixture -- the `regularize` upper clamp binding, not a bandwidth. Three defaults were also wrong:
  `fitselect` is `unrestricted` (not `restricted`), `vce` is `jackknife` (only `plugin` existed), and
  `bwselect` is `comb` (not implemented at all). And the default order is `p = 2` (ado line 12), not 1,
  so the "default path" being verified was in fact `p(1)` -- an explicit override.

  Against the real defaults, `rddensity x, c(0)`:

      h_l = 0.37603346926338    ours 0.37603346926518    gap 1.8e-12
      h_r = 0.32105028320815    ours 0.32105028320913    gap 1.0e-12
      f_l = 0.67374855802635    ours 0.67374855802548    gap 8.7e-13
      f_r = 0.59680215221300    ours 0.59680215221351    gap 5.1e-13

  The `p(1)` override is exact as well (`h_l 0.451473383580`, `h_r 0.515764394365`), as are
  `noregularize` (`h_l 0.437438032712`) and the internal `BW_b`/`BW_c` (`2.19727007036684` /
  `1.36623849868571`, read via `st_numscalar`).

- **`rdrobust`'s `q` default is `0`, a sentinel meaning `p+1`.** It was hard-coded to 2, which is right
  only when `p=1`. At `p=3` Stata uses `q=4` and this package used `q=2`. `rdbwselect` already had the
  sentinel, so the two entry points disagreed with each other.

- **The rename contract recorded `rdrobust -> rd_robust` backwards.** One reversed entry produced three
  unrelated-looking symptoms: a permanently-pending migration, both directions present in
  `_compat.RENAMED` (so a name was simultaneously old and new), and `ws.rdrobust` being the undocumented
  alias. `rdrobust` is now canonical per R1.2, with `rd_robust` as the alias.

- **`westata.rdrobust` was in `__all__` but not defined**, so `from westata import *` raised
  AttributeError while `import westata` worked. The API checker caught it (R5.1).

- **`RdRobustResults` renamed to `RDRobustResults`** (R1.3: the module already had `RDRobust`,
  `RDFuzzy`, `RDBWSelectResults`). Old spellings remain as aliases.

### Added

- **`rddensity` options:** `vce`, `bwselect`, `masspoints`, `regularize`, `nlocalmin`, `nuniquemin`
  -- six of the ado's options were missing entirely.
- **`rdbwselect`:** `covs_drop`, `precision`. **`rdrobust`:** `covs_drop`.
- **`rdplot`:** `covs`, `covs_eval`, `covs_drop`, `weights`.
- **`rdrandinf`:** `approximate` (switches the reported p-value from the permutation distribution to the
  large-sample one -- verified 0.420000 -> 0.511252 on a no-jump sample), and `covariates`, which feeds
  the WINDOW SELECTION rather than the statistic (ado lines 158-228), so with an explicit window Stata
  warns and ignores it.
- **`rdsensitivity`:** `statistic`, `ci_alpha`. Note Stata names the ALPHA (0.05) while this package
  names the LEVEL (0.95); `ci_alpha=0.10` gives `ci_level=0.9`.

### Changed

- Options that cannot be honoured now **refuse with `NotImplementedError`** naming what is missing,
  instead of being accepted and silently ignored. Sixteen options had been added by reading the ados'
  `syntax` lists and pasting parameter names into signatures; measured afterwards, all sixteen changed
  nothing. Every option is now implemented (with a test asserting what changed), refused, or not offered.
  Refusals name their replacement where one exists (`nwindows` points at `windows=`; `dropmissing`
  explains that this package always drops non-finite rows, so two names would mean one behaviour).

### Note

- PyPI push is deferred by the user's earlier decision; the version and changelog are prepared so the
  release can be published without further edits.
- Option-audit tables now exist for all twelve RD commands (docs/OPTION_COVERAGE_AUDIT.md 8.13-8.27).
  Previously only `rdrobust` had one -- and every default-value error found this round was in a command
  with no table.

---

## [0.6.33] - 2026-12-06

### Fixed

- **`tebalance box` draws 1.5-IQR whiskers with the outside values as individual points.** 0.6.32 ran the
  whiskers all the way to the data's extremes on the reading that figure 15.7's long whisker was the data
  maximum. That was wrong: the figure stops the whisker at the fence and marks everything beyond as points,
  and the dense vertical band in the raw control column is those points, not a whisker.

  MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), raw control propensity score:

      q1 0.000013   q3 0.001847   IQR 0.001834   ->  upper fence 0.004599
      max 0.488390
      outside the fence: 2430 of 15992 (15.2%), spanning 0.004599 .. 0.488390

  Those 2430 points are the band; the whisker top is `0.004598`. The treated column looks unaffected either
  way because its fence (`0.9419`) already exceeds its maximum (`0.4874`), so both rules put the whisker at
  the maximum there -- which is why only the control column exposed the difference.

### Note

`tebalance box` has now been corrected four times in a row, each time at a different level: shared scale
(0.6.28), per-panel weights (0.6.31), and whisker rule (0.6.32, then corrected here). The CHANGELOG keeps
all four so the sequence is auditable.

`check_naming` 0 findings; `check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.32] - 2026-12-06

### Fixed

- **`tebalance box` whiskers reach the data's extremes, so the Raw control box is no longer squashed.**
  The Raw control collapsed onto the axis because the whiskers were clamped at a 1.5-IQR fence.

  MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), raw control propensity score:

      q1 0.000013   q3 0.001847   IQR 0.001834   ->  1.5-IQR fence 0.004599
      max 0.488390

  The entire box and whisker therefore occupied `0 .. 0.0046` on a `0 .. 0.49` axis -- a line at the
  bottom. Reference figure 15.7 runs that whisker to about `0.49`, i.e. to the data's extreme; Stata's
  `tebalance box` does not fence. The treated arm hid the problem because its fence (`0.9419`) already
  exceeded its maximum (`0.4874`), so the two rules agreed there.

  Whiskers now use the weighted minimum and maximum. Rendered: the Raw control keeps its thin box at zero
  but its upper whisker reaches `0.4884`, matching the reference figure's long whisker.

### Note

`check_naming` 0 findings; `check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.31] - 2026-12-06

### Fixed

- **`tebalance box` weights PER PANEL: Raw stays unweighted, only the Matched control is weighted.**

  This is the third attempt at the Matched box, and the earlier two are worth recording because each failed
  for a different reason:

  1. **0.6.28 and before** drew the plain donor sample in both panels -- Matched showed the *unweighted*
     controls (median `.1239`) where Stata's figure 15.7 puts a weighted median near `.26`.
  2. **0.6.29** built the Matched control from weighted quantiles but computed ONE `plot_weights` vector and
     passed it to BOTH panels. The Raw control box was then drawn with the reuse weights -- weights that
     exist only *because* of the matching -- so Raw looked already balanced and the figure stopped showing
     what it is for. That version was withdrawn in 0.6.30.

  MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), control propensity-score medians:

      weight 1 (true raw)      0.000142
      reuse weights (the bug)  0.256467
      treated                  0.256474

  With that bug the Raw and Matched panels were indistinguishable. Each panel now gets its own vector:

      Raw     : control weight 1,                    treated weight 1
      Matched : control weight = match_weights,      treated weight 1

  Rendered and checked: Raw control median `.000142` against treated `.256474` -- a gap of `.256`, visibly
  unbalanced, which is what the panel is for.

### Note

511 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.30] - 2026-12-06

### Reverted

- **The weighted box in `tebalance box` is withdrawn.** 0.6.29 built the Matched panel's control box from
  the WEIGHTED quantiles of the propensity-score distribution, on the strength of a measurement against
  Stata's figure 15.7 (weighted median `.2565` versus unweighted donors' `.1239`). That change has been
  reverted deliberately, and `tebalance box` draws the plain donor sample again.

  **The reason was not recorded in the revert commit, which carries only "This reverts commit 349ad1f9".**
  This entry exists so the withdrawal is visible in the release history rather than silently reversed; the
  measured motivation above is preserved for whoever revisits it, along with the finding that reproducing
  Stata by REPLICATING controls by rounded weight does not work (the reuse weights reach 3221, so rounding
  loses most of the mass).

  The revert also removes `tests/test_tebalance_weighted_box.py` and the treated-side weight-1 default.
  psmatch/teffects/teoverlap/tebalance tests go from 510 to 505.

### Note

The one-panel-scale fix from 0.6.28 stands. `check_naming` 0 findings; `check_api_conventions` 41 findings,
41 allowed, 0 to fix.

---

## [0.6.29] - 2026-12-06

### Fixed

- **The Matched box in `tebalance box` is a WEIGHTED box.** A side-by-side against Stata's figure 15.7
  showed westata's Matched control box flat near zero where Stata puts it at about `.13 .. .45` with a
  median near `.26`.

  MEASURED on nsw_dw treated + cps_controls (`atet nn(4)`), matched control propensity score:

      unweighted donors         median 0.1239  q25 0.0136  q75 0.2669
      replicated by weight      median 0.4500  q25 0.2572  q75 0.4721
      weighted quantile         median 0.2565  q25 0.1291  q75 0.4568   <- Stata's figure

  westata had been drawing the plain donor sample. Replicating by rounded weight does not work either:
  the reuse weights reach 3221, so rounding them down loses most of the mass. Stata uses the quantiles of
  the WEIGHTED distribution, so the box is now built by walking the cumulative weight to q1/q2/q3 with
  whiskers at the weighted 1.5-IQR fences.

- **The treated box had collapsed to zero.** `match_weights` is control-only by contract, so the treated
  side fell through to an all-zero weight vector until it was defaulted to weight 1.

### Note

510 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.28] - 2026-12-06

### Fixed

- **The balance plots share one scale across both panels, so the Matched control box is visible.** The
  Matched panel appeared to have no control group. The data was there -- 415 controls carry positive
  weight, mean `.1695` -- but each panel called `boxplot` and let matplotlib autoscale it independently.
  The Matched control subset sits against zero while the Raw control spans the full range, so its box
  collapsed to an invisible line and the two panels ended up with DIFFERENT tick sets. Stata's figures
  15.7 and 15.8 share one scale across both panels.

  Both functions now compute a pooled range from all four series and apply it to both panels:

      box     : identical y-limits (-0.0244 .. 0.5128) and identical y-ticks on both panels
      density : identical x-limits (0 .. 0.4884) and identical y-limits (0 .. 59.6)

### Tests

Four tests pin it: both panels hold a control series, the box panels share one y scale and one tick list,
the density panels share both scales, and the matched control's mean lies inside the drawn range.
505 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.27] - 2026-12-06

### Fixed

- **`tebalance box` and `tebalance density` now draw what Stata draws.** The reference screenshots
  (Stata figures 15.7 and 15.8) settle three things the old code had wrong:

  * **`tebalance box` with NO varlist plots the PROPENSITY SCORE** -- the caption says so outright -- not
    the first covariate. The old code took `covariates[:, 0]` when no variable was named.
  * **The layout is TWO panels side by side**, headed "Raw" and "Matched", each holding a control box and
    a treated box; y label "Propensity score", suptitle "Balance plot".
  * **`tebalance density` uses the same two panels** sharing one y axis, x label "Propensity Score".

  Both functions expose that layout as data: with `plot=False` they return
  `{"label": ..., "panels": {"Raw": (control, treated), "Matched": (control, treated)}}`.

### Added

- **`PsmatchResults.plot()`**, matching the convention the package already uses for `FcastResults`,
  `IrfStore`, `Correlogram` and `VarStable`:

      res.plot(what="overlap")                     # teoverlap
      res.plot(what="balance", kind="box")         # tebalance box

### Note

501 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.26] - 2026-12-06

### Added

- **`tebalance_summarize`, `tebalance_box` and `tebalance_density` accept the fitted result alone.**
  Calling them used to require rebuilding Stata's matching weights by hand:

      ids = np.asarray(result.matched_ids)
      weights = np.zeros(len(df)); weights[treated] = 1.0
      for i in treated:
          picked = [v - 1 for v in ids[i] if v > 0]
          for j in picked:
              weights[j] += 1.0 / len(picked)
      ws.tebalance_summarize(d, x, match_weights=weights, names=cov)

  `from_variables` already receives the frame and the column names, so the estimate now keeps them
  (`covariates`, `covariate_names`) and the postestimation calls need nothing else:

      res = ws.TreatmentEffectsPsmatch.from_variables(
          outcome="re78", treatment="treat", data=df, covariates=cov,
          estimand="atet", nneighbor=4, generate="match",
      ).fit()

      ws.tebalance_summarize(res)
      ws.tebalance_box(res)

### Fixed

- **The `tebalance` module docstring was stale and its `age` note was wrong.** It claimed 7 of 8 matched
  values reproduced, reported age's matched standardized difference as `-.0030807`, and speculated that
  "Stata must be distributing the tie weights slightly differently for this integer-valued covariate".
  All three were wrong. Checked against the live Stata table for `atet nn(4)` and the reference script's
  weights:

      w[treated]            = 1
      w[matched control j] += 1 / |Omega_m(i)|
      weighted variance     = sum(w (x - mean)^2) / (sum(w) - 1)

### Note

499 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.25] - 2026-12-06

### Fixed

- **`teoverlap` draws `P(treat = 1)` itself, not its complement.** A side-by-side against Stata made the
  error visible: westata drew the mass between 0.51 and 1.00 while Stata drew it at 0 with an x-axis of
  roughly -2..0.6. The score on that sample (nsw_dw treated + cps_controls) spans `3.8e-06 .. 0.488`, so
  Stata plots the propensity score directly.

  An earlier commit applied `1 - p` on the strength of a small-sample measurement where both arms straddled
  0.5 -- there the two orientations look alike, so the reading was wrong, and only a sample with tiny
  scores exposes it. The flip is gone.

- **`teoverlap` draws a kernel density, not a histogram.** Stata uses `kdensity`. A histogram collapses
  16,000 observations spanning `5e-06 .. 0.49` into a single bar, which is not what the reference shows.
  It now draws a gaussian kernel density with Scott's bandwidth (Silverman's rule, Stata's default),
  falling back to a spike for a degenerate arm.

  On that sample the two now agree on shape and x-range -- a sharp peak at 0 decaying across 0..0.5, with
  the control curve the higher of the two near the origin. The y-axis magnitudes still differ because
  Stata's `kdensity` scaling depends on its bandwidth; the shape and x-range, which is what the plot is
  read for, match.

### Note

488 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.24] - 2026-12-05

### Fixed

- **The tie tolerance is now proportional to the threshold, not a fixed `1e-9`.** On the large-sample
  workflow (nsw_dw treated + cps_controls, 16,177 rows, `caliper(0.0135)` flagging 179, refit on the
  15,998 survivors) westata gave ATET `1485.241` against Stata's `1488.198` -- a 0.2% gap.

  Root cause: the tie comparison used an absolute slack,

      selected = donors[distance <= threshold + tie_tolerance]      # 1e-9 always

  On that sample the scores run down to `5.1e-06`, and one treated unit's 4th and 5th nearest controls sit
  `5.5e-10` apart. They are distinct values, but an absolute `1e-9` merged them, giving 5 matches where
  Stata takes 4 -- and that single row moved the ATET by `2.96`. All fifteen tie comparisons now share
  `_tie_slack(threshold, tolerance) = tolerance * |threshold|`.

### Changed

- **`print(res)` shows Stata's caliper sentence, and nothing raises and nothing warns.** The notice belongs
  to the rendered report:

      34 observations have fewer than 4 propensity-score matches within caliper 0.0135;
      they are flagged in result.osample  r(459)

- **When the sample is short, that sentence IS the report.** The estimate rests on a sample Stata refuses
  to report, so printing the numbers beside the warning invites using a figure the tool itself has
  flagged. The fields stay on the object for a caller who wants them deliberately -- `res.atet` is
  `2412.88412` and `res.osample` carries the 34 flags -- and the subset workflow is unchanged: masking
  with the marker and refitting gives `atet 1697.0699928748`, `se 767.9970785940`, N 411, which is
  Stata's `if outside == 0`.

### Note

488 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.23] - 2026-12-05

### Added

- **`teoverlap`, `tebalance box` and `tebalance density`** -- the last three `teffects` postestimation
  graphics, exposed as `ws.teoverlap`, `ws.tebalance_box`, `ws.tebalance_density`.

  Stata's data behind them was measured on nsw_dw (`atet nn(4) gen(m)`). `teoverlap, ptlevel(1)` plots the
  propensity score by arm:

      treat=0  N 260  mean .599896651  sd .093348425  min .356719196  p50 .623668879
      treat=1  N 185  mean .562307400  sd .095522018  min .324438989  p50 .590348244

  `ptlevel()` names a TREATMENT LEVEL, not a percentile: `ptlevel(1)` runs, `ptlevel(0.5)` exits `r(198)`.
  `tebalance box`/`density` announce "refitting the model using the generate() option" and draw a
  covariate's spread before and after matching; `... box education` narrows to one covariate.

### Fixed

- **An orientation trap in `teoverlap`.** `predict p, ps tlevel(1)` gives `P(treat = 1)` (mean `.415730341`,
  the plain logit) while plain `predict p, ps` gives `P(treat = 0)` (mean `.584269659`). `teoverlap` draws
  the DEFAULT series, so it must use `1 - propensity_score`. Using the estimator's field directly produced
  arm means `.4001033` / `.4376926` instead of Stata's `.5998967` / `.5623074`.

### Changed

- **A caliper shortfall now WARNS with Stata's sentence instead of raising**, per the user's requirement
  that the console show Stata's message while the code does not fail, so the marker stays reachable from
  the result:

      34 observations have fewer than 4 propensity-score matches within caliper 0.0135;
      they are flagged in result.osample  r(459)

  The count, the `nn`, the caliper and the `r(459)` tag are Stata's own; only the final clause differs,
  because Stata points at an `osample()` variable that westata never creates -- following that instruction
  literally would fail. The estimate is returned with `result.osample` carrying the 34 flags.

  `osample=` remains absent from every entry point: it had been removed deliberately (the marker is a
  result field; an argument that only suppresses an error is the R2.6 defect), and re-adding it as an
  opt-out would have been a regression.

### Note

485 psmatch/teffects/teoverlap/tebalance/parity tests pass; `check_naming` 0 findings;
`check_api_conventions` 41 findings, 41 allowed, 0 to fix.

---

## [0.6.22] - 2026-12-05

### Fixed

- **A caliper shortfall now refuses like Stata (`r(459)`).** `teffects psmatch (y) (t, ...), atet nn(4)
  caliper(0.0135) osample(outside)` exits `r(459)` in StataNow 19.5, while westata returned
  `atet 2412.884120` with `matches_min = 1` -- it silently matched with FEWER than `nn` neighbours, a
  wrong answer where Stata gives none.

  Stata's rule was measured before implementing: 34 observations fall short (10 treated and 24 controls,
  so BOTH arms are checked even under `atet`); the marker variable is written BEFORE the error so a caller
  can still see the 34; and `osample()` only NAMES them -- `pstolerance(0)`, a wider caliper and `nn(1)`
  all still fail, and only a run without a caliper succeeds.

### Added

- **`ws.psmatch_osample(...)`** returns the out-of-sample marker directly. Before this the only route was

      try:
          ws.teffects_psmatch(..., caliper=..., osample="outside")
      except Exception as exc:
          outside = exc.out_of_sample

  which is backwards: in Stata the marker is a product of the first step, not a side effect of an error.

- **The `if`-conditional rerun is locked.** After the `r(459)`, Stata's
  `atet nn(4) if outside == 0` gives `atet 1697.0699928748`, `se 767.9970785940` on 411 rows.
  Measured that this is exactly "drop those rows and re-estimate" -- dropping them by hand reproduces the
  numbers, so the propensity model is refit on the 411-row subsample rather than weighted. Both steps are
  reproduced through the marker.

### Changed

- **`osample=` is a RESULT field, not a parameter, on all three entry points.** Keeping it as an accepted
  and ignored keyword would have been the silent no-op parameter R2.6 forbids; the class previously also
  differed from the function on it. `tests/test_psmatch_osample_signature.py` pins that no entry point
  carries the parameter and that all three return the marker.

### Note

463 psmatch/teffects tests pass; `check_naming` 0 findings; `check_api_conventions` 41 findings, 41
allowed, 0 to fix.

---

## [0.6.21] - 2026-12-05

### Added

- **`teffects psmatch` now exposes the propensity score**, Stata's `predict newvar, ps tlevel(#)`.
  `PsmatchResults` carries `propensity_score` and a `predict(what, tlevel=)` method.

  Semantics were measured before implementing: `predict pscore, ps tlevel(1)` reports mean `.4157303`,
  sd `.0959605`, min `.1948272` on nsw_dw, which is exactly the fitted logit's `P(treat = 1)`. So
  `tlevel(#)` selects the probability of level `#`, and only the treated level is meaningful here.
  Reproduced as `.4157303371` / `.0959604571` / `.1948271579`.

  `predict` accepts only `ps`/`pscore`/`propensity` and only `tlevel=1`; anything else raises rather than
  returning a mislabelled series.

### Fixed

- **The `statistic` property had become a bound method.** The new method's first parameter was named
  `statistic`, shadowing the existing `statistic` `@property`; an earlier insertion also consumed that
  decorator. Renamed to `what`, and the property is restored.

### Note

- The `from_variables` parity work that closed the last of the ten unreachable `psmatch` parameters
  (`generate`, `vce`, `level`, `noci`, `nopvalues`, `pstolerance`, `control`, `tlevel`, `variance`,
  `hetprobit_covariates`) went out in 0.6.20. 449 psmatch/teffects tests pass and both checkers are clean.

---

## [0.6.20] - 2026-12-05

### Fixed

- **`teffects nnmatch` reports `caliper = inf` when no caliper was given.** It was `nan`, which reads as
  "unknown" and invites a caller to treat a documented no-limit as a missing value -- it was the last
  non-finite field in the result after 0.6.19 filled the standard error, the z statistic, the p-value and
  the interval. Stata's `caliper()` caps the match distance and its absence means no cap, so `inf` states
  the fact directly. An explicitly supplied caliper is echoed unchanged.

- **`TreatmentEffectsPsmatch.from_variables` accepted only 12 of the constructor's 22 parameters**, so
  `generate`, `vce`, `level`, `noci`, `nopvalues`, `pstolerance`, `control`, `tlevel`, `variance` and
  `hetprobit_covariates` were unreachable through the entry point R3.2 designates for variable-list
  commands -- the `atet nn(4) gen(match)` command could not be expressed with `from_variables` even though
  the constructor accepted it. All ten are now in the signature and forwarded. Verified end to end against
  StataNow 19.5 on nsw_dw: `atet 2330.1077394606`, `se 680.0514690127`, matched ids identical to the
  constructor, and the first matched row `208 272 395 209` the same as Stata's.

### Tests

`tests/test_nnmatch_ai_variance.py` gains a case for the `inf` caliper, and
`tests/test_psmatch_from_variables_parity.py` pins the two signature comparisons (against the constructor
and against the function, with the R3.2 `response` -> `outcome` rename recorded), the `gen(match)`
reproduction, and per-option forwarding.

---

## [0.6.19] - 2026-12-05

### Fixed

- **`teffects nnmatch` reported `nan` for its standard error.** `_teffects_nnmatch_impl` built
  `NnmatchResults` without passing `se`, so the field kept its dataclass default. The point estimates were
  already exact and the match counts already right (`min 1`, `max 10`), which made the gap easy to miss.
  Both branches are now implemented from the measured formulas:

      atet   ATET 2070.842  se 707.2279        ate   ATE 1644.044  se 682.0876
      (nsw_dw, `teffects nnmatch (re78 age education) (treat), <estimand> nneighbor(1)`)

  i.e. `6.7e-08` and `3.4e-08` relative.

  **The ATE and ATET branches differ in exactly one place, and reusing one for the other costs 32%.** The
  ATE counts each observation as its own donor at weight 1, so `K_j = 1 + sum_i 1{j in Omega(i)}/|Omega(i)|`
  summed over BOTH arms, while the ATET has no self term and sums only over the treated. The first attempt
  reused the ATET accumulation: `max|K_all - (1 + K_treated_only)|` was `8.0` and the variance came out
  `462.8878` against Stata's `682.0876`.

  `xi^2` uses THREE same-arm neighbours independently of `nneighbor` -- the same point-estimate/variance
  separation that 0.6.17 established for `psmatch`.

- **`z`, `P>|z|` and the confidence interval were `nan` even after `se` was filled.** A scan over ten
  fixtures and option combinations found all four fields non-finite in nine of them: `se` was passed to the
  result but nothing derived from it was. They are now computed with the normal quantile Stata reports, and
  reproduce its printed figures exactly:

      atet  z 2.93  P>|z| 0.003  [684.7012, 3456.983]
      ate   z 2.41  P>|z| 0.016  [307.1768, 2980.911]

  A re-scan of nine cases across seven fields now finds zero non-finite values; the only `nan` left is
  `caliper` when no caliper was given, which is an echo of the input and matches Stata's "no limit".

- **`psmatch`'s rendered table** now carries Stata's four-decimal standard error (`714.7758`, not `714.8`),
  following the column-precision work in 0.6.17.

### Tests

Thirteen tests in `tests/test_nnmatch_ai_variance.py`: both estimand baselines, the fact that the two
estimands report different numbers (a `chosen` that ignored `estimand` would have made them equal, as
`psmatch` once did), the `xi^2` count, every inference field finite across `ate`/`atet` × `nn(1..3)`, the
z/p/interval figures against Stata, and the interval's midpoint. 63 nnmatch tests pass.

---

## [0.6.18] - 2026-12-05

### Documentation

- **The API reference is regenerated from the live signatures.** `docs/api_source/api_data.json` was stale:
  it recorded `psm_adjustment: bool = False` and omitted `nn_variance`, `level`, `noci`/`nopvalues`,
  `tmodel` and `vce`. `API.md` and `API.zh-CN.md` now carry the real defaults (`psm_adjustment = True`,
  `nn_variance = 2`); prose coverage is 357/357.

- **`psm_adjustment` is documented in both guides** -- it is a public parameter whose default decides
  whether a caller gets the branch `teffects psmatch` prints or Stata's undocumented `nocorrection`, and it
  appeared on no user-facing page before.

- **The deviation table's psmatch row said `2.8e-02`** and described the gap as needing a `0.9109` scale on
  the `xi^2` term. Re-measured after 0.6.17 across five fixtures (the 16,177-row cps frame at default,
  `nn(2)`, `nn(3)` and `vce(robust, nn(3))`, plus `nsw_dw`), the worst relative deviation is `1.3e-12` on
  the estimate and `7.6e-07` on the standard error. `README.md` and `README.zh-CN.md` report that, and the
  `nn_variance` row now gives a Stata-comparable figure (`677.9562` against Stata's `677.9564`) rather than
  the synthetic `.1046302`.

---

## [0.6.17] - 2026-12-05

### Fixed

- **`teffects psmatch`'s `nn(#)` and `vce(robust, nn(#))` standard errors are now exact.** On `nsw_dw`
  treated + `cps_controls` (n = 16177) against StataNow 19.5:

      command              estimate                 standard error
      nn(1)                1793.9658  (1793.9658)   751.8993   (751.8995)
      nn(2)                1855.6597  (1855.6597)   677.9562   (677.9564)
      nn(3)                1713.2319  (1713.2319)   680.3569   (680.3571)
      vce(robust, nn(3))   1793.9658  (1793.9658)   743.5844   (743.5839)

  i.e. 2e-5% to 8e-5% relative, down from 10.9%, 6.8% and 2.3%. Three independent defects:

  1. **The point-estimate and variance match counts were not separated.** Stata's `nn(#)` sets `m` for the
     estimate, `K_m`/`K'_m` and the gradient, while `vce(robust, nn(#))` sets `h` for `xi^2`, the
     within-arm sets and the correction vectors. The package hard-coded `L = 2` for the latter and hard-coded
     one neighbour plus self for `Psi`, so every `nn(#) > 1` still built `Omega_h` from `nn(1)`'s sets.
     `Omega_m` inside the correction also used `gap.min()` regardless of `nneighbor`.

  2. **The information matrix was a different estimator.** The logit branch inverted the information of the
     STANDARDISED design while the reference uses the fitted model's `cov_params()` in the raw basis. Their
     diagonals differ by factors of 122 (age), 8 (education) and 9.2e7 (re74), and the two bases do not
     cancel -- for a random vector, `g_raw' V_raw g_raw` = 142719.9 against `g_std' V_std g_std` = 1.7e13.
     The comment claiming invariance was wrong. `cov_params()` is numerically sound here: mapping the
     standardised inverse back reproduces its diagonal to 12 digits.

  3. **`target_mean` was the `nn(1)` ATET.** It was built from `omega1`, which used `gap.min()`, so at
     `nn(2)` the correction was computed against 1793.97 while the reported ATET is 1855.66. Because
     `g'Vg` relies on heavy cancellation between off-diagonal terms (the diagonal sums to 925451 against a
     total of 35472), a 5% vector error became a 1.7% error in the term. The `atc` branch had the same
     pattern.

- **A 1e-9 tie tolerance was sweeping genuinely distinct controls into the match sets.** Among the 15,992
  controls there are 3237 propensity-score gaps below 1e-9 (smallest positive gap 1.9e-12) and 2378 exact
  ties, so 281 of 2000 sampled controls got extra members, up to 36 of them, shifting every local
  covariance and `xi^2`. Match sets now use exact ties, which is what reproduces Stata's
  `Matches: max = 43`.

### Documentation

- The `psmatch` table's `Number of obs` now carries Stata's thousands separator (`16,177`), the dependent
  variable's name appears in the row-label column (`re78`), and each numeric column uses Stata's own
  precision: three decimals for the estimate and the interval, four for the standard error, two for `z` and
  three for `P>|z|`. Previously a shared `%.4g` printed `751.9` for `751.8995` and `320.3`/`3268` for the
  interval endpoints.

---

## [0.6.16] - 2026-12-05

### Fixed

- **`teffects psmatch` reported the wrong standard error by default.** `psm_adjustment` existed only on
  `_teffects_psmatch_impl`, defaulted to `False`, and was not forwarded by `TreatmentEffectsPsmatch`,
  `from_variables` or the module function. Every caller therefore got Stata's
  `vce(robust, nn(#)) nocorrection` calibration while the command it stands in for prints the
  Abadie-Imbens corrected numbers.

  Measured on `nsw_dw` treated + `cps_controls` (n = 16177, the fixture this was reported on):

      branch                    ATET            se
      Stata (default)           1793.9657701619  751.8994725720
      psm_adjustment=False      1793.9657701619  765.7108485938   1.8369% high  <- was the silent default
      psm_adjustment=True       1793.9657701619  751.890692         0.0012% off  <- now the default

  The point estimate is identical either way, which is exactly the "right estimate, wrong uncertainty"
  failure. `psm_adjustment` is now a public parameter on all three entry points, defaults to `True`, and
  `psm_adjustment=False` still reaches the `nocorrection` branch.

### Known limits

- **`nn(#)` and `vce(robust, nn(#))` still diverge from Stata on this fixture.** With the estimate exact
  for every `nn`, the standard errors are:

      atet nn(2)               package 751.904373   Stata 677.956369   10.9% high
      atet nn(3)               package 726.784987   Stata 680.357081    6.8% high
      vce(robust, nn(3))       package 726.760749   Stata 743.583878    2.3% low

  A sweep of the variance-pass match count `h` from 1 to 10 moves the number only between 721 and 752, so
  the gap is not a parameter choice -- the structure of the `nn(#)` variance differs. Making `nn_variance`
  follow `nneighbor` was tried and reverted: it left these three values where they are AND broke 15
  previously-exact tests, `ate`/`atc` among them.

- **`ate` and `atc` cannot be checked on this fixture**: Stata itself refuses with `r(459)`, a propensity
  score overlap failure (3233 observations). `tmodel(probit)` is refused by Stata here too (`r(198)`);
  that command accepts `logit` and `hetprobit`.

### Verified

`vce(iid)` (802.9994206037) and `nocorrection` (765.7108485938) remain exact. 417 psmatch/teffects tests
pass.

---

## [0.6.15] - 2026-12-05

### Added

- **`tmodel(hetprobit)` for `teffects psmatch`** -- the heteroskedastic probit treatment model
  `P(W=1|X,Z) = Phi(X'gamma / exp(Z'delta))`, fitted by BFGS from a plain-probit start and then damped.
  Point estimates are exact for all three estimands.

- **Every remaining `teffects psmatch` option**: `level(#)` (normal quantile, matching Stata at 90/95/99
  to 1e-6), `noci`/`nopvalues`, `control()`/`tlevel()`, `pstolerance()`/`osample()`, and `generate()`.
  `tmodel` and `nn_variance` were implemented but unreachable -- the public wrapper did not forward them;
  both are now exposed.

- **`vce` as a parameter.** `vce="robust"` (the default) is unchanged and exact. `vce="iid"` is
  implemented and exact for all three estimands, using the reference estimator
  `sigma2_hat = (1/(2*N_focal)) * sum_i mean_{j in J_i} (pair_ij - coef)^2`. Rounds 9cb13666 through
  a1ef1026 record six refuted operator identities before that form was pinned.

- **Frequency weights for `teffects psmatch`.** Stata's `[fw=w]` replicates each observation `w` times;
  the unweighted estimator on the physically expanded sample reproduces all six numbers.

### Fixed

- **`tmodel(probit)` variance is now exact.** The information matrix is the OBSERVED HESSIAN inverse
  (`fit.cov_params()`), not the Fisher information -- a differenced loss had been standing in for an
  analytic gradient.

- **Six API-convention violations** introduced by the `psmatch` work (`level` as a fraction per R3.3;
  `noci`/`nopvalues` registered per R3.1). The checker is back to its documented baseline of 41 findings
  with 0 to fix.

## [0.6.14] - 2026-12-04

### Fixed

- **`teffects psmatch` now reproduces Stata's default ATET robust variance exactly.** Two defects, each
  verified against StataNow 19.5:

  1. **The repeated-matching term is `K^2 - K'`**, where `K_j` is the sum of `1/|match set|` weights and
     `K'_j` the sum of their SQUARES -- not `K^2 - K`. The two forms coincide only when every match set is
     a singleton, i.e. only when the propensity score carries no ties. That is why every tie-free
     benchmark matched while `nsw_dw` (445 rows, 336 distinct covariate patterns, match sets up to 8) came
     out 3.4324% low: 500652.15 instead of 518447.22.
  2. **`d(delta)/d(gamma)` matches on raw covariate EUCLIDEAN distance, not Mahalanobis.** Substituting
     Mahalanobis flips the adjustment on `nsw_dw` from -7542.74 to +2126.

  `psmatch._psm_adjustment` is rewritten to the Abadie-Imbens (2016) Theorem 2 recipe and wired through
  `psm_adjustment=True`. Measured: `nsw_dw` ATET 2639.864555 with `nocorrection` 518447.22 and default
  510904.48; seed 200 ATET 295.430435 with 14100.9937 and 9434.6840 -- all matching Stata to the printed
  digits, and `variance_matches_stata` is now `True`.

- **`teffects psmatch` ate / atet / atc are exact in both variance branches**, established on `nsw_dw`
  against StataNow 19.5 with `vce(robust, nn(2))`.

---

## [0.6.13] - 2026-12-04

### Documentation

- **The ATET variance's calibration is now stated exactly: it is Stata's `nocorrection`
  branch.** `_teffects_psmatch.ado` records an undocumented option

  ```text
  /*  nocorrection  - no Abadie & Imbens correction  */
  ```

  and with it the Abadie-Imbens second stage is skipped, leaving only

  ```text
  V = [ sum_{i in treated} (d_i - delta)^2
        + sum_{j in controls} (K_j^2 - K_j) * xi2_j ] / N1^2
  ```

  Against `teffects psmatch (y) (treat x1 x2), atet vce(robust, nn(2)) nocorrection` on
  StataNow 19.5 the package matches to floating-point noise:

  | data | package V | Stata `nocorrection` | rel. diff |
  |---|---|---|---|
  | seed 200 | 14,100.9937 | 14,100.9937 | +0.000000% |
  | seed 201 | 5,072.2728 | 5,072.2728 | +0.000000% |
  | seed 205 | 3,613.9185 | 3,613.9185 | −0.000001% |
  | seed 208 | 705.4057 | 705.4057 | −0.000002% |

  Stata's default output adds a term the package does not reproduce: −4666.31 / +386.99 /
  −1029.70 / 0.00 on those seeds and −7542.74 on `nsw_dw` (445 rows). The sign flips across
  datasets, consistent with Abadie-Imbens (2016) Theorem 2. Two measurements show that term is
  fused into the robust xi² aggregation rather than being a separable additive stage:

  - `vce(iid)` is bit-identical with and without `nocorrection` on every dataset tested, so the
    correction exists only in the robust branch;
  - the correction moves strongly with `nn(#)`: −4666.31 / −6832.15 / −5120.16 / −6527.88 for
    h = 2/3/4/5 on seed 200.

  `variance_matches_stata` therefore stays `False`, and its meaning is now precise. Behaviour is
  unchanged from 0.6.12: only the documentation, the source comment, and a 9-test file
  (`tests/test_psmatch_atet_nocorrection.py`) differ.

---

## [0.6.12] - 2026-12-04

### Fixed

- **Two numerical defects in the ATET variance path, and the source of the residual 1%
  identified.** Investigating the gap left by 0.6.11 turned up two real bugs and one
  finding that is documented rather than shipped.

  **1. `V_gamma` was numerically degenerate.** `nsw_dw` carries `re74`/`re75` in the thousands
  against indicator columns near 1, so the raw information matrix has condition number ~5e9.
  `np.linalg.inv` raised `LinAlgError` and the `except Exception` wrapper turned that into a
  **silent zero adjustment**; `np.linalg.pinv` (the next attempt) truncated those two directions
  to *exactly* zero, dropping the score term from 19055 to 0. Both are now fixed by working in a
  column-standardised basis, which is mathematically identical (`c'Vc` is invariant) but drops
  the condition number to ~7e3.

  **2. `c_delta2` collapsed to ~1e-30** because it passed the fitted `yhat1`/`yhat0` into the
  covariance, where the manual (p.546) specifies the set members' **observed** `y`.

  With those fixed, the PSM adjustment (`-c'V_c c + (d delta/d gamma)' V_gamma (d delta/d gamma)`)
  becomes computable — and measurably **does not generalise**:

  | data | core error | with adjustment | Stata |
  |---|---|---|---|
  | `nsw_dw` (445 rows) | **-1.008%** | **+0.200%** | 714.7758 |
  | `nsw_dw+cps_controls` (16,177 rows) | **+0.377%** | **+2.627%** | 751.8995 |

  It improves the small dataset 5x and costs 7x on the large one, and on the large one the
  required adjustment is **negative** while the computed one is positive. Three unknowns
  (`c_delta1`, `c_delta2`, the score term) constrained by two datasets is under-determined, so
  the adjustment is **not applied by default**: the reported variance keeps the core formula,
  whose error is <=1% and consistently signed across both datasets.

  The adjustment remains reachable as `teffects_psmatch(..., psm_adjustment=True)` so the
  measurement is reproducible. `variance_matches_stata` stays `False`.

  Full investigation, including the per-term decomposition, is in `options.md` section 〇之十六.

---

## [0.6.11] - 2026-12-04

### Fixed

- **`teffects psmatch, atet` now reports its AI-robust standard error.** For fifteen rounds the
  ATET inferential columns were `nan`, and the variance was recorded as unimplemented. The root
  cause was a misreading of the manual: p.543's identity
  `delta1 = sum_i {t_i - (1-t_i)K_m(i)}y_i / sum t_i w_i` puts `K_m` on the **control donors**,
  not the treated units (a treated row's coefficient is `+1`; a control row's is `-K_m(i)`). Every
  earlier attempt used `K_m[treated]`.

  The verified formula, now in `psmatch._atet_robust_variance()`:

  ```text
  V = [ sum_{i in treated} (d_i - delta)^2
        + sum_{j in controls} (K_j^2 - K_j) * s0_j^2 ] / N1^2

  K_j    = number of treated units choosing control j as donor (ties share weight)
  s0_j^2 = variance of y over {j} U {h nearest within-control neighbours}, ddof=1
  h      = nn_variance - 1   (Stata's vce(robust, nn(#)) counts the reference observation)
  ```

  When every control donor is used at most once, `K_j^2 - K_j == 0` and the second term vanishes
  identically — this explains the two benchmark datasets whose SE was invariant to `h` without
  invoking any hidden switch.

  Measured against StataNow 19.5:

  | data | westata SE | Stata SE | error |
  |---|---|---|---|
  | 18 tie-free 7-treated/13-control datasets, h-scan | scale **1.000000**, residual **0.000000** | — | exact |
  | `nsw_dw.dta` (445 rows) | 707.568 | 714.7758 | **1.0%** |
  | `nsw_dw + cps_controls` (16,177 rows) | 754.736 | 751.8995 | **0.38%** |

  The remaining ~1% is attributed to tie-expanded neighbour sets in the 15,992-control pool and
  is documented rather than tuned; `variance_matches_stata` stays `False`. The ATE path is
  unchanged (0.02591782 vs Stata 0.02591779).

  `se`, `z`, `pvalue`, `ci_lower`, `ci_upper` are now populated for ATET. Seven tests that had
  asserted "`se` is NaN by design" were updated; `tests/test_psmatch_atet_variance.py` adds seven
  regression tests. 614 related tests pass.

---

## [0.6.10] - 2026-12-03

### Documentation

- Records the accepted VECM cointegrating `chi2` difference. The formula is now confirmed from
  Stata's `_vecauxdisp.ado`: Stata runs `test [_ce1]:<vars>`, so the statistic is a joint Wald
  `b' V_beta^-1 b` over beta's free entries, and the OFF-DIAGONAL of `V_beta` matters. Verified
  on two datasets -- `mpyr.dta` joint 794.115468 vs Stata 794.1155 (this package's diagonal-only
  sum 927.74), synthetic joint 3532.716610 vs Stata 3532.717 (diagonal-only 3425.16). `P>chi2`
  is `0.0000` either way, so the inference is unchanged. Stata does not expose `V_beta` through
  `e()`; four reconstruction attempts were measured and rejected, and fitting a correction to
  two observations would be tuning rather than implementation, so the diagonal-only value is
  kept and the difference is documented. See `docs/GUIDE.md` and `docs/GUIDE.zh-CN.md`.

  Updated the `VECM`/`VECMResults` prose entries and the `_ce_chi2` docstring; regenerated
  `docs/API.md` and `docs/API.zh-CN.md` (prose coverage 357/357). No behaviour changed.

---

## [0.6.9] - 2026-12-02

### Fixed

- **`VECMResults.summary()` printed a different cointegrating `_cons` from `str()`.** The beta
  table is rendered by two separate code paths, and only `str()` was updated when the constant
  moved to a least-squares solve. `summary()` still computed

  ```python
  constant = det_coef[0] / alpha[0, relation]
  ```

  which is the ratio from **equation 0 alone**. `det_coef` holds `alpha_i * c`, so every equation's
  ratio estimates the same `c` and the scalar has to be fitted across all of them.

  Measured on `mpyr.dta` (`vec logmr logy r, lags(2) rank(1)`), where the per-equation ratios are
  `0.38075368 / 1.25690669 / 0.72999687`:

  | | `_cons` |
  |---|---|
  | Stata | `.7299535` |
  | westata `str()` | `0.7299535` |
  | westata `summary()` before | **`.3807537`** |
  | westata `summary()` now | `.7299535` |

  The shortcut was invisible on the earlier synthetic data, where the three ratios were `0.15088 /
  0.14902 / 0.15041` — a 0.2% error at six decimals. `mpyr.dta` spreads them by a factor of three
  and exposed it. `summary()` now calls `_vecm_cointegrating_constant`, the same helper `str()`
  uses.

  Verified against StataNow 19.5 on three datasets: `mpyr.dta` `.7299535`, `dinf`/`unem`
  `-.0066634`, synthetic `.1505489` — all exact.

  Also syncs `src/westata/__init__.py`, which still read 0.6.7 while 0.6.8 had shipped.

  4 new tests, one of which asserts `.3807537` can never appear again.

---

## [0.6.8] - 2026-12-02

### Fixed

- **`fcast compute` standard errors now stay at Stata's scale for VAR(p), p>=2.** The companion
  matrix built by `var_fcast._dense_companion` put each lag block `A_j` on its own diagonal block.
  Stata puts ALL lag blocks in the FIRST row block (one column per lag distance) with pure shift
  matrices below (`__varfcast_fcast.ado:728-765`). The layouts coincide for p=1, which is why all
  earlier captures passed. For p>=2, `J B^2 J'` missed the `A2` term, so the moving-average
  coefficients exploded (companion eigenvalue 1.60) and the confidence bands widened
  exponentially: on the persistent `macro_swatson.dta` VAR(2) the step-10 standard error was 0.71
  where Stata gives 0.018, which made `fcast_graph` look completely different from Stata's
  `fcast graph`.

  With the corrected layout, all six live captures -- univariate/bivariate VAR(1), VAR(2),
  sparse `lags(2)` and the persistent macro_swatson VAR(2) -- now match Stata at machine
  precision (max 2e-14 for point forecasts, standard errors and bounds). The five earlier
  captures went from 4e-4..4.5e-3 residual to bit-identical.

### Verified

- New live capture `tests/conformance/stata_fixtures/fcast_macro_swatson.json` pins the
  persistent VAR(2) that exposed the defect; `tests/test_fcast_var_standard_errors.py` now has 18
  tests at 1e-12 tolerance. The `fcast compute` registry entry is upgraded from E2 to E3.
- Full suite: 11127 passed, 22 skipped, 10 deselected (the unrelated `rcm`/`sklearn` environment
  failure).

---

## [0.6.7] - 2026-12-02

### Added

- **`vecstable, graph`.** `VecStableResults` had no plotting entry point, so the figure Stata's
  `graph` option draws could not be produced. `vec_stable(result).plot()` now draws the eigenvalues
  in the complex plane with the unit circle behind them — the same construction as `varstable`'s
  figure, because Stata draws both with `_vec_grcroots.ado`. It goes through
  `westata.plotting.make_figure`, so it does not register with pyplot and a notebook shows one
  image.

  ```python
  ws.vec_stable(ws.VECM(data, coint_rank=1, lags=2).fit()).plot()
  ```

### Fixed

- **`vecstable` said "a unit modulus" for every specification.** The sentence was hard-coded
  singular. Stata prints `The VECM specification imposes 2 unit moduli.` for a three-variable
  rank-1 VECM, because the specification fixes `K - r = 3 - 1 = 2` unit roots. The count is now
  derived from the eigenvalues and the plural agrees.

- **`vec`'s beta table was missing its `_cons` row, and the Johansen line it belongs to.** Stata's
  `e(beta)` is 1×4 for three variables — `[1, -.81506876, .00606812, .15054894]` — and the printed
  table ends with `_cons .1505489` carrying **no standard error** (it is a normalisation artefact
  like the leading 1, not an estimated parameter). westata computed the value but rendered only
  the variable rows. The `Johansen normalization restriction imposed` line under the
  identification note was also absent. Both now print:

  ```text
  Identification:  beta is exactly identified

                   Johansen normalization restriction imposed

  Equation               ce1
  --------------------------
  logmr             1.000000
  logy             -0.815069
  r                 0.006068
  _cons            0.1505489
  ```

  Exact: `beta = [1, -0.8150688, 0.0060681]`, `_cons = 0.1505489`, all six eigenvalues and their
  moduli.

### Known difference

- The `Cointegrating equations` `chi2` is ACCEPTED as a known difference. The FORMULA IS
  CONFIRMED, from Stata's `_vecauxdisp.ado`, which runs `test [_ce1]:<vars>`: it is a joint Wald
  statistic `b_free' V_beta^-1 b_free` (df = K - r), and the OFF-DIAGONAL of `V_beta` matters.
  Verified against StataNow 19.5 on two datasets:

  | | joint `b'V^-1b` | Stata | this package (diagonal sum) |
  |---|---|---|---|
  | `mpyr.dta` | 794.115468 | 794.1155 | 927.74 |
  | synthetic | 3532.716610 | 3532.717 | 3425.16 |

  `P>chi2` is `0.0000` on both sides in both datasets, so the inference is unchanged.

  The fix cannot be completed here: Stata does NOT expose `V_beta` through `e()` -- it is an
  internal 4x4 matrix posted only while `_vecauxdisp.ado` renders the table. Four ways to rebuild
  it were measured and rejected: statsmodels' `cov_params_default` beta block has the wrong
  correlation (+0.18 vs -0.40 on `mpyr.dta`), the textbook Johansen form
  `(alpha' Sigma^-1 alpha)^-1` times `Sigma` misses by 775x / 9e6x, a numerical Hessian of the
  concentrated likelihood gives chi2 712.34 / 3449.18 with correlations -0.451 / 0.244 (wrong
  direction, not just scale), and the printed beta SEs carry only 6 decimals. Fitting a
  correction to two observed chi2 values would be tuning rather than implementation and would
  fail on a third dataset, so the diagonal-only value is kept.

---

## [0.6.6] - 2026-12-02

### Fixed

- **`vec`'s equation constant was the wrong quantity, and the cointegrating summary block was
  missing.** Measured against StataNow 19.5 on a three-variable system with a genuine cointegrating
  relation, `vec logmr logy r, lags(2) rank(1)`:

  - The `_cons` row printed `-.0003033` with a standard error of `.0260458`; Stata prints
    `-.0002628` with `.0006872`. `det_coef` from statsmodels is `alpha_i * c` (`-.1205` here) and
    `stderr_det_coef` is the standard error of that product — 37x too large for a drift. Stata's
    default is `trend(constant)`, an **unrestricted** constant, so the constant is an ordinary
    regression intercept. Refitting the system by OLS on the error-correction term, the lagged
    differences and a constant reproduces both the value and the SE to every printed digit.
  - The cointegrating constant itself was slightly off: the `ci` refit gave `.15049827` against
    Stata's `.1505489`. Solving `det_coef = alpha * c` by least squares gives `.1505489421`, exact
    here and exact on a second dataset (`dinf`/`unem`: `-.00666336` against Stata's `-.0066634`).
  - Stata's `Cointegrating equations` summary now prints:

    ```text
    Equation           Parms    chi2     P>chi2
    _ce1                  2   3425.164   0.0000

    Identification:  beta is exactly identified
    ```

    `Parms` is `K - 1`, the free entries after the leading coefficient is normalised to 1. The
    `chi2` is the **sum of squared t ratios** over those entries, not a Wald quadratic form —
    with the joint covariance the statistic is 14.95, three orders of magnitude away. The value
    reported here is 3425.16 against Stata's 3532.717, a 3.0% residual from a small-sample factor
    on beta's standard errors that is not isolated in this release and is recorded rather than
    tuned to one dataset.

  Exact after the fix: `N = 198`, `Log likelihood 1959.019`, `AIC -19.61635`, every `beta` and
  `alpha` entry, every lagged-difference coefficient, and all three `_cons` values and standard
  errors.

---

## [0.6.5] - 2026-12-02

### Fixed

- **`dfuller y, lags(#) trend reg` now runs and reproduces Stata's regression table.** The
  specification a reader reaches for from the printed documentation failed outright. Two defects,
  measured on `nelson_plosser.dta` against StataNow 19.5:

  - The design columns had different lengths, so `regress=True` raised *"all the input array
    dimensions except for the concatenation axis must match exactly: the array at index 2 has
    size 60"*. `lrgnp` opens with 49 missing values; the code differenced the raw column and the
    lag slices did not shrink with the lag, so with `lags(9)` the level column had 61 rows against
    60 for the lags. The sample is now built once — 62 usable observations, `lags(9)` leaves
    `N = 52`, which is what Stata reports.
  - The labels did not match Stata. Rows read `L2.`..`L10.` where Stata prints `LD.`..`L9D.` (the
    operator is `L.<lag>D.<var>`), the header said `D.y` instead of `D.lrgnp`, and `_cons` was
    emitted before `_trend` where Stata puts `_trend` first.

  ```python
  ws.dfuller(frame["lrgnp"], lags=9, trend=True, regress=True)
  ```

  ```text
  Number of obs = 52     Number of lags = 9
  Z(t) -2.308    crit 1% -4.146  5% -3.498  10% -3.179    p = 0.4296

  D.lrgnp | Coefficient  Std. err.      t    P>|t|
  lrgnp L1. |  -.2431874   .1053744    -2.31   0.026
         LD. |   .4268154   .1533028     2.78   0.008
        L9D. |  -.1339387   .1441335    -0.93   0.358
      _trend |   .0083664    .003355     2.49   0.017
       _cons |   1.1670584   .4958604     2.35   0.024
  ```

  The statistic, the three critical values, the MacKinnon p-value and all twelve coefficient rows
  agree with the capture.

---

## [0.6.4] - 2026-12-02

### Fixed

- **`fcast_compute` standard errors now reproduce Stata's `fcast compute`.** The previous
  implementation used a finite-difference delta method over one forecast path, which carried a
  horizon-dependent error of 0.78% at step 1 growing to 20% by step 5. It now implements the
  closed form documented in Note 1 of `__varfcast_fcast.ado:1004-1033` (the pseudo-code for the
  compiled `_varfstd`). Measured against live StataNow 19.5 captures
  (`tests/conformance/stata_fixtures/fcast_var.json`, regenerated by
  `scripts/capture_fcast_fixtures.py`):

  | case | point forecast | standard error |
  |---|---|---|
  | univariate VAR(1) | 3.3e-16 | **1.9e-16 (bit-identical)** |
  | univariate VAR(2) | 1.7e-16 | 4.3e-04 |
  | bivariate VAR(1) | 6.7e-16 | **2.1e-16 (bit-identical)** |
  | bivariate VAR(2) | 3.1e-15 | 9.2e-04 |
  | bivariate `lags(2)` (sparse) | 5.6e-16 | 4.5e-03 |

  Six independent defects had to be corrected; each one alone leaves a plausible-looking
  residual, which is why the earlier round reached 0.1% and stopped:

  1. **The parameter term is not a forecast gradient.** Stata averages `Qt V2 Qt'` over every
     estimation-sample row `t`, where `Qt = sum_i Phi_i (Z_t' (B')^(h-1-i) (x) I)`. The old
     delta method differentiated a single path seeded at the forecast origin.
  2. **`Phi_i` multiplies the Kronecker block from the LEFT.** Writing the manual's product with
     `Phi` on the right is 0.4% low at h=2 and 25% low by h=5 on an AR(1).
  3. **`Z_t` uses the ORIGINAL row numbers**, `[1, y_{t-1}, ..., y_{t-p}]`. Compacting to the
     estimation sample first (or starting the lag chain one row later) shifts the whole term by
     0.3-0.7%.
  4. **`IrfResults`'s coefficient rows put the constant FIRST for scalar lag orders too.** The
     reader assumed constant-last for a scalar `lag_orders`, so every lag block was read one row
     off; the old tests asserted the same wrong layout and therefore could not catch it.
  5. **A sparse `lags(2)` block sits at distance 2.** The recursion, the moving-average powers and
     the companion matrix all treated the single retained block as sitting at distance 1, which
     moved the second forecast by 0.5 and the standard errors by 11-17%.
  6. **A Kronecker permutation must be one reshape, not a per-equation copy.** Copying the
     equation-major covariance into the variable-major layout equation by equation keeps only
     same-equation entries, so every cross-equation covariance disappears; on the bivariate VAR(1)
     that cost 0.4% at step 2 while the univariate cases stayed exact.

  `IrfResults` gained `sample_rows` (the original row positions of the estimation sample) so the
  parameter term can be built on the full series rather than on a compacted copy.

- **`scripts/audit_registry_coverage.py` accounts for the new `fcast compute` registry entry.**
  The command writes variables and prints nothing, so a TABLE-layout sweep has nothing to compare;
  it is now declared out of scope with the reason, and both Stata-verified test modules named.

### Verified

- New regression module `tests/test_fcast_var_standard_errors.py` (17 tests) replays the capture,
  including a guard that the swapped `Phi` product would FAIL, so the test is sensitive to the
  defect it documents.
- Full `fcast` suite: 77 passed.

### Fixed in the same release (companion matrix, p>=2)

- A second, independent defect was found after 0.6.4 via the macro_swatson dataset: the companion
  matrix put each lag block `A_j` on its own diagonal block. Stata puts ALL lag blocks in the
  first row block (one column per lag distance) with pure shift matrices below
  (`__varfcast_fcast.ado:728-765`). Identical for p=1, but for p>=2 it makes `J B^2 J'` miss the
  `A2` term, so the moving-average coefficients explode (companion eigenvalue 1.60) and the
  standard errors grow to 0.71 at step 10 where Stata gives 0.018.
- With the corrected layout, ALL six live captures -- including the previously residual VAR(2)
  and sparse `lags(2)` cases -- match Stata at machine precision (max 2e-14 for points, SEs and
  bounds). A seventh live capture on macro_swatson was added as
  `tests/conformance/stata_fixtures/fcast_macro_swatson.json`; the registry entry is now E3.

---

## [0.6.3] - 2026-12-01

### Fixed

- **Every plotting entry point now uses the same frame style.** Measured across `fcast_graph`,
  `irf_graph`, `ac_table`, `pac_table` and `avplots_table`, `fcast_graph` was the only one drawing
  **no grid at all**, and the zero reference line was plain `black` in `irf_graph` and the
  correlograms while the others used `0.7`. A reader moving between two plots of the same package
  saw a different frame each time.

  The house style now lives in one place, `westata.plotting.apply_style`: grid on by default at
  alpha 0.3 / linewidth 0.6, reference lines in `0.7` rather than black (black reads as data).
  `varstable`'s black circle is deliberate and unchanged -- it is the unit circle, not a reference
  line.

- **`fcast_graph` gains `grid`, `figsize` and `save`**, matching `irf_graph`. It previously accepted
  only `title`, `same_y` and `ax`, so the style could not be controlled at all on that entry point.

---

## [0.6.2] - 2026-12-01

### Fixed

- **`fcast_graph` now draws comparable panels and one image per call.** Three presentation defects,
  reported from a real session:

  - Every subgraph picked its own y range, so on `dinf`/`unem` one panel read `-0.04..0.04` while the
    next read `0.00..0.08`. Equal-sized movements looked unequal and the panels could not be compared
    by eye. A new `same_y` argument (**default `True`**) unifies the scale, matching Stata and this
    package's own `irf_graph`. Pass `same_y=False` for independent scales.
  - The figure title read `Dynamic forecasts, prefix 'f_', 10 step(s)` -- the internal prefix and the
    horizon, which restate the request instead of describing the plot. It now names the forecasted
    variables: `Forecasts of dinf, unem`.
  - In Jupyter (VS Code's extension included) the figure appeared **twice**. `plt.subplots` left it
    registered with pyplot, so the inline backend drew it and the returned `Figure` was displayed as
    well. It now goes through `westata.plotting.make_axes`, the same helper the other twelve plot
    entry points use, leaving `plt.get_fignums() == []`.

- **`FcastResults.summary()` carries the same wording.** Its header was the second place with the
  meaningless text; it now reads `Forecasts of dinf, unem, 10 step(s), 95% bounds`. `prefix` still
  controls the `to_frame()` column names (`f_dinf`, `f_dinf_se`, ...), so it is unchanged.

---

## [0.6.1] - 2026-12-01

### Fixed

- **`varbasic -> fcast_compute -> fcast_graph` now reproduces Stata's numbers.** The chain was accepted
  but gave wrong values from a `varbasic` result. Two layout bugs, both measured against a StataNow 19.5
  capture:

  1. `_coefficient_blocks` found the constant from `regressor_names`, but that tuple follows the PRINTED
     table (constant last) while the coefficient matrix puts it first when several lag blocks are kept
     (`lags(1/2)`). Every lag block was read one row off and the forecasts scattered between 2 and 50
     where Stata gives .008 to .056. The discriminator is now `lag_orders`: a tuple means `lags(1/2)`
     (constant first), a scalar means Stata's single-block `lags(2)` (constant last). `VARResults` has no
     `lag_orders` and keeps the constant first.
  2. `IrfResults`'s coefficient covariance is equation-major while `_parameter_gradient` walks
     lag-major within each equation. Pairing them inflated the step-1 SE from Stata's .014 to .35. The
     permutation is now applied and gated on the tuple `lag_orders` shape that was actually verified.

  All 20 point estimates now match Stata within `4.9e-09`, and the two result types produce identical
  values and standard errors. Step-1 SEs are `.014154`/`.002566` against Stata's `.014250`/`.002584` --
  the same small degrees-of-freedom difference the `VARResults` path already had.

### Verified

Full suite: 11102 passed, 0 failed, 22 skipped. Five new tests pin the chain: acceptance of `IrfResults`,
all 20 point estimates, the SE scale, agreement between the `VARResults` and `IrfResults` paths, and
`fcast_graph` with `observed`.

---

## [0.6.0] - 2026-11-30

### Added

- **`fcast` now works on `IrfResults`**, so `fcast_compute(varbasic_result, prefix, ...)` and
  `fcast_graph` run on a `varbasic` fit as they already did on `var` and `vec`. Three gaps in
  `IrfResults` had to close first: it kept `design` but not the observed series (`endog`, now stored from
  the FULL matrix, not the estimation sample); it named the residual covariance `sigma` where
  `VARResults` says `sigma_u` (aliased); and it had no `cov_params` (now `Sigma (x) (X'X)^-1` in the same
  normalisation its own `bse` already uses).

- **`_coefficient_blocks` accepts a 1-D `params`.** `IrfResults.params` is `coefficients.ravel()` in
  (regressor, equation) order while `VARResults.params` is a 2-D `(k, neqs)` array. The two also disagree
  on where the constant sits -- `IrfResults` puts `_cons` LAST (`regressor_names` ends with it),
  `VARResults` puts it first -- so the layout is inferred rather than assumed.

### Fixed

- **`fcast` seeded its recursion with the wrong lag** when the model's blocks were not consecutive.
  `varbasic(..., lags=2)` keeps ONE block at DISTANCE 2 (`lags` is 1, `lag_orders` is 2), so the model is
  `y_t = const + A y_{t-2}`; the seed took the last `lags` (= 1) rows, i.e. `y_{t-1}`. Measured before the
  fix the first forecast was `[0.21905263, 0.01894239]`, which is what `y_{t-1}` gives -- `y_{t-2}` gives
  `[0.00219456, -0.08564513]`. A plausible number from the wrong history. The seed now takes its
  distances from `lag_orders`; an ordinary `VAR(2)` has blocks at 1 and 2 where the readings coincide and
  its forecasts are unchanged.

- **`teffects psmatch` silently returned the ATE for `estimand="atet"`.** The implementation computed both
  and picked one, but `from_variables` never forwarded the choice -- and it dropped `nn_variance` on the
  same line. The ATET point estimate on `nsw_dw` was `.93723363575` (the ATE) instead of `.80358562885`.

- **`psmatch`'s ATET variance bracket was the ATE's.** Stata's manual for `teffects nnmatch` (page 12)
  gives `xi2 { K_m^2 + 2K_m - K'_m }` for the ATE and `xi2 { K_m^2 - K'_m }` for the ATET. Using the ATE
  bracket made the ATET standard error 112% high; correcting it brings that to 34.7%.

### Known limits

- **`psmatch`'s ATET standard error is `nan`.** The point estimate is exact (`3.9e-15`), and the bracket
  is now right, but the `xi^2` match-set magnitude is still 4x Stata's. Three loads of evidence were
  exhausted: `h = 1/2/3` crosses "include self or not" cross `t_k` weighting all land between 1.348 and
  1.674 of Stata; `predict ... y1`/`xb` is refused for matching estimators so Stata's match members cannot
  be read; and a perturbation probe confirmed controls do enter the SE (changing a control's outcome moves
  it from .4158 to .3075) without revealing which sets. A blank is honest here; a 34.7% interval is not.

- **`didregress vce(hc2)` stays refused.** A reproducible baseline now exists -- `cluster` and `HC1` are
  bit-exact on a 30x8 fixture, so Stata's `hc2` se `.3097586983474231` can be trusted. On that baseline
  the full-dummy, within-design and lag-only HC2 constructions need variance factors of 1.339, 1.540 and
  2.83, none of which is a standard finite-sample correction.

- **`arch`'s `archm` carries a measured residual.** It is implemented on a self-built likelihood with the
  mutually-recursive adjusted residual. On an 800-point GARCH(1,1) fixture `e(ll)` is `-1939.9760` against
  Stata's `-1939.6220`; the three candidate explanations already excluded in the module docstring still
  are excluded.

---

## [0.5.0] - 2026-11-30

### Added

- **`fcast compute` and `fcast graph`** for `var` and `vec`, reachable as `ws.fcast_compute(fit, prefix, ...)`,
  `fit.fcast(...)`, `ws.fcast_graph(...)` and `result.plot()`. Writes the four variables Stata writes —
  `prefix_varname` plus `_se`/`_lb`/`_ub` (**not** `_lo`/`_hi`, which the help file's prose makes easy to
  guess wrong). `step()`, `dynamic()`, `level()`, `nose` and (for `vec`) `differences` are supported.
  `dynamic()` accepts a negative offset to start inside the estimation sample, as Stata allows.

- **`ivsvar`**, the instrumental-variables (proxy) SVAR, as `ws.ivsvar(...)` and
  `ws.IVSVAR.from_variables(...).fit()`. Stata's syntax is `ivsvar gmm (target = instruments) other_vars`;
  the first token is the ESTIMATOR, not a variable. The reduced-form VAR is fitted first and its
  `e(Sigma)`/`e(b)` reused (`_ivsvar_gmm.ado:79-94`), then the GMM moment at `:199` is solved for the
  structural impact coefficients. `fcast` works after it, as Stata allows.

### Measured against Stata

| quantity | difference |
|---|---|
| `var` point forecasts | `5.55e-16` (machine precision) |
| `dynamic()` | `4.3e-13` |
| `vec` point forecasts | `4.7e-13` |
| `ivsvar` forecast | `6.11e-16` |
| `ivsvar` `e(Sigma)` | identical to every digit |

Stata's own `ivsvar` and `var` forecasts agree to `+0.00e+00`, which is why one reduced-form
implementation serves both: structural constraints change how shocks are INTERPRETED, not the
conditional mean.

### Known limits

- **`fcast` after `svar` is refused — by Stata itself** (`r(498)`: "may not be used after fitting an
  overidentified SVAR model … fit it with var, then run fcast compute"). Stata refuses even an exactly
  identified model, so the gate is the model type. This package raises with the same advice.
- **Forecast standard errors** carry a measured residual: `0.78%` for `var`, a constant `0.3384%` for
  `vec`. Stata computes the parameter-uncertainty term in `_varfstd`, which `which _varfstd` reports as
  a built-in command; this package substitutes the delta method over `stata_cov_params` and a
  finite-sample scale respectively. The exact `vec` factor lies between `N/(N-1)` and `(N-1)/(N-2)`;
  recorded rather than guessed.
- **`ivsvar`'s `mdist` estimator, multiple target shocks, and structural impact standard errors** are
  not implemented. The first two need A/B constraint matrices; the third comes from Stata's compiled
  `gmm` machinery. Each raises or reports `None` with its reason rather than inventing a number.

---

## [0.4.1] - 2026-11-29

### Added

- **`estat granger`** for `didregress`/`xtdidregress` -- the no-anticipation test, as
  `ws.estat_granger(fit)` and `fit.estat_granger()`. The regression follows `_did_test.ado:212-235`
  (placebo indicators `F_t = (timevar >= t) if treat == 1`, one per pretreatment period after the first,
  against `i.timevar` and `i.treatpost` with the group absorbed). **The degrees of freedom match Stata
  exactly** -- `F(6, 59)` on the 60x15 fixture -- while the statistic is `0.59` against Stata's `0.38`;
  the residual is `_abs_hat_correct`, whose definition lives in `lmataado.mlib`.

- **`GARCH(..., archm=True)`** -- ARCH-in-mean. The ARCHM regressor is the LAGGED conditional variance
  and the two equations are mutually recursive, so this uses a self-built likelihood rather than the
  `arch` package. Three variance parameters agree to `6e-4`; `e(ll)` is `-1151.762` against Stata's
  `-1151.836`.

- **Negative `beta` in `GARCH`.** `arch` the package constrains `beta >= 0`, so a data set wanting a
  negative GARCH weight leaves the estimate on that boundary and reports a likelihood `0.54` worse than
  Stata's. When `beta` lands on the boundary the model is now refitted on the self-built likelihood,
  which reaches `beta -.0775982` against Stata's `-.07730527`.

### Changed

- **`ARIMA`'s default trend now includes a constant for every differencing order**, matching Stata. The
  old rule dropped it when `d > 0`; Stata fits one regardless, and with `d = 1` that constant is the
  drift. All four of `arima(1,0,0)`, `arima(1,1,0)`, `arima(0,0,1)` and `arima(1,0,1)` now agree with
  Stata to `1.2e-7`.

- **`estat_*` methods use the Stata suffix verbatim** (`estat_imtest`, `estat_hettest`, `estat_overid`,
  `estat_ovtest`, `estat_weakrobust`, `estat_firststage`, `estat_esize`, `estat_corrgram`,
  `estat_bdecomp`, `estat_ptrends`). The earlier expanded spellings remain as deprecated aliases.

- **`regress(mse1=True)`** asserts the mean square error at 1, so `e(rmse)` becomes exactly `1.0` while
  `e(mss)`, `e(rss)`, `e(r2)` and the coefficients are untouched.

- **`nl(hasconstant=, noconstant=)`** declares that a model contains a constant term when the automatic
  inference does not recognise one. The name is validated against the parameter list and the option is
  refused alongside `noconstant`.

### Fixed

- **`nl` drops rows with a missing response** instead of raising "Residuals are not finite in the initial
  point". Only the columns the expression NAMES are considered -- dropping across every column also
  discarded rows whose missing value sat in a weight column and broke 23 weight tests in two earlier
  attempts.

- **`psmatch` accepts `predictors=None`.** `predictors` is a placeholder this package accepts and ignores
  (`extra_regressors` carries the real ones), so `None` means "no covariates" -- it used to raise
  `IndexError: tuple index out of range`.

- **`rcm` no longer crashes when `predictors` is a 0-d array.**

### Known limits, measured rather than assumed

- **`didregress vce(hc2)`** stays refused. Reverse-solving the finite-sample factor across four
  Stata-generated fixtures returns a NEGATIVE absorbed-variable count (`-2.37`, `-47.75`), so the
  clustered `fc` formula does not describe the path `vce(hc2)` takes.

- **`psmatch`'s standard error** is `2.8%` above Stata's. The gap is inside the `xi^2` term: an exact
  match needs a `0.9109` scale on it, which is not any clean constant.

- **`psmatch`'s `nn_variance`** is exposed (defaults to Stata's 2). Raising it moves the standard error
  away from Stata on the reference fixture, which is why 2 stays the default.

- **ARIMA's `diffuse` and `condition`** are not offered. The default already IS Stata's `plain`
  likelihood (`2e-7` for AR, `8e-8` with an MA term); the other two need a self-built Kalman filter.

---

## [0.3.53] - 2026-11-21

### Added — `level(#)` across the discrete family and `newey`

`docs/OPTION_COVERAGE_AUDIT.md` §2 lists `level(#)` as a cross-family gap: only `Regress`,
`RegressHighDimFixedEffects`, `Areg`, `IV2SLS/LIML`, `margins`, `lincom/nlcom`, `contrast/pwcompare`
and `estat esize` honoured it. Every ML estimator rejected it outright:

```
TypeError: _DiscreteBase.fit() got an unexpected keyword argument 'level'
```

`StataResults` already carried `level` and `conf_int()` already honoured it, so this was a
pass-through in the shared base rather than new statistics — which fixes the whole family at once:

```python
ws.Logit.from_formula("foreign ~ price + mpg", frame).fit(level=0.99)
ws.Newey.from_formula("price ~ mpg + weight", frame, lag=1).fit(level=0.99)
```

Covers `Logit`, `Probit`, `Poisson`, `NegativeBinomial`, `NegativeBinomialNB1`, `OrderedLogit`,
`OrderedProbit`, `MultinomialLogit`, `ZeroInflatedPoisson`, `ZeroInflatedNegativeBinomial`, `Tobit`,
`TruncatedRegress`, `IntervalRegress`, `Heckman` and `Newey`. R3.3 applies: the argument is a
**fraction** (`0.99` for Stata's `level(99)`).

### Verified against Stata

| command | level | Stata | westata |
|---|---|---|---|
| `logit foreign price mpg` (mpg) | default | (.1022338, .3654368) | (.1022338, .3654368) |
| same | `level(99)` | (.0608816, .4067889) | (.0608816, .4067889) |
| same | `level(90)` | (.1233918, .3442787) | (.1233918, .3442787) |
| `newey price mpg weight, lag(1)` (mpg) | default | (-225.1964, 126.172) | (-225.196413, 126.171972) |
| same | `level(99)` | (-282.7245, 183.7001) | (-282.724495, 183.700054) |
| same | `level(90)` | (-196.3545, 97.33007) | (-196.354513, 97.330072) |

`level` changes ONLY the reported interval — the point estimates and the covariance matrix are
bit-for-bit unchanged, which a test asserts.

### Still open

`newey, level(99)` as a **replay** form (Stata's re-display mechanism) is not implemented;
`fit(level=)` is. The rest of §2 — `vce(opg/bootstrap/jackknife)`, `constraints()`,
`offset()/exposure()`, complete weight support — remains unimplemented, and
`docs/OPTION_COVERAGE_AUDIT.md` now carries a 修复进展 section recording exactly that.

### Verified

12 tests in `tests/test_level_option_coverage.py`, every reference value captured from a live Stata
run. API conventions: 38 findings, 38 allowed, 0 to fix.

---

## [0.3.52] - 2026-11-21

### Added — `irf create ..., order(varlist)`

`order()` changes the Cholesky attribution order, so the orthogonalised shocks are assigned to the
variables in the sequence you name rather than the VAR's own order:

```python
fit.irf_create(tmp_path / "ui.irf", irfname="ui", order=["unem", "dinf"])
```

**It is not a relabelling — it redoes the factorisation.** Re-ordering the impulse axis of an already
orthogonalised array cannot reproduce the numbers, because the Cholesky factor is triangular:

```
perm    = requested order as indices into the model's order
Sigma_p = Sigma[perm][:, perm]
A_lp    = A_l[perm][:, perm]
P       = chol(Sigma_p)
phi_0   = P,   phi_h = A_1p phi_{h-1} + A_2p phi_{h-2}
report  phi_h mapped back by argsort(perm)
```

The result comes back in the MODEL's order, so callers still address variables by their own names.

**The observable consequence**, measured on `var dinf unem, lags(1/2)` from macro_swatson:

| | `dinf -> unem` step 0 |
|---|---|
| natural | -.000188 |
| `order(unem dinf)` | **0** |

because dinf becomes the LAST shock and therefore no longer moves unem contemporaneously. Likewise
`unem -> dinf` step 0 goes from 0 to -.001038.

Every one of the **32 values** across both orders reproduces Stata to `4.8e-07`, which is the
precision its six printed decimals can resolve.

`irf` and `cirf` are permutation-invariant, so only the orthogonalised columns move — a test asserts
that directly. Passing a partial, duplicated or unknown order raises rather than padding silently,
since Stata requires exactly the model's variables.

### Verified

15 tests in `tests/test_irf_order_option.py`: all four pairs under both orders, the natural order
reproducing the default analysis exactly, the structural zero on the last shock, the leading shock's
self-impact staying put while a trailing one moves, order validation, and the exported `.irf`
columns. 214 IRF tests pass.

---

## [0.3.51] - 2026-11-21

### Fixed — `irf ograph` specs have FOUR fields, and the indices are 1-based

Stata's overlay command takes one spec per combination:

```
irf ograph (irfname impulsevar responsevar stat) [(spec_2) ... [(spec_15)]]
```

A spec is therefore `("iu", "unem", "dinf", "oirf")`. `irf_ograph` unpacked **three** fields, so
Stata's own spelling raised

```
ValueError: too many values to unpack (expected 3)
```

and overlaying was impossible. The four-field form now works:

```python
ws.irf_ograph(
    fit,
    ographs=[("iu", "unem", "dinf", "oirf"), ("iu", "unem", "unem", "oirf")],
    periods=8,
)
```

The `irfname` slot is a **label only**: one westata result carries one set of IRFs, so `"iu"`,
`"."` or any other name gives the same numbers — a test asserts exactly that. The older three-field
`(impulse, response, stat)` spelling still works.

Two more alignments:

* **indices are 1-based**, like `i()`/`r()`. The defaults were `0`, which the 1-based rule now
  rejects, so they are `1`.
* Stata documents a ceiling of **15** specs; more than that raises rather than drawing a crowded
  axis.

The convenience form is unchanged and still the shorter path for comparing statistics:

```python
ws.irf_ograph(fit, impulse="unem", response="dinf", statistic=["oirf", "coirf"])
```

### Verified

13 tests in `tests/test_irf_ograph_specs.py`:

* a four-field spec is accepted, and legends both pairs;
* the `irfname` slot does not change the numbers (`"iu"` vs `"."`);
* a three-field spec still works, and a two-field one is refused with a message naming the arity;
* one pair with several statistics overlays them on one axis;
* positions are 1-based, matching `irf graph`;
* the 15-spec ceiling is enforced, and 15 is allowed;
* an empty list is refused;
* overlaying produces ONE axis, unlike `irf graph`'s grid;
* the band is drawn only for a single spec, since several overlapping regions are unreadable.

187 IRF tests pass in total.

---

## [0.3.50] - 2026-11-21

### Fixed — `impulse=`/`response=` positions were 0-based; Stata's `i()`/`r()` are 1-based

Narrowing an `irf graph` to one combination is Stata's `i(impulse) r(response)`:

```
irf graph oirf, i(unem) r(dinf)
```

which equals `i(2) r(1)` on `var dinf unem, lags(1/2)`. The westata spelling is the same call with
keyword arguments:

```python
ws.irf_graph(fit, statistic="oirf", periods=8, impulse="unem", response="dinf")
ws.irf_graph(fit, statistic="oirf", periods=8, impulse=2, response=1)   # identical
```

**The names already worked; the positions did not.** `_index` treated an integer as 0-based, so
`impulse=2` raised

```
ConsistencyError: irf graph: index 2 is out of range for ['dinf', 'unem']
```

on a two-variable VAR, and every other value silently selected the wrong series. Indices are now
1-based, matching Stata, and the error message says so:

```
index 3 is out of range; positions are 1-based, so 1..2 for ['dinf', 'unem']
```

`impulse=0` is rejected for the same reason.

### Verified

9 tests in `tests/test_irf_graph_narrowing.py`:

* a single pair gives exactly one panel, showing that pair's curve;
* `i(2) r(1)` produces the **same title and same curve** as `i(unem) r(dinf)`;
* position 1 is the first variable;
* out-of-range and zero positions are refused;
* one impulse with several responses gives several panels;
* a one-element list behaves like a scalar;
* an unknown name reports the available ones.

---

## [0.3.49] - 2026-11-21

### Fixed — the `irf_graph` panels each had their own y axis

Four `oirf` panels on four different scales cannot be compared by eye, and comparing magnitudes is
the whole point of the grid. On `var dinf unem, lags(1/2)` from macro_swatson the ranges were:

```
dinf -> dinf   -.00921 .. .01623
unem -> dinf   -.00769 .. .00181
dinf -> unem   -.00123 .. .00101
unem -> unem   -.00033 .. .00695
```

so the `dinf -> unem` panel — whose band is roughly 15x smaller — looked like a flat line.

### Stata shares one range, and it is not an option

Exporting Stata's own `irf graph oirf` shows all four subgraphs reading **-.01 to .02**. The y-axis
options that would switch it on are all **rejected**: `ycommon`, `sameyaxis` and `individual` each
return `r(198)`. So a shared scale is the default behaviour, not a choice.

`same_y` therefore defaults to **True**. `same_y=False` still gives independent scales.

The docstring said the opposite — "Off by default, matching Stata, where each subgraph keeps its own
scale" — which this measurement contradicts; it is corrected.

### Verified

5 tests in `tests/test_irf_graph_same_y.py`:

* the four panels share one range by default;
* `same_y=False` still yields distinct ranges;
* the shared range is the **union** of the independent ones, so no panel's data is clipped;
* the rule holds for `irf`, `oirf` and `cirf`, i.e. it is a property of the grid rather than of one
  statistic;
* the range is not degenerate (zero height).

The 165 existing IRF tests still pass, so nothing depended on the old default.

---

## [0.3.48] - 2026-11-21

### Fixed — the `oirf` confidence band was too narrow

`ws.irf_graph(result, statistic="oirf")` drew bands about **6% too narrow**, and exactly **zero**
where Stata reports a non-zero band. Reproducing `var dinf unem, lags(1/2)` on `macro_swatson.dta`
followed by `irf graph oirf` exposed it.

**The cause.** `_band` read statsmodels' `stderr()`, which treats the Cholesky factor as **known**.
Stata's band is the delta method on **(B, Sigma) jointly**.

**The evidence** is the step-0 row, where the oirf *is* a Cholesky element: for the structurally-zero
entry `unem -> dinf` Stata reports se `0`, while `dinf -> dinf` reports `.0007510342`. A band built
from B alone returns `0` for both — so Sigma must carry sampling error of its own.

**The fix.** Gaussian ML asymptotics make B and Sigma independent, so the variances add:

```
Var(f)     = f_B' Var(vec B) f_B  +  f_S' Var(vec Sigma_ml) f_S
Var(vec S) = (I + K)(Sigma (x) Sigma) / T          K = commutation matrix
```

Both gradients are numeric, which keeps the formula correct for every statistic and lag order.

**Measured against Stata**, step 0–2, all four impulse-response pairs:

| pair | step | before | after | Stata |
|---|---|---|---|---|
| dinf→dinf | 0 | 0 | .0007511097 | .0007510342 |
| dinf→dinf | 1 | .0007866 | .0010548691 | .0010548663 |
| unem→dinf | 1 | .0008303 | .0008844842 | .0008844550 |
| unem→dinf | 2 | .0004797 | .0005187990 | .0005186320 |

The residual difference is below `1e-7` — Stata prints four decimals of the bounds, so that is the
limit of what its output can resolve.

### Implementation notes

* the band needs Stata-scale `e(b)`/`e(V)`/`e(Sigma)`, which live on the westata wrapper and **not**
  on the statsmodels analysis; `_inner` now carries a reference across.
* `stata_cov_params` is a property on the wrapper but a **bound method** on backend objects, so it is
  resolved before use — calling `np.asarray` on the method raised `TypeError`.
* statistics other than `oirf`/`coirf` keep using the plain MA path, so `irf`/`cirf` are unchanged.

### Verified

14 tests in `tests/test_irf_oirf_band.py`: point values and bands for all four pairs against Stata,
the structurally-zero entry, the fact that the Sigma term actually contributes, and that the old
narrow approximation now differs measurably (which catches a silent regression to it).

---

## [0.3.47] - 2026-11-21

### Fixed — the correlogram's x axis was labelled with fractions

`ws.ac_table(series, lags=20).plot()` labelled its x axis `0.0  2.5  5.0  7.5 ... 22.5`. Half-steps
belong to a continuous axis; a lag index has no lag 2.5. The axis also ran past the last lag to 22.5.
Stata labels whole lags only.

matplotlib's default locator is built for continuous data, so it needed to be told this axis is
integral:

```python
axis.set_xlim(first - 0.6, last + 0.6)
axis.xaxis.set_major_locator(MaxNLocator(nbins="auto", integer=True, prune="both"))
```

**The order matters.** Setting the locator *before* the limits still emitted a `21` tick on a
`0.4..20.6` window; applying the limits first and letting `prune="both"` drop anything outside the
view is what removes it. Both `ac` and `pac` are affected and both are fixed.

`varstable` is deliberately untouched: its x axis is the real part of the eigenvalues, a genuinely
continuous quantity, so fractional ticks are correct there — and a test asserts it keeps them.

### Verified

15 tests in `tests/test_correlogram_axis_ticks.py`, covering:

* ticks are whole numbers for 4, 8, 12, 20 and 40 lags;
* no tick falls outside `1..lags` (the case that a naive `integer=True` alone mishandles);
* the rendered labels are whole (`3`, not `3.0`);
* a short correlogram labels every lag, so nothing is skipped;
* `varstable` still shows fractional ticks.

---

## [0.3.46] - 2026-11-21

### Fixed — `plot()` showed two images in Jupyter

In a Jupyter cell — including VS Code's Jupyter extension, which uses the same inline backend — one
call to `ws.ac_table(series).plot()` rendered **two** copies of the same figure.

Two independent renderers fired on the same object:

1. the inline backend draws every figure still **registered** in pyplot when the cell ends;
2. the returned `Figure` is displayed too, because it is the cell's expression value.

`plt.subplots` registers the figure, so both paths ran. All **twelve** plot entry points were
affected: the seven regression diagnostics, `ac`/`pac`, `varstable`/`varstable_table`, and
`irf_table`.

### Why the fix is "deregister", not "build a bare Figure()"

A bare `matplotlib.figure.Figure()` never registers, which would also remove the duplication — but it
carries `FigureCanvasBase`, whose `print_figure` is not a real renderer. An interactive session could
then get a figure it cannot draw.

`plt.subplots` gives a working backend canvas. Destroying only its pyplot **manager** removes it from
the registry while keeping the canvas, so `savefig`, `show` and inline display all still work:

```python
figure, axis = plt.subplots(figsize=size)   # real canvas
Gcf.destroy(Gcf.get_fig_manager(figure.number))   # leave the registry
return figure
```

That lives in `westata.plotting` as `make_figure` / `make_axes` / `release`, and every entry point
now goes through it, so a future plotting function cannot reintroduce the bug by forgetting the step.
When the caller passes `ax=` the figure is theirs and is deliberately **not** released.

### Verified

* after every entry point `plt.get_fignums() == []` — this is the observable symptom, and the new
  tests assert exactly it rather than the private implementation;
* the returned figure keeps a real canvas (`FigureCanvasAgg`, not `FigureCanvasBase`) and can still be
  saved, drawn into and rendered inline;
* 17 tests in `tests/test_plot_no_double_figure.py`, with an autouse fixture that closes all figures
  before and after each test so a leak cannot hide.

---

## [0.3.45] - 2026-11-21

### Added — `ac` and `pac`: the autocorrelation correlograms

Stata's `ac` and `pac` draw a correlogram with a confidence band. Both are here in the house shape:

```python
ws.ac_table(series, lags=16).plot()    # ac   autocorrelations
ws.pac_table(series, lags=16).plot()   # pac  partial autocorrelations
```

Both take `lags=` (Stata's default is `min(n//2 - 2, 40)`), `level=` as a **fraction** (`0.95`, where
Stata writes `level(95)`), `column=` for a wide frame, and `ax=`/`figsize=`/`title=`/`grid=` for the
figure. `to_frame()` returns `lag`, the coefficient and the two band edges.

### Two definitions a plausible implementation gets wrong

**`pac` is not Yule-Walker.** The recursion gives `.42822423` at lag 1 where Stata prints
`.42937017`. Stata takes the LAST coefficient of an OLS regression of the series on a CONSTANT plus
its first *k* lags; the intercept is what reconciles it, and all twelve lags then match to eight
decimals. The test asserts the two values **differ**, so a future regression back to the recursion is
caught.

**The two bands differ in kind, not just width.** `ac` uses Bartlett's formula for MA(q),
`sqrt((1 + 2*rho_1^2 + ... + 2*rho_{k-1}^2)/n)`, which **widens** as the lag grows; `pac` uses the
constant `1/sqrt(n)`, so it stays flat. That difference is what makes the plot readable, and it is
visible at a glance.

### How the numbers were recovered

Neither command returns data, so the values came from Stata's own `generate(newvar)` option and were
cross-checked against the `corrgram` table, which reports the same AC and PAC columns:

| lag | `ac y` | `pac y` |
|---|---|---|
| 1 | .42822423 | .42937017 |
| 2 | .06899586 | -.14058180 |
| 12 | -.02466803 | -.03197955 |

All twelve lags of both series reproduce to `5e-8`, which is the precision Stata prints.

### Verified

20 tests in `tests/test_correlogram_plots.py`. API conventions: 38 findings, 38 allowed, 0 to fix.

---

## [0.3.44] - 2026-11-21

### Added — the seven `regress` diagnostic plots

Stata ships `rvfplot`, `rvpplot`, `avplot`, `avplots`, `cprplot`, `acprplot` and `lvr2plot` for
`regress` postestimation. All seven are now here, each as a `*_table(result)` builder whose
`.plot()` draws it:

```python
fit = ws.Regress.from_formula("price ~ mpg + weight", frame).fit()

ws.rvf_table(fit).plot()          # rvfplot      residuals vs. fitted
ws.rvp_table(fit, "mpg").plot()   # rvpplot mpg  residuals vs. one predictor
ws.av_table(fit, "mpg").plot()    # avplot mpg   added-variable plot
ws.avplots_table(fit).plot()      # avplots      every added-variable plot in one image
ws.cpr_table(fit, "mpg").plot()   # cprplot mpg  component plus residual
ws.acpr_table(fit, "mpg").plot()  # acprplot mpg augmented component plus residual
ws.lvr2_table(fit).plot()         # lvr2plot     leverage vs. squared residual
```

The house shape is preserved: the numbers stay inspectable with `.to_frame()`, drawing is separate,
and all seven accept `ax=`, `figsize=`, `title=` and `grid=`. `matplotlib` is imported inside the
drawing method, so it stays an optional dependency (`pip install "westata[plot]"`).

### `varstable_table` — the naming unified

`ws.varstable_table(result)` now exists beside `ws.varstable(result)` and returns the same object, so
every plotting entry point reads alike: `rvf_table(res).plot()`, `irf_table(res).plot()`,
`varstable_table(res).plot()`. The old name is untouched.

### How the definitions were verified

These commands return no data — they draw and forget — so there is no table to diff against Stata.
Each was instead pinned by the algebraic identity that defines it, using quantities from a live
Stata `predict` on `auto.dta` (`regress price mpg weight`, N = 74, df_m = 2):

| quantity | Stata | used by |
|---|---|---|
| `predict fitted, xb` | mean 6165.2568 | `rvfplot` x axis |
| `predict resid, residuals` | sd 2479.3506 | `rvfplot` y axis |
| `predict hat, hat` | mean .0405405406 = 3/74 | `lvr2plot` normalisation |

The strongest check is the added-variable plot: the slope through its partial-regression residuals
equals that predictor's own coefficient, `-49.512221`, to six decimals.

Two more identities are asserted outright:

* `acpr - cpr == b*(x - xbar)` exactly — the difference is `0.0` at machine precision, which is
  Mallows' augmentation and why the two panels look almost identical (the shift is linear);
* `lvr2plot`'s two axes are normalised by their means, so both normalised means are exactly `1.0` —
  that is where Stata's two reference lines sit.

### Fixed

R6.1 required the seven new table classes to be named in the package `__all__`; they were reachable
as `ws.RvfTable` but not exported, which the checker flags. A private `_design` helper also collided
with two same-named helpers elsewhere in the package and was renamed `_model_matrix`.

### Verified

19 tests in `tests/test_diagnostic_plots.py`. API conventions: 38 findings, 38 allowed, 0 to fix.

---

## [0.3.43] - 2026-11-21

### Changed — e-class function wrappers are deprecated (R-N5)

The five thin function wrappers named by the convention now emit a `DeprecationWarning`
pointing at their equivalent class entry point:

| deprecated function | use instead |
|---|---|
| `newey_west()` | `Newey.from_formula()` |
| `prais()` | `Prais.from_formula()` |
| `synth()` | `Synth.from_variables()` |
| `synth2()` | `Synth2.from_variables()` |
| `rd_robust()` | `RDRobust.from_variables()` |

They remain fully functional and numerically identical to the class path (verified for
`prais`, `rd_robust`, `synth`), so this is a one-release transition, not a removal.
`prais_winsten` is deliberately NOT deprecated: it is a low-level numeric solver
(ndarray in, tuple out) with no class equivalent. The GUIDE (en/zh) now shows class entry
points as the primary form and notes the deprecation.

Tests: `tests/test_eclass_deprecation.py` pins the warning (and the class alternative it names),
numeric equivalence, and the `prais_winsten` exemption. Full `pytest -q`:
**6766 passed, 21 skipped, 0 failed**.

---

## [0.3.42] - 2026-11-20

### Fixed — API manual now teaches the new names throughout

The 0.3.41 rename updated the API reference's structure (headings, prose keys, `__all__`
filtering) but left old Python names inside prose VALUES and source docstrings:
`ws.OLS(...)`, `ws.estat_hettest(...)`, `-> 'PanelOLS'` and "get a NeweyWestResult".
The documentation tests could not catch this because the old names are still valid deprecated
aliases, so the examples ran successfully.

Both layers are now rewritten to the new primary names and the manual was regenerated
(305/305 prose coverage). Deliberately preserved: Stata command strings (`**Stata:** xtset`,
`varstable, graph`), statistical terms (pooled OLS), the `ESTAT_KEEP` method names
(`estat_vce`, `estat_moran`, ...), and linearmodels' backend class `PanelOLS`.

README/GUIDE (en and zh) were already fully synced in 0.3.41 and are unchanged here.

Full `pytest -q`: **6764 passed, 23 skipped, 0 failed**.

---

## [0.3.41] - 2026-11-20

### Changed — the naming convention is applied to the whole public API

All 136 entries of the machine-readable rename contract (`scripts/naming_map.py`) are now in
the source tree. Familiar Stata acronyms stay (`DID`, `IV`, `VAR`), cryptic prefixes expand
(`Xt -> Panel`, `Svy -> Survey`, `Teffects -> TreatmentEffects`), result classes take the plural
`*Results`, and the `estat_` prefix is kept while its suffix expands. `OLS -> Regress`,
`Varbasic -> VarBasic`, `IrFTable -> IrfTable`.

R-N5 compatibility: EVERY old public name remains importable as a direct alias with a
DeprecationWarning at import time; old estat method names resolve through
`StataResults.__getattr__`. Class aliases are the class itself, so `OLS.from_formula(...)` and
`isinstance(x, OLS)` still work. Aliases are removed in one release.

### Verification

Full `pytest -q`: **6764 passed, 23 skipped, 0 failed**. `check_naming.py` reports 136/136 done,
0 findings. The API reference was regenerated (305/305 prose coverage) and the documentation
guard suite passes. Special care was taken with third-party symbols: `linearmodels`' `PanelOLS`
/ `RandomEffects` and `statsmodels.api.OLS` keep their original names, as do Stata e() macros,
`.ado` paths and cov_type aliases.

---

## [0.3.40] - 2026-11-19

### Fixed — `var`'s `Sample:` line printed nanoseconds on a date axis

`VAR.summary()` built the sample label with `float(time_value)`. For a `datetime64` that
silently becomes NANOSECONDS SINCE 1970, so a quarterly fit printed

    Sample: -276220800000000000 thru 1009843200000000000          Number of obs = ...

19 digits, which also overflowed the 48-character field and pushed `Number of obs` off the
line. Nothing raised: every number below it was correct, only the label was wrong — and it was
wrong in a way that deleted the column beside it.

The label is now built by TYPE, not by casting. A `datetime64` axis is formatted per the
frequency inferred from its spacing, matching every `%t?` format Stata supports:

| spacing | label | | spacing | label |
|---|---|---|---|---|
| yearly | `1981` | | weekly | `1990w2` |
| quarterly | `1990q2` | | half-yearly | `1990h2` |
| monthly | `1990m2` | | daily | `02jan1990` |

Inferring is unavoidable — pandas stores no Stata format to read — so an axis whose spacing
matches nothing falls back to the calendar date, the one label that is true whatever the
spacing. A numeric axis keeps its number, fractional values included. Over-long labels are
truncated with an ellipsis rather than allowed to collide with `Number of obs`.

On macro_swatson.dta the whole six-line header is now BYTE-IDENTICAL to the live Stata output,
where previously 37 of 38 lines matched and this was the one difference.

### Verified

17 tests in `tests/test_var_sample_labels.py`: all six frequencies against live `tsset` labels,
the nanosecond regression itself, the right-column survival, truncation, the numeric and
fractional axes, and the no-axis fallback. Five mutations were run against them — restoring the
`float` cast, labelling every frequency as a year, the half-yearly/weekly ordering trap, dropping
the truncation guard, and rounding a fractional axis — and all five were caught.

---

## [0.3.39] - 2026-11-18

### Added — `irf_graph()`, the figures `irf graph` draws

Stata writes it as a subcommand plus a statistic: `irf graph oirf`. `ws.irf_graph(fit, statistic=...)`
draws the same figure — one subgraph per (impulse, response) combination, with the asymptotic band:

```python
fit = ws.VAR(df[["dinf", "unem"]], lags=2).fit()
ws.irf_graph(fit, statistic="oirf")                     # all four pairs
ws.irf_graph(fit, statistic="oirf", impulse="unem", response="dinf")   # one panel
ws.irf_graph(fit, statistic="fevd", periods=12)         # variance decomposition
```

`ws.irf_series(...)` returns the same numbers without drawing, shaped `(step, response, impulse)`.

### Five statistics are defined after `var`; five are not

`_irf_stats.ihlp` lists ten. After a plain `var`, only `irf`, `oirf`, `cirf`, `coirf` and `fevd`
produce numbers — measured, not assumed. `irf table dm`, `cdm`, `sirf` and `sfevd` print `.` in
**every cell**, because `dm`/`cdm` belong to the ARDL/ECM family and the structural pair needs an
`svar` decomposition. They raise here, naming that model, rather than plotting zeros.

### Three traps that were measured rather than guessed

**`coirf` is not statsmodels' `orth_cum_effects`.** Cumulating the orthogonalised responses
reproduces Stata to `4.8e-07`; the attribute statsmodels offers gives `.008323` where Stata prints
`.008195` at step 4 — `2.1e-04` out, larger than every printed digit.

**FEVD's array is `(response, step, impulse)` and starts at step 1.** The permutation that
reproduces Stata is `(1, 0, 2)`, and Stata's all-zero step 0 has to be prepended.
The plausible-looking `(1, 2, 0)` swaps `.121271` with `.002094` — an error of `1.2e-01` that still
reads as a normal variance share.

**statsmodels' `IRAnalysis` carries no names at all** (and `model.endog_names` is `None`), so reading
equation names off it silently yields `['y1','y2']`: the panels are mislabelled and `impulse="unem"`
raises while every number stays correct. Names come from the caller's `VARResults.names`.

### Also: the whole `irf` graph family, `lstep()`/`ustep()`, and saving

All three layout commands are implemented. They differ ONLY in arrangement, which is why they are
easy to confuse:

| command | a "spec" becomes | figure |
|---|---|---|
| `irf_graph()` | one panel | every combination side by side |
| `irf_ograph()` | one line | several series overlaid on one axis |
| `irf_cgraph()` | one panel | several specs combined as subgraphs |

`irf ograph` takes Stata's `(impulse response statistic)` triples via `ographs=`; `irf cgraph` takes
them via `specs=`, and a spec may itself carry a list of statistics, which then share that panel.
Both reuse `irf_graph`'s five-statistic gate, so `dm`/`cdm`/`sirf`/`csirf`/`sfevd` raise rather than
plotting zeros.

Every drawing call accepts `save=` (Stata's `isaving()`). With `individual=True` the panels get
NUMBERED files — `iname(stub)`'s behaviour — because writing them all to one path would leave only
the last on disk, which looks like success until somebody opens it.

`lstep()` / `ustep()` trim the REPORTED step range. The series is still computed over the full
horizon first, so a cumulative statistic keeps the sum it would have had; trimming before computing
would silently restart the accumulation.

### Verified

63 tests in `tests/test_irf_graph.py`, pinning all five statistics against a live capture at steps
0..4 (each within `5e-6`, the printed-precision limit), the single index convention, the Cholesky
impact zeros, the FEVD zero step, panel titles, `noci`, `individual=`, `level=`, and every refusal.
Six mutations were run against these guards — coirf via `orth_cum_effects`, the wrong FEVD
permutation, a dropped zero step, names read from the analysis, refusals disabled, and `noci`
ignored — and all six were caught. `irf_ograph` goes through the same statistic gate. Registry entry added (`irf graph`, E3; 101 entries / 58 E3) and
the coverage audit reports `UNACCOUNTED FOR: 0`.

---

## [0.3.38] - 2026-11-18

### Added — `var_stable(...).plot()`, the figure Stata's `var_stable, graph` draws

`var_stable, graph` is not a time-series plot. `varstable_w2.ado` hands the option to
`_vec_grcroots.ado`, which draws the eigenvalues of the COMPANION matrix in the complex plane —
real part on x, imaginary part on y — over a unit circle, titled `Roots of the companion matrix`.
`plot()` is that figure:

```python
fit = ws.VAR(df[["dinf", "unem"]], lags=2).fit()
ws.var_stable(fit).plot()                   # circle + one point per root
ws.var_stable(fit).plot(labels=True)        # annotate with the modulus  (Stata's `modlabel`)
ws.var_stable(fit).plot(labels="distance")  # 1 - |eigenvalue|           (Stata's `dlabel`)
```

Three details are load-bearing and each is pinned by a test:

* **THE POINTS ARE THE COMPANION MATRIX'S SPECTRUM.** A bivariate VAR(2) contributes FOUR points
  (`lags * equations`), not one per equation. Drawing the per-equation coefficient eigenvalues would
  show half the spectrum while looking entirely plausible.
* **THE UNSTABLE ROOT MUST STAY VISIBLE.** Stata pins both axes to `range(-1 1)`, which clips a root
  at 1.08 in half — the very case the figure exists to show. The limits here grow to include the
  outermost root, and labels are placed on the INWARD side near the edge so they are not cut off.
* **NEAR-COINCIDENT ROOTS ARE THE NORMAL CASE.** On the reference fit the two real roots are
  `.82182` and `.7970223` — 0.025 apart, both at angle 0 — so labels placed on the same ray printed
  on top of each other. They are stacked vertically now; a purely radial offset was not enough
  because the angles are identical.

Options: `ax=`, `figsize=`, `labels=` (`True` / `"distance"` / a format string), `title=`, `grid=`,
`unit_circle=False`, and any other keyword goes to `Axes.scatter`. `matplotlib` is imported inside
the method, so plotting stays an optional dependency (`pip install "westata[plot]"`), matching
`irf_table().plot()`.

### Verified

24 tests in `tests/test_varstable_plot.py`. Four mutations were run against them — drawing the
modulus instead of the complex point, skipping the unit circle, dropping the collision handling, and
pinning the axes to Stata's `-1..1` — and all four were caught, so the guards are not vacuous. Full
`pytest -q`: 6679 passed, 21 skipped, 0 failed.

---

## [0.3.37] - 2026-11-18

### Fixed — `varbasic` took its lag on ROW POSITION, not on the time axis

`varbasic` shifted lag blocks by row index (`block[lag:] = raw[:-lag]`), which is equivalent to
Stata's `tsset` only when the time axis has no hole. With an interior gap it keeps one row too many
**and pairs it with the wrong period**. Measured on `gdp_china.dta` with `year == 1989` dropped:

| | Sample line | N | `L1` |
|---|---|---|---|
| Stata | `Sample: 1980 thru 2013, but with a gap` | 32 | `.5016988` |
| before | `Sample: 1980 thru 2013` | **33** | 1990 paired with **1988** |
| after | byte-identical to Stata | **32** | `.5016988` |

The 33rd row was not a spare observation: it put 1990 next to 1988, a different year. Stata's own
`e(sample)` confirms the mechanism — `levelsof year if e(sample)` is `1980..1988` then `1991..2013`,
so **1990 is absent** because its `L1` is the removed 1989. Every criterion moved with it: `ll`
84.2783, `AIC` -5.142394, `SBIC` -5.050785, `FPE` .0003422 now all reproduce Stata.

The `Sample:` line is now built from the rows that actually entered — it used to be computed as "the
first row after `max(lags)` in the frame", which described a sample the numbers below it had not
used. Stata's `, but with a gap` suffix is reproduced at the END of the line; it describes the AXIS,
so it appears even when no row was dropped because of a gap.

### Fixed — `time` silently refused to be honoured

`varbasic(..., time="nope")` did not raise: it fell back to `Sample: (not recorded)`, which is
indistinguishable from deliberately omitting the argument and leaves the caller believing a time axis
was applied. A `time` that does not name a column now raises and lists the available columns. Two
more axis defects are refused the way `tsset` refuses them: a time column containing missing values,
and duplicate periods.

### Verified

13 tests in `tests/test_varbasic_time_axis.py`, pinning each cell of the table above, the
mechanism stated as facts about the retained years rather than only the count, the
byte-identical Sample line, and all four refusals. `time` remains optional: omitting it
changes no number, only the Sample line.

---

## [0.3.36] - 2026-11-18

### Added — every `var` option Stata actually has

`exog()`, `noconstant`, `dfk`, `small` and `level()`. **Ten command shapes are byte-identical to
Stata**, including the combinations:

| command | result |
|---|---|
| `var a b, lags(1/2)` | ✅ |
| `var a b, lags(1/2) exog(x)` | ✅ |
| `var a b, lags(1/2) noconstant` | ✅ |
| `var a b, lags(1/2) small` | ✅ |
| `var a b, lags(1/2) dfk` | ✅ |
| `var a b, lags(1/2) level(99)` | ✅ |
| `var a b, lags(1/2) exog(x) small` | ✅ |
| `var a b, lags(1/2) exog(x) dfk` | ✅ |
| `var a b, lags(1/2) exog(x) dfk level(99)` | ✅ |
| `var a b, lags(1/2) exog(x x2)` | ✅ |

```python
ws.VAR(values, lags=2, exog=frame[["x"]], trend="n").fit().summary(
    small=True, dfk=True, level=0.99
)
```

### The option list was PROBED, not recalled

Stata 19.5 accepts `lags()`, `exog()`, `noconstant`, `dfk`, `small` and `level()` on `var`. It
**rejects** `nobalc`, `noback`, `noprint`, `nofootnote`, `noheader`, `novce`, `ml`, `mle`, `tmin()`
and `tmax()` with `r(198)`, so none of those appear in the signature.

### Four corrections that had to be measured

**`dfk` moves only the standard errors.** The log likelihood and every criterion are identical with
and without it; `_se[a:L1.a]` goes `.0747464364` → `.0758188934`, a ratio of exactly
`sqrt(N/(N-k))`. The equation Wald statistic shrinks by `(N-k)/N`: `51.38465` → `49.94126`.

**`small` divides the Wald statistic by the non-constant coefficients.** `lags*neqs`, plus any
exogenous columns — so `exog(x)` makes the divisor **5** where a plain fit uses 4. The reference
distribution also switches from normal to Student t (`.159` becomes `.161` on one row).

**`level` takes a FRACTION, not a percentage.** Stata writes `level(99)`; this package's R3.3
requires `0.95`/`0.99`, so `summary(level=0.99)` reproduces `var ..., level(99)`. The printed
label is still `[99% conf. interval]`.

**`noconstant` switches R-squared to the UNCENTRED denominator.** It reports `.2401/.1972` where the
centred formula gives `.2146/.1690`, i.e. `1 - rss/sum(y²)`.

**The exogenous columns belong in `k_per_equation`.** That count drives `ml_factor`, and therefore
`e(Sigma)`, `e(detsig)` and every Wald statistic. Leaving them out reported `.6929486` where Stata
prints `.6849608`, and `.6929` again on `Det(Sigma_ml)`. A second copy of the same assumption lived
in `det_sigma`, which hard-coded `2*k_ar+1` — correct only for two variables and no exogenous column.

### Layout details found by comparing

* the exogenous row prints as `x |` with **no group heading and no trailing blank line**, unlike a
  lag group;
* `noconstant` prints no `_cons` row *and* no blank line in front of it;
* the parameter layout puts the exogenous block after the trend and **before** the lag blocks, so
  the lag offset is `k_trend + n_exog` — omitting it printed `.07617` where Stata prints `.5161514`;
* `small`'s header ends are `[19, 24, 34, 43, 52, 64]`, one column left of the chi2 header's.

### Fixed while measuring

`VECMResults.summary`'s coefficient header had been split across two list elements by an earlier
edit, printing as two lines instead of one. `tests/test_vecm_coefficient_table.py` caught it.

### Verified

19 tests in `tests/test_var_options.py`, ten of them parametric over every option combination and
each compared against a live Stata run.

---

## [0.3.35] - 2026-11-17

### Added — `var_select_order`'s configuration options

`var_lmar`, `var_stable`, `var_wle`, `var_granger` and the `irf` suite were already implemented and
already byte-identical to Stata. `var_select_order` was the one with gaps, and it now takes the options Stata
actually accepts:

```python
ws.var_select_order(values, names=["a", "b"], maxlag=3, exog=frame[["x"]], constant=False)
```

Five shapes are byte-identical to Stata, including the two combinations:

| command | result |
|---|---|
| `var_select_order a b, maxlag(3)` | ✅ |
| `var_select_order a b, maxlag(3) exog(x)` | ✅ |
| `var_select_order a b, maxlag(3) noconstant` | ✅ |
| `var_select_order a b, maxlag(2) exog(x) noconstant` | ✅ |
| `var_select_order a b, maxlag(4)` | ✅ |

### The option list was PROBED, not recalled

Stata 19.5 accepts `maxlag()`, `exog()`, `sep()` and `constant`; it **rejects** `noforsc`, `dots` and
`dfk` with `r(198)`. Those three are deliberately absent from the signature rather than accepted and
ignored. `sep()` only spaces the printed block and changes no number, so it is not modelled.

### Two lag-0 rules that only the `noconstant` captures revealed

* The lag-0 row disappears **only when there is nothing to regress on** — no constant AND no
  exogenous variables. `var_select_order a b, noconstant` starts at lag 1, but
  `var_select_order a b, exog(x) noconstant` still prints lag 0 because `x` is a regressor.
* When it does disappear, the first printed row still carries `.` in the **LR and p** columns, with
  `df` showing the equation count (`equations²`, not `equations`). The p field is right-aligned to
  column 38 — a start-anchored column put the dot four places early, visible only on that row.

### A note on the comparison fixture

The first attempt used a bivariate series derived from `gdp_china.dta`. Its third lag is degenerate
(`det(Sigma)` around `1e-22`), and **Stata's own table jumped by a factor of six between lag 2 and
lag 3** there. That is a property of the data, not of either implementation, so the regression tests
generate a well-behaved VAR(2) process instead.

### Verified

13 tests in `tests/test_var_postestimation_options.py`, every one comparing against a live Stata run.

---

## [0.3.34] - 2026-11-17

### Fixed — the core `var` command's summary, and a missing `from_formula`

`VAR` already estimated correctly: the coefficient table, the log likelihood and every Wald
statistic matched Stata before this round. What was wrong was the wrapping, and the summary had four
formatting defects plus a convention gap.

The whole block is now byte-identical to Stata — **39 lines, no differences** — for a bivariate
system:

```
Sample: 1982 thru 2013                          Number of obs     =         32
Log likelihood =   210.1459                     AIC               =  -12.50912
FPE            =   1.27e-08                     HQIC              =  -12.35729
Det(Sigma_ml)  =   6.78e-09                     SBIC              =  -12.05108

Equation           Parms      RMSE     R-sq      chi2     P>chi2
----------------------------------------------------------------
dlny                  5     .019038   0.4624   27.52616   0.0000
dlny2                 5     .005147   0.8542   187.5133   0.0000
```

| defect | what it was | what it is |
|---|---|---|
| `Sample:` | printed row indices, `3 thru 34` | prints the `tsset` values, `1982 thru 2013` |
| `FPE` / `Det(Sigma_ml)` | `1.272482e-08` | `1.27e-08` — `%.2e` below `1e-5` |
| per-equation `RMSE` | seven digits below one, `.0190378` | `.019038` |
| block ending | no trailing blank line | one, as Stata prints |

The `RMSE` rule needed BOTH halves and neither alone works: `|x| >= 1` takes six significant figures
(`1.002543` → `1.00254`) while `|x| < 1` takes six decimals with trailing zeros trimmed
(`.019037756` → `.019038`).

### Added — `VAR.from_formula`

`VAR` was the only estimator class without it, which R3.2 requires of every model:

```python
ws.VAR.from_formula("df = ~ lny + dlny", frame, lags=2).fit()
```

The left side is a placeholder naming the endogenous set — `df`, `y` or `.` — and anything else must
list exactly the same variables. `subset=` follows R3.4 and is applied as `data.loc[subset]` before
estimation.

The time axis is **never inferred from a column name**. Pass `time=` to the constructor for
`Sample: 1982 thru 2013`; without it the summary falls back to row indices rather than silently
attaching the wrong axis.

### Verified

14 tests in `tests/test_var_core_command.py`, one of which runs `var dlny dlny2, lags(1/2)` in live
Stata and compares all 39 lines. The `var`/`vecm`/`irf` suites (934 tests) still pass.

---

## [0.3.33] - 2026-11-17

### Added — `ws.irf_table(res).plot()`

Draws the impulse responses the way Stata's `irf graph` does: one panel per (impulse, response) pair,
with the delta-method band filled behind the path.

```python
fit = ws.varbasic(frame, "dlny", lags=1, time="t")
ws.irf_table(fit).plot()                 # the single pair irf_table prints
ws.irf_table(fit, all=True).plot()       # every combination, one panel each
```

`irf_table` gained `all=` for the second form. Arguments: `ax=`, `show_ci=False`, `markers=True`,
`grid=False`, `figsize=`, plus anything else forwarded to `Axes.plot`.

`matplotlib` is imported **inside** the method, so it is not a new required dependency — the same
treatment `arch` already gets. It ships as the `plot` extra:

```
pip install "westata[plot]"
```

Without it, `.plot()` raises an `ImportError` that names that extra.

### Fixed — the IRF was wrong for a VAR(p) with p > 1

Plotting exposed it immediately: the response was a staircase with zeros on every second step, which
an AR(2) never produces. Two separate defects:

**The companion matrix held one block.** `_companion` returned ``A1.T`` whatever `p` was, i.e. a VAR(1)
in disguise. A VAR(2) then reported `.594687` at step 2 where Stata reports `.145969`. The real
recursion is ``s[h] = A1 s[h-1] + A2 s[h-2] + ...``, and the companion now carries the whole stack with
the identity shifts below.

**`lags=p` and `lags=(1, 2)` are not the same thing.** Both are legitimate and they differ:

| command | blocks | response |
|---|---|---|
| `lags(2)` | 1 | `1, 0, -.033241, 0, .001105, 0` |
| `lags(1 2)` (also the bare default) | 2 | `1, .780014, .156881, -.22984, ...` |

A lone lag `p` is a p-period recurrence, so the intermediate horizons really are zero; consecutive
lags follow the ordinary VAR(p) recursion. The result object now stores the argument verbatim as
`lag_orders` (with `lags` keeping the block count), because the block count alone cannot tell the two
apart — that ambiguity is what made the first fix wrong.

### Verified

Six command forms are byte-identical to Stata's `irf table irf`, including the bare `varbasic dlny,
irf` whose default is `lags(1 2)`. 16 new tests in `tests/test_irf_plot.py`.

While measuring the table format, the number rule turned out to be: **six decimals with trailing zeros
trimmed, capped at seven characters (eight when negative)** — beyond the cap a decimal place is
dropped. That is why `1.0835279` prints as `1.08353`.

---

## [0.3.32] - 2026-11-17

### Fixed — `varbasic` was missing its coefficient table

`varbasic` prints two blocks: the summary, then a coefficient table per equation. Only the summary
was being produced, so the half the screenshot showed was absent entirely:

```
------------------------------------------------------------------------------
        dlny | Coefficient  Std. err.      z    P>|z|     [95% conf. interval]
-------------+----------------------------------------------------------------
dlny         |
        dlny |
         L1. |   .5362727   .1468267     3.65   0.000     .2484976    .8240478
             |
       _cons |   .0437698   .0143197     3.06   0.002     .0157037     .071836
------------------------------------------------------------------------------
```

The whole block is now byte-identical to Stata for the command in the screenshot and for
`lags(2)`/`lags(3)` on the full sample.

### Ordering facts that are easy to get backwards

| fact | consequence |
|---|---|
| the table prints **lags first, `_cons` last** | the design stores the constant first, so the rows must be reordered for display |
| the regressor label is **`L1.`**, not `L1.dlny` | the name to look for is the lag marker, not the series |
| the equation name appears **twice** (`dlny         \|` then `        dlny \|`) | the second is the regressor group, and it appears even for a one-variable VAR |

Detecting the constant by the literal string `"L1."` broke the `lags(2)` case, whose label is `L2.`;
the check now looks for `_cons` at the end of the name list.

### Number formats, all measured

| column | rule |
|---|---|
| coefficients | seven decimals, leading zero dropped, trailing zeros trimmed (`.5362727`, `.071836`) |
| HQIC / SBIC | trailing zeros dropped — `-4.41417`, not `-4.414170` |
| equation chi2 | **seven significant figures** — `13.34017` and `.0364487` both, which no fixed decimal count reproduces |
| equation RMSE | six decimals with the leading zero dropped — `.021471`, `.02546` |
| `FPE` / `Det(Sigma_ml)` | leading zero dropped — `.0004889` |

### Verified

11 tests in `tests/test_varbasic_coefficient_table.py`, one of which runs `varbasic` in live Stata and
compares the whole 22-line block. The full `varbasic` suite is 61 tests.

### Deliberately still different

A head-cutting `subset` keeps one fewer observation than Stata, per the R3.4 decision recorded in
0.3.31: `if year>=1990` gives N=23 here and N=24 in Stata. Tail cuts match exactly.

---

## [0.3.31] - 2026-11-17

### Fixed — `varbasic` now follows the package conventions

Two rules were being broken, both found by reading `docs/API_CONVENTIONS.md` rather than by a test.

**R2.3 — the DataFrame parameter is `data`.** It was `series`, which is not a spelling this package
uses anywhere else.

```python
ws.varbasic(data, "dlny", lags=1, time="year")          # now
```

**R3.4 — `subset=` must equal `data.loc[subset]`.** The previous version deliberately did the
opposite: it built the lag over the complete time axis and only then filtered, which made `subset=`
disagree with pre-filtering the frame. That reproduced Stata's head-cut behaviour, and the decision
here is to **not** reproduce it — sample selection belongs to pandas:

| `if year>=1985` | N | response at step 1 |
|---|---|---|
| Stata | 29 | `.528017` |
| westata (slice or `subset=`) | 28 | `.502390` |

`subset` is now applied as `data.loc[subset]` before any estimation, so the two paths cannot differ.
Cutting the tail (`year<2013`) matches Stata either way.

### Also fixed: a coverage gap that made the compliance tests look green

`varbasic` was not in `test_subset_is_uniform.py`'s `BUILDERS`, so its 26 tests passed without
covering this estimator at all. It is now included, and passes (29 tests, up from 26).

To make that possible `IrfResult` gained the three handles every other fit exposes — `params`, `bse`
and `e` (`e["N"]`, `e["ll"]`, ...) — which is what R4 asks of a result object and what the uniformity
tests compare. `IrfResult` is exempted from R4.2 for the same reason `VARResults` already is: it is a
multi-equation container, its interval surface is the IRF table rather than `conf_int`, and there is
no single-equation `rsquared`/`df_model` to report. The documented baseline moves 28 → 29 accordingly.

### Verified

`tests/test_subset_is_uniform.py` (29), `tests/test_varbasic_irf.py`, and
`tests/test_varbasic_subset_convention.py` all pass; the API checker reports **29 findings, 29 allowed,
0 to fix**. GUIDE.md and GUIDE.zh-CN.md now state the 28-versus-29 difference openly instead of
presenting the Stata figure as the target.

---

## [0.3.30] - 2026-11-17

### Changed — `varbasic` takes `subset=`, not `keep=`

The `if` condition now uses the spelling the rest of the package already had:

```python
# before: the frame had to be named twice
ws.varbasic(frame, "dlny", lags=1, time="year", keep=frame["year"] < 2013)

# now: one frame, one mask
ws.varbasic(frame, "dlny", lags=1, time="year", subset=frame["year"] < 2013)
```

`subset=` is what `Regress`, `Logit`, `Poisson`, `RegressHighDimFixedEffects` and `DIDRegress` all take, so `keep=` was a
reinvention that made callers repeat themselves. `hdfe.py` already documented why the mask matters
rather than a pre-sliced frame:

> Filtering the frame by hand instead would work numerically but loses the distinction between the
> frame and the sample.

That distinction is not cosmetic for a VAR: the lag must be built over the complete time axis
(`_qsur.ado:54`) and only then restricted. Slicing first turns the first retained observation's
regressor into a missing value:

| construction | L1 | N |
|---|---|---|
| `subset=year>=1985` on the full frame | `.528017` | 29 |
| the frame sliced to `year>=1985` first | `.502390` | 28 |

No number changed as a result of the rename; `year<2013` still gives N=33 and the same response path.

### Verified

8 new tests in `tests/test_varbasic_subset_convention.py` pin the shared spelling, that the frame is
named only once, and the mask-versus-slice behaviour above. GUIDE.md and GUIDE.zh-CN.md now show
`subset=` in both the prose and the runnable snippet; API prose coverage 298/298.

---

## [0.3.29] - 2026-11-16

### Added — `varbasic` and `irf table`

Stata's VAR estimation that registers an impulse-response function, plus the second command that
reveals it:

```python
frame["lny"] = np.log(frame["y"])
frame["dlny"] = frame["lny"].diff()

fit = ws.varbasic(frame, "dlny", lags=1, time="year", keep=frame["year"] < 2013)
print(fit)                 # the estimation block
print(ws.irf_table(fit))   # the responses
```

```
    Step |      irf       Lower       Upper
---------+-----------------------------------
       0 |        1           1           1
       1 |  .536273     .248498     .824048
       2 |  .287588    -.021063      .59624
       3 |  .154226    -.094057     .402508
       8 |   .00684    -.022525     .036206
```

The block is byte-identical to Stata for the command above and for `lags(2)`, `lags(3)`, and two
other `if` conditions.

### Two behaviours that surprise, both measured

| fact | consequence |
|---|---|
| `varbasic ..., irf` prints **only** the estimation block | the responses are registered in `r()` but shown by `irf table irf`, so `irf_table` is a separate call |
| `lags(p)` keeps **only** lag p, not `1..p` | `lags(2)` has two coefficients (`L2`, `_cons`), and its response is exactly zero on every odd step |

`varbasic.ado:47` passes its `lags()` straight to `var`, which is why `lags(2)` means `var ..., lags(2)`.

### Five details that needed measurement

| detail | what it actually is |
|---|---|
| covariance normalisation | `/T`, not `/(T-k)`. `/(T-k)` gives `se = 0.1514890` against Stata's `0.1468267` |
| shock scale | a **unit** shock (step 0 is exactly 1); multiplying by the Cholesky factor gives `.0208` |
| information criteria | the parameter count is the VAR's own coefficient count (2 here), not `k*rows + k(k+1)/2`. The wrong count gave AIC `-4.724918` instead of `-4.78552445` |
| FPE | `det(Sigma) * (N+k)/(N-k)`, not `* (N+k)/N` |
| number format | Stata's `%10.0g`: below `1e-5` the format switches to science (`1.2e-06`) |

### `if` conditions: the lag is built before the filter

`_qsur.ado:54` marks out `l(lags).(varlist)` over the **whole** sample, then restricts. Passing a
pre-filtered frame instead turns the first retained observation's regressor into a missing value:

| construction | L1 | N |
|---|---|---|
| lag on the pre-filtered frame | `.502390` | 28 |
| lag on the full sample (Stata) | `.528017` | 29 |

Hence `keep=` takes a mask over the **full** frame rather than expecting the caller to slice first.

### API

`VarBasic(...).fit()` is the class form required by R2.7; `varbasic(...)` remains a thin wrapper.
`keep` is a boolean mask over the full frame.

### Verified

11 new tests in `tests/test_varbasic_irf.py`, one of which runs `irf table irf` in live Stata and
compares all 20 lines byte for byte. GUIDE.md and GUIDE.zh-CN.md gained a section on the two
commands; API prose coverage is 298/298.

---

## [0.3.28] - 2026-11-16

### Fixed — `corrgram`'s block framing

`corrgram` was already available as `ws.estat_correlogram`, and its table body was byte-identical to
Stata: every AC/PAC/Q/Prob>Q value, both bar charts, all 79-column lines. What differed was the
**framing** — where the block starts and ends. That is invisible when reading the output and only
shows up when it is diffed against a real Stata log.

Both shapes, measured from StataNow 19.5:

| no gap | one interior gap |
|---|---|
| `''` | `'(note: time series has 1 gap)'` |
| `'            -1  0  1 ...'` | `''` |
| `' LAG    AC   PAC ...'` | `'            -1  0  1 ...'` |
| `'---...'` | `' LAG    AC   PAC ...'` |
| *(rows)* | `'---...'` |
| `''` | *(rows)* |
| | `''` |

So the block opens with a blank line when there is no gap; with a gap the note comes **first** and the
blank sits between the note and the scale row. A single blank closes it either way.

Both are now reproduced exactly — 13 lines byte-identical without a gap, 8 with one:

```python
fit = ws.Regress.from_formula("y ~ 1", frame).fit()
print(ws.estat_correlogram(fit, lags=8, time="t"))
```

### Verified

8 new guards in `tests/test_corrgram_framing.py`, two of which run the equivalent command in live
Stata and compare the whole block line by line (with and without a gap).

Full suite **6508 passed, 21 skipped**.

### Known degenerate case, not papered over

A perfectly linear series makes the lag-1 partial autocorrelation hit exactly `1.0`, where Stata
prints `.`. That is a property of the data rather than of the layout, so the gapped fixture uses
random values; the degenerate case is recorded here rather than silently matched.

---

## [0.3.27] - 2026-11-16

### Added — `estat ovtest, rhs` reports an exact tie in the auxiliary design

When a regressor is an exact polynomial of another -- `exper2 = exper^2` beside `exper`, as in
a Mincer wage equation -- the auxiliary regression contains two columns that are the same
direction, so the number of omitted columns depends on the order the columns are swept.
`OvTestResult` now carries an `ambiguous` flag, and the printed block says so:

```text
warning: the auxiliary design contains an exact tie between two columns, so which one is
omitted depends on column order; Stata's df may differ.
```

The numbers are still the ones this design yields; the flag exists so a reader is not misled
when they differ from Stata's. Ordinary models never trip it.

**What is known, and what is not.** Measured on StataNow 19.5: with Stata's internal column
reordering disabled (`set tol r 0`) its output matches this package's exactly. With the
reordering on, which column Stata omits cannot be predicted from the design. The choice
depends on variable STORAGE PRECISION as well: on one dataset the six generated powers were
`float` when created in memory and `double` when read from a `.dta` file, and `recast double`
alone moved Stata from `df = 8, F = 3525.13` to `df = 7, F = 1.06` on identical numbers.
Given a fixed dataset Stata is deterministic (six consecutive runs, identical output).

Eleven rounds of measurement excluded exact per-column correlation, cumulative sweeps at every
tolerance, pivoted QR with and without the constant, greedy diagonal elimination, backward
elimination, and seven column orderings in both directions. All produce a valid maximal
independent set -- just not Stata's. `_regress` is a compiled built-in with no `.ado` or `.mo`
source, so its selection rule is not readable from outside. Reproducing it would need
StataCorp's implementation.

Diffed against the published 0.3.26, which was packaged before this work landed and therefore
does not carry the flag.

---

## [0.3.26] - 2026-11-15

### Added — `panel_set`, `panel_describe` and `panel_summarize`

Stata's three panel-description commands, each reproducing the printed block character for
character:

```python
ws.panel_set(panel, entity="pid", time="year")
ws.panel_describe(panel, entity="pid", time="year")
ws.panel_summarize(panel, ["y", "k1"], entity="pid", time="year")
```

```
Panel variable: pid (strongly balanced)
 Time variable: year, 1970 to 1986
         Delta: 1 unit
```

```
     pid:  1, 2, ..., 48                                     n =         48
    year:  1970, 1971, ..., 1986                             T =         17
           Delta(year) = 1 unit
           Span(year)  = 17 periods
           (pid*year uniquely identifies each observation)

Distribution of T_i:   min      5%     25%       50%       75%     95%     max
                        17      17      17        17        17      17      17

     Freq.  Percent    Cum. |  Pattern
 ---------------------------+-------------------
       48    100.00  100.00 |  11111111111111111
 ---------------------------+-------------------
       48    100.00         |  XXXXXXXXXXXXXXXXX
```

```
Variable         |      Mean   Std. dev.       Min        Max |    Observations
-----------------+--------------------------------------------+----------------
y        overall |  61014.32    69973.9       4354     464550 |     N =     816
         between |             69484.36   5472.118   350056.9 |     n =      48
         within  |             12769.31  -25109.56   175507.4 |     T =      17
```

### Details that were measured, not assumed

Four of these were wrong on the first attempt and only character-level comparison settled them:

| detail | what it actually is |
|---|---|
| `panel_summarize` within sd | the plain sample sd of the deviations (`ddof=1`). Multiplying by `sqrt(T/(T-1))` — the rescaling used elsewhere — gives a different number |
| `panel_summarize` within min/max | the deviations **shifted back by the grand mean**; the raw deviations span `-86123.88 .. 114493.12` where Stata prints `-25109.56 .. 175507.4` |
| `panel_summarize` numbers | **seven** significant figures with the leading zero dropped |
| `panel_summarize` row label | **left**-aligned in 8 columns, which is why `within` carries two trailing spaces and `between` one |
| `panel_describe` pattern rule | `max(9, span + 2)` dashes — measured across spans 4, 5 and 17 |
| `panel_set` gap | a hole **inside one entity's range**, not inside the union of observed periods. A panel where one entity covers `1..5` and another skips `3` still prints `, but with a gap` |

### API-rule compliance

`panel_set` / `panel_describe` / `panel_summarize` are **r-class descriptions**, not estimation commands: they store no
coefficient vector, so they are registered alongside `panel_serial` in the R2.7 allow-list rather than
given an empty `.from_formula().fit()` shell. Their three result classes are exported at the package
root so callers can name the type they receive (R5.2).

### Verified

18 new tests in `tests/test_panel_description.py`, two of them comparing the whole printed block line
by line against captured Stata output. Full suite **6519 passed, 21 skipped**.

---

## [0.3.25] - 2026-11-15

### Fixed — `xtreg, re`'s `e(rmse)` came from the wrong regression

`e(rmse)` reported `9472.93` where Stata gives `9570.04` — a 1.01% gap open since 0.3.20 and recorded
in `error.md` #34. Three earlier rounds of formula-guessing had all failed.

`xtreg_re.ado:277-299` shows what Stata actually does:

```stata
by ivar: replace x = x - thetav*x[_N] if !dup     // x[_N] is the group MEAN row
drop if dup
gen double cons = 1 - thetav
_regress varlist cons, hascons
scalar rmse = e(rmse)
```

The reported `rmse` is therefore the rmse of a regression on **quasi-demeaned data over the full
expanded design — year dummies included** — not of the random-effects model's own residuals.

Two details sent every earlier attempt down the wrong path:

* **Omitting the year dummies** yields `10096.69`. Only the continuous regressors were being demeaned.
* **`hascons`** keeps the `cons = 1 - theta` column without adding a separate intercept, so the rank
  and the divisor are `799`, not the `798` a naive count suggests.

Replaying that regression inside Stata reproduces the value exactly: `rss = 73085290324.19` over
`df = 798`, `rmse = 9570.0353629102`.

| model | westata | Stata |
|---|---|---|
| `xtreg, re` (`y ~ k1 + C(year)`) | `9570.0353629102` | `9570.0353629102` |
| `xtreg, re` (`y ~ k1 + k2`) | `5820.737960` | `5820.7379599524` |
| `xtreg, fe` (`y ~ k1 + k2`) | `5035.635661` | `5035.6356610104` |
| `xtreg, be` (`y ~ k1 + k2`) | `8206.966424` | `8206.9664237721` |

`fe` and `be` keep their own formulas, unchanged.

### The method that worked

Earlier rounds compared **formulas**. This round replayed the **data transformation** inside Stata and
read its own intermediates (`ereturn list`, `e(rss)`, `e(df_r)`), which located the answer on the first
replay. Recorded in `error.md` #34 as the general rule: when a number disagrees, reproduce the data
flow before trying another formula.

### Verified

Full suite **6480 passed, 21 skipped, 0 failed** — the first fully green run. 7 new guards in
`tests/test_xtreg_re_rmse_source.py`.

---

## [0.3.24] - 2026-11-15

### Fixed — `xtreg, mle` prints `rho`'s confidence interval

`rho` carried its estimate and standard error but no interval, while Stata prints four numbers:

```
         rho |   .8028448   .0486812                      .6942946    .8840722
```

The renderer's own comment recorded why it had been left out: the bounds sit **2.23 standard errors
below** the estimate and only **1.67 above**, so a symmetric interval is impossible, and log, logit,
atanh and Fieller had all been tried without reproducing them.

The missing piece was the scale, and `xtreg_ml.ado:329-332` says so directly:

```stata
est hidden local diparm3 sigma_u sigma_e, label(rho)                       /*
    */ func(@1^2/(@1^2+@2^2))                                             /*
    */ der( 2*@1*(@2/(@1^2+@2^2))^2 -2*@2*(@1/(@1^2+@2^2))^2 )            /*
    */ ci(probit)
```

Two consequences, and both are required:

* `rho` is a delta-method function of **both** variance components, evaluated at `(sigma_u, sigma_e)`
  with their 2×2 covariance — computing it from `se(rho)` alone drops the covariance term and cannot
  work.
* `ci(probit)` builds the z-interval on `Φ⁻¹(rho)` and maps it back through `Φ`. That is what produces
  the asymmetry.

The bounds now reproduce Stata's `.6942946` / `.8840722` to the last printed digit.

`_ml_variance_row` gained a `link` argument (`"log"` for the two sigmas, `"probit"` for `rho`) and an
optional pair of ready-made bounds, so a caller with its own two-parameter transform can supply them
without reimplementing the column layout.

### Known remaining difference

`se(rho)` prints `.0486811` against Stata's `.0486812`. The cause is `sigma_u` differing in its ninth
significant digit (`0.21410935846590` against `0.21410936014325`), a convergence residual rather than
a formula difference. It is deliberately not papered over by loosening a tolerance.

### Verified

Full suite **6474 passed, 21 skipped, 1 failed** — the single failure being the known `xtreg, re`
`e(rmse)` gap recorded in `error.md` #34, which is out of scope here.

Five new guards in `tests/test_xtreg_mle_rho_interval.py`.

---

## [0.3.23] - 2026-11-15

### Added — `ws.panel_overid`, the Sargan-Hansen test of overidentifying restrictions

`panel_overid` is a user-written Stata command (Schaffer & Stillman, 2.1.8), not a base one. After
`xtreg ..., re` it re-estimates the same equation with the WITHIN DEVIATIONS of every regressor
added and tests those terms jointly to zero: a rejection means the random-effects estimator is
inconsistent and fixed effects is preferred.

```python
re_fit = ws.PanelRegressRE.from_formula(
    "ltvfo ~ ltlan + ltwlab + ltpow + ltfer + hrs + mci + ngca",
    df, entity="province", time="t",
).fit()
print(ws.panel_overid(re_fit))
```

```
Test of overidentifying restrictions: fixed vs random effects
Cross-section time-series model: xtreg re
Sargan-Hansen statistic  53.285  Chi-sq(7)    P-value = 0.0000
```

`r(j)` / `r(jdf)` / `r(jp)` are `statistic` / `df` / `pvalue`; `to_dict()` names them as Stata does.

Six cases were captured from live StataNow 19.5 and all reproduce:

| case | Stata `r(j)` | westata | agreement |
|---|---|---|---|
| full, conventional | 53.285084063390 | 53.285084063564 | 3.3e-12 rel |
| two regressors | 2.994819604664 | 2.994819604663 | 6.1e-13 abs |
| three regressors | 7.219781742362 | 7.219781742363 | 5.9e-13 abs |
| one regressor | 16.877356385723 | 16.877356385726 | 2.5e-12 abs |
| mci + ngca | 20.755766550808 | 20.755766550808 | 2.9e-13 abs |
| full, **robust** | 221.225019619060 | 221.225019608326 | 4.9e-11 rel |

**Two details are load-bearing, and both were measured rather than assumed.**

**1. The VCE follows the original fit.** `panel_overid.ado:178-181` mirrors `e(vcetype)` when it
refits, so the same equation gives `53.285` under the conventional VCE and `221.225` under
`cov_type="robust"`. That is a 4x difference: a version that always used the model-based VCE would
pass a "does it run" check while being wrong on every robust fit. `xtreg, re robust` is
`vce(cluster panelvar)` in this family, so the clustered sandwich carries Stata's
`G/(G-1)*(N-1)/(N-K)` factor.

**2. The auxiliary equation is quasi-demeaned at the ORIGINAL `e(theta)`.** Every added regressor
is a within deviation with an identically zero group mean, so it carries no between variation.
Re-estimating the variance components through `PanelRegressRE` therefore drifts `sigma_u` from
`.13324845` to `.09466035` and `theta` from `.81012778` to `.73537079`, landing **4.66 away** on the
statistic. Stata's own `panel_overid, noisily` prints the ORIGINAL `sigma_u`/`theta`, which is what the
fixed-theta GLS solve reproduces.

### Refused, not approximated

- `xtreg, fe` / `be` / `fd` — the ado itself refuses them at `:97-104`.
- `xtivreg` / `xtivreg2` / `xthtaylor` — these need `ivreg2` plus an instrument set this package does
  not record in the shape the ado reads.
- weighted fits — `panel_overid.ado:165-168` refuses them outright.
- `sigma_u == 0` (a degenerate RE fit that collapsed to pooled Regress) — `panel_overid.ado:241-244`.
- unbalanced panels — they store no single `e(theta)`, only the five `e(thta_*)` percentiles, and
  picking one would be inventing an estimator.

### Verified

**34 guards** in `tests/test_xtoverid.py`, plus a `registry.yml` entry (E3) and a line in the
registry-coverage audit's `NO_TABLE` map (the command prints result text, not an estimation table).

### Fixed — CI had been red on every push for nine days

`pyproject.toml` declared `pyfixest>=0.30`, `linearmodels>=6.0` and `arch>=6.0` with **no upper
bounds**. CI installs whatever is newest on every push, while the development machine kept
0.60.0 / 7.0 / 8.0. On 2026-11-14 that gap became a cliff: CI resolved pyfixest **0.70.0**,
pandas **3.1.1**, numpy **2.4.6**, arch **9.0.0**, and the same commit that passed 6428 tests
locally failed **186 tests plus 68 setup errors** in the cloud.

The whole failure ran on a version skew that no local run could see, so it could not be fixed by
looking at the red tests alone. Diagnosing it required downloading the three job logs and
diffing the resolved versions against the local ones.

**Documentation and examples**

- **`Newey` and `Prais` examples** in `docs/api_source/prose_estimators_linear.json` used
  `r.params[0]`, which pandas 3 turns into a *label* subscript and which therefore raised
  `KeyError: 0`. They now use `.iloc[0]`.

**Dependency compatibility (the code now reads both old and new pyfixest)**

`estimators/_pyfixest_compat.py` is one version-tolerant door for the fitted-model state
pyfixest 0.70 moved behind typed components. Every accessor tries the 0.70 component first and
falls back to the 0.60 private attribute:

| 0.60 private | 0.70 component |
|---|---|
| `fit._collin_vars` | `fit.collinearity.dropped_coef_names` |
| `fit._df_t` / `fit._df_k` | `fit.variance_covariance.df_t` / `.df_k` |
| `fit._k_fe` | `fit.fixef_counts.n_levels_by_fe` (paired with `model.fixef`) |
| `fit._na_index` | `fit.sample_info.dropped_row_index` |
| `fit._vcov` | `fit.variance_covariance.vcov` |
| `fit._X` | `fit.within_data.design` |
| `fit._fml` | `fit.model.formula` |

`_k_fe` needed normalisation in both directions: 0.60 held a `Series` indexed
`__fixed_effect__(<var>)`, 0.70 holds an unnamed tuple of counts, so the helper rebuilds one
`dict[str, int]` keyed by column name and returns `None` rather than guessing when the two
shapes cannot be reconciled.

Also fixed, in this order of blast radius:

- **arch 9.0** changed `model.resids(params)` to accept only the *mean* model's parameters,
  where 8.x took the full vector (`params must be a 1-d array with shape (1,); got shape (4,)`).
  `tseries._arch_resids` slices by `model.num_params`, which is the mean count in both.
- **numpy 2.4** rejects `float()` of a non-0-d array. `FirstStageResult` now exposes
  `df_num_value`/`df_denom_value`/`f_value`/`pvalue_value` scalar views (its arrays stay
  per-equation for the table), and `_vecm_cointegrating_constant` is annotated `ndarray`
  because it returns one entry per cointegrating relation rather than the `float` the
  annotation claimed.
- **statsmodels 0.15** raises `LinAlgError` out of the Newton iteration where 0.14 returned a
  fitted-but-unconverged result. `discrete._fit_backend` now retries with BFGS, so the caller
  keeps the old contract: a result plus the actionable "optimiser did not converge" warning.

**Tests that could only pass on one machine or one library build**

- **242 modules read a dataset from `D:\myCodeProject\test_westata\...`.** 223 guarded it with
  `pytest.skip` inside a *fixture*, which does not protect a test that reads the file directly;
  24 tests crashed with `FileNotFoundError` instead of skipping. The guard now lives in
  `conftest.py` and is decided **per file**, and `tests/datasets.py` resolves the directory from
  `WESTATA_DATA_DIR` / the author's machine / `tests/data`.
- **`docs\data\auto.csv` and `tests\data\auto.dta`** were relative literals with Windows
  separators, valid only when pytest starts in the repository root. Resolved from `__file__`.
- **`test_api_reference_is_in_sync.py`** aborted with `SystemExit` because `pip install -e .` —
  exactly what CI runs — *creates* `src/westata.egg-info`, and the collector rejected the
  directory merely for existing. It now compares the recorded and imported versions and only
  complains about a genuine mismatch, from `main()` rather than at import time.
- **`test_var_lags_checker.py`** asserted on a checker that had never run a Stata command: CI
  has Stata's Python bridge missing, not Stata missing. `ModuleNotFoundError: pystata` now skips.
- **`test_panel_absorbed_columns.py`** selected 20 counties with
  `value_counts()[counts >= 10].index[:20]`. Every county is **tied**, so the selection order is
  implementation-defined and pandas 3 picks a different 20 than pandas 2 — `maize` came out
  108.04224 instead of Stata's 37.43478. The fixture now sorts before slicing and compares the
  slope against its own within regression instead of a constant tied to one selection.
- Last-digit assertions that were really pinning the optimiser (`ereturn list` r², tobit's sixth
  decimal, xtreg MLE variance components at 5e-9, synth's `X_balance`) now carry tolerances at
  the precision they actually document, with the reason stated at each site.

**Dependency floors, ceilings and the new job that stops this recurring**

`pyfixest>=0.30,<0.71`, `linearmodels>=6.0,<7.1`, `arch>=6.0,<10`. The ceilings are not
pessimism: linearmodels **7.1 gives 108.04224** where 7.0 gives Stata's 37.43478 for the same
call, an upstream change documented in `pyproject.toml`.

`.github/workflows/ci.yml` gains two things. Each job now prints the resolved dependency
versions, because the nine-day failure had to be reconstructed from a stack trace that named
no version. And a `latest-deps` job runs the suite with the ceilings stripped, marked
`continue-on-error`: a breaking upstream release now shows up as a red job on push instead of
as an undiagnosable regression weeks later. Rewriting `pyproject.toml` itself would be a trap,
so that job edits a temporary copy.

### Fixed — `estat ovtest, rhs` drops powers the regressor set already spans

`estat ovtest, rhs` fits `_regress lhs zlist rhs` and tests only the generated powers. `_regress`
omits any column it cannot identify, and because `rhs` enters the model **before** the powers, a
power lying in the span of the user's own regressors is dropped by Stata rather than reported.
westata returned it anyway, so a model whose regressor set already spans a quadratic produced a
different F.

`_span_dependent` now identifies the columns that add nothing beyond the basis and the columns
before them, and the powers pass through it in Stata's order.

The no-constant form is registered too — it previously fell through to the generic path because the
registry entry required a constant.

### Verified

Full suite in a **pandas 3.1.1 / numpy 2.5.4 / pyfixest 0.70.0 / arch 9.0.0 / scipy 1.18.1**
environment on Python 3.12: `186 failed, 4530 passed, 1626 skipped, 68 errors` before the
changes, `8 failed, 6490 passed, 21 skipped` after — and all 8 remaining failures reproduce on
the unmodified commit, i.e. they are older defects, not regressions from this work.

---

## [0.3.22] - 2026-11-14

### Added — `summary(theta=True)`, Stata's `xtreg ..., re theta` reporting option

`xtreg.sthlp:109` lists `theta` under the Reporting options ("report theta") and `:380-383` says what
it does: *"the output should include the estimated value of theta used in combining the between and
fixed estimators. For balanced data, this is a constant, and for unbalanced data, a summary of the
values is presented in the header of the output."* That option is now reachable:

```python
res = ws.PanelRegressRE.from_formula(
    "ltvfo ~ ltlan + ltwlab + ltpow + ltfer + hrs + mci + ngca",
    df, entity="province", time="t",
).fit(cov_type="robust")
print(res.summary(theta=True))
```

Balanced panels print one line, byte-identical to Stata's (`lin_1992.dta`, 476 obs, 28 provinces):

```
                                                Wald chi2(7)      =    2452.50
corr(u_i, X) = 0 (assumed)                      Prob > chi2       =     0.0000
theta        = .81012778
```

Unbalanced panels print the five percentiles in a 46-wide ruled box, also byte-identical (the same
file with one observation dropped):

```
------------------- theta --------------------
  min      5%       median        95%      max
0.8150   0.8204     0.8204     0.8204   0.8204
```

**The flag is a no-op everywhere else, deliberately.** Probed on StataNow 19.5: `xtreg ..., fe
theta`, `be theta` and `mle theta` all answer `option theta not allowed` (r(198)), and the ado sources
agree — `xtreg_re.ado` parses `THeta` in the estimator and in its `Display` subprogram, while
`xtreg_fe.ado`, `xtreg_be.ado` and `xtreg_ml.ado` contain the string `theta` zero times. A flag that
printed a block for those fits would be showing a table Stata would have refused to produce. `xtreg,
mle` is the trap: its banner starts with "Random-effects" and it stores variance components like the
GLS fit, so the estimator test excludes it explicitly rather than by the banner alone.

The flag is also a no-op under `style='statsmodels'`, which is not Stata's layout.

### Changed — the `summary` prose said `style='statsmodels'` was the default

It has been `'stata'` for several releases; the English and Chinese reference now say so.

### Verified

Full suite **6434 passed, 3 skipped, 0 failed**, with 17 new guards in
`tests/test_xtreg_re_theta_option.py`. The two shapes above were captured from live StataNow 19.5
runs (`StataMP-64.exe -b do`) and compared byte for byte, not transcribed from the help file.

---

## [0.3.21] - 2026-11-14

### Fixed — `panel_test0` after `xtreg ..., re`: four measured defects

Reported against Stata's `xtreg ..., re` followed by `panel_test0`. With the panel variable named the
same way on both sides the outputs are now byte-identical — 15 lines, zero differences:

```
Breusch and Pagan Lagrangian multiplier test for random effects

        lny[sid,t] = Xb + u[sid] + e[sid,t]

        Estimated results:
                         |       Var     SD = sqrt(Var)
                ---------+-----------------------------
                     lny |    1.04271       1.021132
                       e |   .0037374       .0611346
                       u |    .022464         .14988

        Test: Var(u) = 0
                             chibar2(01) =  4278.48
                          Prob > chibar2 =   0.0000
```

**1. The `e` row was 3.0% high.** It came from within-residuals/(N−n) = `.003851073`, but Stata
prints `e(sigma_e)² = .0037374` — a scalar the fit already stores. A code comment had claimed
`e(sigma_e)²` was "2.5% too high" and justified the other route; reading Stata's own
`display e(sigma_e)^2` showed the two are identical. Both variance rows now come from the fit.

**2. The variance cells were one digit too long.** The block is right-aligned to fixed column ends,
so Stata uses the most digits that still fit 8 characters; a shared significant-figure count printed
`.003737434` where Stata has `.0037374`.

**3. The equation line printed placeholders** (`lny[id,t]`). `StataResults` has no `entity_name`
attribute, and `xtreg` recorded the panel names nowhere on the path `PanelRegressRE.fit` actually takes
(it delegates to `PanelRegressFE.fit`). Stata stores them in `e(ivar)`/`e(tvar)`, which is now done where
the `e()` block is built.

**4. `panel_test0(fit)` refused without `entity=`.** Label discovery tried a hard-coded list
(`id`/`entity`/`group`/`county`/`firm`/`prov`), so a variable named `province` or `st_abb` was never
found even though the fit knew the name. `e(ivar)` is now tried first, with the old list as fallback.

The leading blank line Stata prints before the title was also missing.

### Still not implemented

Only the **balanced** panel form. An unbalanced panel raises rather than reporting a number that
differs from Stata's by about 2.5%; Stata uses a different expression there and substituting the mean
or harmonic mean of the group sizes did not close the gap.

### Verified

Full suite **6401 passed, 5 skipped, 0 failed**, with 9 new guards in
`tests/test_xttest0_variance_and_names.py`.

---

## [0.3.20] - 2026-11-14

### Fixed
* **Panel estimators report coefficients in the order the formula wrote them.**
  patsy alphabetises the design matrix, so a trend term came out in the wrong row:

  ```python
  ws.PanelRegressFE.from_formula(
      "ltvfo ~ ltlan + ltwlab + ltpow + ltfer + hrs + mipric1 + giprice + mci "
      "+ ngca + t", d, entity="province", time="t").fit(...)
  ```

  put `t` FIRST among the slopes, where Stata prints it LAST:

  ```
  Stata:     ltlan ... ngca, t, _cons
  westata:   t, ltlan ... ngca, _cons      <- before this fix
  ```

  The cause was narrow. `Regress` records `_formula_rhs_order` when the model is built
  (`linear.py`) and `StataResults._stata_order` uses it to reproduce Stata's `e(b)`
  layout; the panel estimators never set that attribute, so only they fell back to
  patsy's alphabetical order. A trend is the case that exposes it -- every other
  regressor in this formula happens to sort after its neighbour, and `t` does not.

  Values were never wrong, only their row order. Verified row by row against
  StataNow 19.5 (`xtreg ltvfo ltlan ... ngca t, fe r`): the nine regressors, then
  `t` (.0063068), then `_cons` (2.36174). Pinned by
  `tests/test_panel_param_order.py`.

---

## [0.3.19] - 2026-11-14

### Fixed
* **`ws.panel_serial` now returns the first-stage differenced regression.**  Stata's
  `, output` prints that regression before the three-line test block, and this
  package computed it and then discarded it -- wasteful, since the test needs those
  residuals, and unhelpful, since the differenced equation is an estimate in its own
  right.  It is now available as `result.first_stage` (an ordinary `StataResults`, so
  `params`/`bse`/`e`/`summary()` all work), with `result.first_stage_table()` for the
  rendered table.  `keep_first_stage=False` omits it.

  Coefficients are indexed `d_<name>`, because the fit is on differences.

  Verified against StataNow 19.5 on `lin_1992.dta`: N = 420, `R-squared = 0.5797`,
  `Root MSE = .11179`, `F(9, 27) = 902.61`, and all nine coefficients and clustered
  standard errors agree to within 4.7e-08.

  The English and Chinese guides previously said this was "not reproduced"; both are
  corrected.

---

## [0.3.18] - 2026-11-14

### Added
* **`ws.panel_serial` -- Wooldridge's test for serial correlation in panel data**, the
  user-written Stata command of that name.

  ```python
  result = ws.panel_serial(df, "ltvfo ~ ltlan + ltwlab + ...", entity="province", time="t")
  print(result)
  ```

  ```text
  Wooldridge test for autocorrelation in panel data
  H0: no first order autocorrelation
      F(  1,      27) =     12.511
             Prob > F =      0.0015
  ```

  `panel_serial` is Drukker's ado (`panel_serial.ado` v1.1.0, 22apr2003), distributed
  outside SSC -- `net install panel_serial, from("http://www.stata.com/users/ddrukker")`.
  Its body is four lines, so this is a transcription: difference the response and
  every regressor (no constant, clustered on the panel), regress those residuals on
  their own lag the same way, and test that the lag coefficient equals **-0.5**.

  Two traps, both measured:

  * **`D.` runs on the (panel, time) axis.**  Every panel of `lin_1992.dta` misses
    `t == 11`, so the difference is missing at `t == 11` *and* `t == 12`: 476 - 56 =
    420 observations.  Pairing adjacent rows keeps 474 and moves `r(corr)` from
    -0.19258 to -0.20871.
  * **The null is -0.5, not 0.**  Differencing an AR(1) error leaves a lag
    coefficient of `rho - 1`, which is -0.5 when `rho = 0`; testing against zero
    would always reject.

  Verified against StataNow 19.5: `r(corr) = -0.192578493`, `r(F) = 12.511374217`,
  `r(df_r) = 27`, `r(p) = 0.001484513` -- matching to 2.7e-10, 8.4e-09, exact and
  4.5e-12 respectively, with the printed block byte-identical.  Pinned by
  `tests/test_xtserial.py`.

  This closes gap `C12-11`, which had been recorded as "not verifiable in this
  environment".  That was an environment limitation, not a capability boundary: the
  ado was simply not installed and not on SSC.

---

## [0.3.17] - 2026-11-14

### Fixed
* **A clustered regression with factor variables no longer fabricates an F.**
  `reg y x1..x9 i.province, vce(cluster province)` prints, on StataNow 19.5:

  ```
  F(8, 27)          =          .
  Prob > F          =          .
  ```

  Three things were wrong here, and all three were silent:

  1. **`e(F)` is missing** for this model, and the estimate already said so
     (`NaN`). The renderer, however, rebuilt an F from `R^2` whenever `e(F)` was
     non-finite and printed `F(36, 27) = 20.19` -- a statistic Stata never shows.
     The `R^2` identity only holds for the unadjusted VCE, where `e(F)` is always
     present, so the fallback now applies only when the key was never stored at
     all (`_e_float_is_missing` separates "absent" from "explicitly missing").
  2. **The numerator df is 8, not the 36 model columns.** Measured across four
     models -- 9, 5, 2 and 1 non-factor slopes -- Stata's clustered factor models
     report `e(df_m) = non-factor slopes - 1` and `e(rank) = non-factor slopes`.
     The label is recomputed from the parameter names instead of read off
     `e(df_m)`.
  3. **The `Prob > F` row still appears**, as `.`; it used to be dropped.

  Coefficients and clustered standard errors were already exact (max |db|
  4.5e-08, max |dse| 3.1e-08 against Stata); this release fixes only the header.
  Pinned by `tests/test_clustered_factor_missing_f.py`.

---

## [0.3.16] - 2026-11-14

### Added -- class forms for the seven remaining estimation commands

`newey_west`/`prais` got class forms in 0.3.14 (R2.7). Seven estimation commands were
still reachable only as bare functions, so the same operation took a construction
step in 40 families and none in these:

```python
ws.Synth.from_variables(data, unit="id", time="t", depvar="y",
                        predictors=["x1"], trunit=1, trperiod=12).fit()
ws.Synth2.from_variables(...)                        # same options plus placebo/loo
ws.RegressionControlMethod.from_variables("y", data, predictors=["x1"], unit="id", time="t",
                      treated_unit=1, treatment_period=12).fit()
ws.RDRobust.from_variables("y", "running", data, bandwidth=0.5).fit()
ws.TreatmentEffectsRa.from_variables("y", "d", data, covariates=["x1"]).fit()
ws.TreatmentEffectsPsmatch.from_variables("y", "d", data, covariates=["x1"]).fit()
ws.TreatmentEffectsNnmatch.from_variables("y", "d", data, covariates=["x1"]).fit()
```

Every function keeps working unchanged and delegates to the one implementation, so
the two entry points cannot drift -- 21 tests in
`tests/test_estimator_class_forms_extra.py` assert they return identical numbers.

**These use `from_variables`, not `from_formula`.** Stata spells them with a
variable list (`teffects ra (y x) (treat)`, `synth y x, unit() trunit()`), so a
`from_formula` entry point would lie about what it accepts -- the defect R3.2
removes. `fit()` also takes no `cov_type` in any of the seven: none has a `vce()`
option, so the variance is part of the estimator (R1.5).

### Fixed -- checker rule R2.7 never fired

R2.7 required e-class estimation commands to have a class form, and decided
"e-class" by `issubclass(result_class, StataResults)`. **No result class inherits
`StataResults`** -- `NeweyWestResult`, `SynthResult`, `UnitRootResult` are all
standalone dataclasses -- so the rule matched nothing and reported 0 findings
while four rounds of work went unchecked. `--strict` exited 0 throughout.

The distinction it needs is Stata's `e()`/`r()`, which cannot be derived from the
code, so it is now written down as `TEST_COMMANDS`. Verified by deleting a class
and watching the rule report it; that check is what should have accompanied the
rule from the start.

Verified: 6375 passed, 3 skipped, 0 failed (before the version bump; the single
`test_runtime_version_matches_pyproject` failure was the stale editable metadata
from 0.3.15 and is resolved by reinstalling). `--strict` exits 0.

---

## [0.3.15] - 2026-11-14

### Fixed
* **`PanelRegressFE.fit(cov_type="cluster", ...)` no longer depends on the installed
  `linearmodels` version.** The documented call

  ```python
  ws.PanelRegressFE.from_formula(formula, df, entity="province", time="t").fit(
      cov_type="cluster", cov_kwds={"groups": df["province"]})
  ```

  raised `ValueError: 2 or 3-d array required for numpy input` under
  `linearmodels` 7.0 while working under 7.1, on identical `westata` source. The
  two versions validate the label argument in opposite directions:

  | passed | 7.0 | 7.1 |
  |---|---|---|
  | bare 1-D array | rejected | accepted |
  | `(n, 1)` block | accepted | rejected |

  Only a `pandas.Series` carrying the panel `MultiIndex` reaches `PanelData`'s
  labelled branch, which both accept. `_as_cluster_block` now emits that form, so
  one code path serves every supported dependency instead of pinning one of them.

  This was the failure mode worth noting: the numbers were never wrong, the call
  simply refused to run, and only on the older dependency. Verified on both --
  7.0 (system Python) and 7.1 (project venv) return SE `.1681335` for `ltlan` and
  `sigma_e` `.10589274`, matching StataNow 19.5 on `lin_1992.dta`.

---

## [0.3.14] - 2026-11-14

### Fixed
* **`xtreg, fe r`: `e(sigma_e)` no longer inherits the clustered denominator.**
  `vce(robust)` after `xtreg, fe` is a cluster-robust VCE with the panel as the
  cluster, and inside that one `e()` block Stata keeps TWO denominators:

  | scalar | formula | lin_1992 |
  |---|---|---|
  | `e(rmse)` | `sqrt(rss/(N - rank))` | 0.102779 (466) |
  | `e(sigma_e)` | `sqrt(rss/e(df_r_mb))` | 0.105893 (439) |

  Sharing one of them is invisible under the conventional VCE, where the two
  coincide, so the earlier check -- a 30 x 6 panel with two slopes -- could not
  tell them apart. On `lin_1992.dta` (476 obs, 28 groups, 9 slopes) `sigma_e`
  came out 0.102779 against Stata's 0.105893, and `rho` moved with it.
* **A clustered `xtreg` now stores `e(vcetype)`, `e(vce)` and `e(clustvar)`**,
  as Stata does. Without them the summary dropped Stata's
  `(Std. err. adjusted for 28 clusters in province)` line and the `Robust`
  column heading: every number was correct and the table still did not match.
  Plain `fe` leaves all of them missing, which is also reproduced.

Coefficients and standard errors were already exact to 1e-8 for both `fe` and
`fe r`; this release is about the scalars and the table around them. Every value
was captured from StataNow 19.5 on 2026-11-14 and is pinned by
`tests/test_xtreg_fe_robust_sigma.py`.

### Added -- `newey_west` and `prais` have the class form every other estimator has

Both are e-class estimation commands, but they were the only two reachable
exclusively as bare functions: the same operation took a construction step in 40
families (`ws.Regress.from_formula(...).fit()`) and none in these two (`ws.newey_west(...)`).

```python
ws.Newey.from_formula("y ~ x1", data, lag=2).fit()
ws.newey_west("y ~ x1", data, lag=2)      # same numbers, still supported

ws.Prais.from_formula("y ~ x", data).fit()
ws.prais(data, "y ~ x")              # same numbers, still supported
```

The function stays as a thin wrapper over the one implementation, so the two entry
points cannot drift -- eleven tests in `tests/test_estimator_class_forms.py` assert
they agree bit-for-bit.

Three decisions worth knowing:

* **Neither `fit()` accepts `cov_type`.** Stata's `newey_west`/`prais` have no `vce()`
  option; the HAC / AR(1)-transformed variance IS the estimator, so a `cov_type`
  parameter would promise a choice that cannot be honoured.
* **`lag` and `corc` are model options** and live on construction, not on `fit()`.
* **`Prais(data, formula)` keeps the function's reversed order.** 52 call sites pass
  `ws.prais(frame, FORMULA)` positionally; swapping the two would not raise, it would
  try to parse the frame as a formula. `Prais.from_formula(formula, data)` provides
  the standard order.

`docs/API_CONVENTIONS.md` gains R2.7, which decides by what Stata stores rather than
by style: a command returning `StataResults` (e-class, fills `e(b)`/`e(V)`) needs a
class form; a test command returning only `r()` (`dfuller`, `kpss`, `vec_rank`)
correctly stays function-only. The rule carries a shrinking backlog of the seven
causal estimators still awaiting the same treatment.

---

## [0.3.13] - 2026-11-14

**This release changes public signatures.** `docs/API_CONVENTIONS.md` now governs the
public API, and the release brings the code into line with it: 125 recorded deviations
reduced to 0 unfixed. Everything below is measured; the audit and its evidence are
committed with the source.

### Breaking - `fit()` takes `cov_type` first

Five classes had a different first positional parameter, so `fit("HC1")` silently
assigned the string to something else and left `cov_type` at `None`:

```python
# before
ws.PanelRegressFE.from_formula("y ~ x", panel, entity="firm", time="year").fit("HC1")
# -> cov_type="nonrobust", bse=[0.060844 0.062376]   (the request was ignored)
# after
# -> cov_type="cluster",   bse=[0.000409 0.047031]
```

`PanelRegressFE`/`PanelRegressRE`/`PanelRegressMLE` now take
`(cov_type, cov_kwds, ssc, *, entity_effects, time_effects)`; `Heckman`/`EndogenousTreatmentRegress`
take `(cov_type, cov_kwds, ssc, *, method, maxiter, strict)`. **Calls that passed
`entity_effects` or `method` positionally must switch to keywords.**

### Breaking - `result.cov_type` reports the canonical value, not the caller's word

`cov_type` used to be echoed back as typed. It now names what was computed, because the
same word means a different estimator in each family:

| call | reports |
|---|---|
| `Regress(..., cov_type="robust")` | `HC1` |
| `IV2SLS(..., cov_type="robust")` | `HC0` |
| `Logit(..., cov_type="robust")` | `ML_ROBUST` (the `n/(n-1)` sandwich) |
| `PanelRegressFE(..., cov_type="robust")` | `cluster` (`xtreg`'s `vce(robust)` *is* `vce(cluster panelvar)`) |
| `QuantileRegress(..., cov_type="robust")` | `QREG_ROBUST` |
| `SeeminglyUnrelatedRegress(..., cov_type="robust")` | `SYSTEMS_ROBUST` |

**If you branch on `result.cov_type == "robust"`, use the predicate instead:**

```python
from westata.postestimation.vce_labels import is_robust, is_hac, is_clustered
if is_robust(result.cov_type):
    ...
```

### Added - `cov_type="robust"` works everywhere Stata has it

`RegressHighDimFixedEffects` and `Areg` used to *reject* Stata's own spelling and demand `HC1`; they now accept
it (it is the same covariance, verified `bse`-identical). `RobustRegress` silently
ignored any `cov_type`; it now refuses with a reason (`rreg` has no `vce()`). The global
`"ROBUST": "HC1"` alias is gone: each family declares its own target, so a new estimator
that forgets raises instead of silently receiving HC1.

### Added - result classes are readable as data

18 result classes had no way to get the numbers out except by parsing the rendered
table. All public result classes now provide `to_dict()` / `to_frame()` via
`results/serialisation.py`, and 21 result classes that commands return but never
exported are now importable (top-level exports: 167 -> 223).

### Added - `estat_*` exists both ways

Six subcommands were method-only (`result.estat_auc()`) and could not be called as
`ws.estat_auc(result)`. All 21 `estat_*` are now available both ways, and all 29
`StataResults` postestimation methods expose real signatures instead of `**kwargs`
(`inspect.signature(result.estat_vif)` now shows the parameters).

### Fixed - `estat_effect_size` `level` is a fraction

`estat_effect_size(level=95.0)` was the only percentage `level` in the package. It is now
`level=0.95`, matching `margins`/`nlcom`/`contrast`. Passing `0.95` to the old code
computed `(100 - 0.95) / 2 = 49.5%` intervals.

### Fixed - three defects found by the audit

* **`im_pesaran_shin` / `levin_lin_chu` never dropped missing values.** Both computed
  `sample = data.dropna()` and then read `data` throughout, so the documented listwise
  deletion did not happen. A 144-row panel with one missing value now reports
  `observations=131` (correct) instead of using the uncleaned series.
* **`estat_effect_size().ci_lower` was always `nan`.** The noncentral-F solve has no root when
  the observed F is small, and the bracket failure returned `nan`; the correct lower
  limit is 0 (an effect size of 0), not a missing value.
* **`modeltests.py` never recognised a constant.** Its set contained capitalised
  `"Intercept"` and was compared against `name.strip().lower()`, so that entry could
  never match.

### Changed - naming

`prais`/`im_pesaran_shin`/`levin_lin_chu` take `data` instead of `frame` (R2.3);
`DIDRegress`/`RegressionAdjustment`/`IPW`/`NearestNeighbourMatching` gained
`from_variables(...)` with `from_formula` kept as a deprecation alias (R3.2);
`Areg(noabsorb=)` became `absorb_test=` (it turns off the absorbed-indicator *test*, not
absorption); `treatment_balance_summarize(normalise_counts=)` became `normalize_counts=`;
`df_gls` lost its `notrend` duplicate of `trend`.

`PanelAbond` and `PanelUnitroot` no longer default matrix-interface names to `("L1.y",)` /
`("x1",)` / `"y"` -- literal column names from the dataset they were first tried on.

### Added - `scripts/check_api_conventions.py`

The audit is committed as an executable checker with a `--strict` mode, run in CI:

```bash
python scripts/check_api_conventions.py            # report
python scripts/check_api_conventions.py --strict   # non-zero on any unfixed finding
```

It enforces 20 rules (R1-R6) and is itself tested: every rule must be able to fire on a
deliberately-wrong synthetic module, and the document's baseline table is compared against
the checker's real output, so the two cannot drift. Deliberate exceptions are listed in
one table with a reason each (28 at this release: statsmodels-compatible shapes, the
linear-algebra layer's `X`, Stata's own `no*` option names, and the deprecation shims).

### Verified

Full suite **6322 passed, 3 skipped, 0 failed**. `python scripts/check_api_conventions.py --strict`
exits 0. Every source file compiles from its raw bytes.

---

## [0.3.12] - 2026-11-13

### Fixed — a robust ML fit reports a *pseudo*likelihood

`logit`/`probit` printed `Log likelihood` even when the VCE was robust or clustered. Stata switches
the label in both the banner and the iteration trace, because the standard errors then come from a
quasi-ML sandwich rather than the information matrix:

| VCE | label |
|---|---|
| `nonrobust` | `Log likelihood = ...` |
| `robust` / `cluster` / `HC0` / `HC1` | `Log pseudolikelihood = ...` |

```
Log pseudolikelihood = -1105.0306                       Pseudo R2     = 0.2020
Iteration 0:  Log pseudolikelihood = -1384.7284
```

### Fixed — the leading blank line, and the iteration precision

Three cases, measured on a live session:

| command | line 0 |
|---|---|
| `logit y x` | blank, then `Iteration 0` |
| `xtlogit y x, fe` (prints notes) | `note: ...` directly, **no** blank |
| `xtlogit y x, fe nolog` | `note: ...` directly, **no** blank |

The leading blank therefore belongs to the **iteration trace alone**. The old code stripped every
leading blank, so noted tables looked correct by accident while a plain `logit` was missing its
blank line.

The iteration value is also emitted at **eight significant figures** rather than a fixed decimal
count — `-441.45229` has five decimals and `-1384.7284` has four, and both are eight significant
figures. A fixed four decimals printed `-441.4523`, one digit short.

### Documented — which `cov_type` matches `logit ..., r`

A user compared `logit survive ... [fweight=freq], r` with westata's expanded weights plus
`cov_type="HC1"` and saw different standard errors. The VCE **scale factor differs by command**, and
`logit, r` uses `N/(N-1)`, which this package already implements as `cov_type="robust"`:

| call | `se[child]` |
|---|---|
| Stata `logit, r` | `0.2767452` |
| `cov_type="HC1"` | `0.2770602` — inflated by 1.00137 |
| `cov_type="robust"` | `0.2767452` |

```python
ws.Logit.from_formula(formula, expanded).fit(cov_type="robust")
```

`HC0`/`HC1` are statsmodels' conventions, not Stata's: `regress, r` is HC1, `ivregress, r` is HC0,
and `logit, r` is `N/(N-1)`. The reliable way to choose is to compute `Stata_se / HC0_se` and square
it. `WEIGHTED_LOGIT_SPEC.md` records the measurements.

### Verified

With Stata's intermediate `Iteration 1..4` lines removed — the documented decision, since statsmodels
reaches the same optimum along a different path and printing its intermediate values would fabricate
output Stata never produces — the two outputs are **byte-identical**: 19 lines, zero differences.

Full suite **6257 passed, 3 skipped, 0 failed**, with 9 new guards in
`tests/test_weighted_logit_pseudolikelihood.py`. Five stale assertions that expected no leading blank
were corrected against Stata's real structure.

---

## [0.3.11] - 2026-11-13

### Added — `render_estimates_table(..., pvalues=True)`

`estimates table` can print a p-value row, and the renderer could not. Stata's `p` option is now
supported:

```python
# Stata: estimates table m1 m2 m3 m4, b se p
ws.render_estimates_table(fits, model_names=names, se=True, pvalues=True)

# Stata: estimates table m1 m2 m3 m4, b p   (identical: `b` is always printed)
ws.render_estimates_table(fits, model_names=names, se=False, pvalues=True)
```

Measured on grilic:

```
           s |  .10264304    .09278735    .06078035    .06063623
             |  .00620988    .00697626    .01895051    .01903397
             |     0.0000       0.0000       0.0013       0.0014
```

**Three details decide the layout:**

* The p row uses **four decimal places with the leading zero** — `0.0000`, `0.0013` — while the
  coefficient and standard-error cells above drop the leading zero and trim (`  .00620988`).
* The p row comes **after** the standard error, never before it.
* `b p` and `p` are the same request, because `b` is always printed; omitting `se` gives a 20-line
  table with two lines per coefficient instead of 27 with three.

`p` cannot be combined with `star(...)` — Stata rejects `..., b se p star(...)`, and so does this
renderer, with a `ValueError` raised at the entry point so the `mtitle` path cannot slip past it.

The legend names the rows actually printed: `Legend: b/se`, `b/p` or `b/se/p`.

### Added — the `esttab` screen option set

`render_estimates_table` could express only `se`/`star`/`mtitle`/`stats`. A new `EsttabOptions` and
`esttab_render` implement the options that affect the **screen** table, verified option by option
against live Stata — 13 combinations byte-identical:

| option | result |
|---|---|
| `se` / `t` / `p` / `ci` | second row `(0.00638)` / `(16.74)` / `(0.000)` / `[0.0943,0.119]` |
| `b` alone | **still prints the t statistic** |
| `nostar` | column width 13 instead of 16 |
| `brac` | square brackets, and the note says `brackets` |
| `keep` / `drop` / `order` | row selection and ordering |
| `rename` / `varlabels` | relabelling |
| `nocons` | drops the constant |
| `collabels` / `mtitle` | extra header row / model titles |

**Measured facts that contradict the documentation.** `b t p` prints ONLY `p` — esttab keeps one
second row and the last option wins, while `b se p` is an error. `star(...)` must pair a symbol with
a level (`star(* 0.1 ** 0.05 *** 0.01)`); a bare `star(0.1 0.05 0.01)` exits `r(198)`. esttab's
default thresholds are **5%/1%/0.1%**, not the 10%/5%/1% that `estimates table` takes. `N` prints by
default and `stats=["r2"]` adds to it. The column width is derived — 16 with stars, 13 without, 26
for `ci`. `varlabels` suppresses the blank lines between coefficient blocks (21 lines become 18).

**Out of scope, with reasons recorded in `ESTTAB_SPEC.md`:** `notype` (`esttab.ado:409` adds it only
when a `using` file is written; on screen it exits `r(7)`), `nomargin` (no measured effect on the
screen table), `margin` (marginal-effects semantics) and every file/LaTeX/HTML export option.

### Verified

All three combinations byte-identical to live Stata: `b se p` (27 lines), `b p` (20), `b se` (20).
Full suite **6236 passed, 3 skipped**; `test_release_state` passes once this release is on PyPI.

---

## [0.3.10] - 2026-11-13

### Added — `render_estimates_table` gains `star(...)`, `mtitle` and `stats`

`estimates table` and `esttab` are **two different tables**, and the package previously served only
the first. Both are now reachable from one entry point:

```python
# Stata: estimates table m1 m2 m3 m4, b se
ws.render_estimates_table([m1, m2, m3, m4], model_names=names, se=True)

# Stata: estimates table m1 m2 m3 m4, star(0.1 0.05 0.01)
ws.render_estimates_table([m1, m2, m3, m4], model_names=names, star=(0.1, 0.05, 0.01))

# Stata: esttab m1 m2 m3 m4, se r2 mtitle star(* 0.1 ** 0.05 *** 0.01)
ws.render_estimates_table(
    [m1, m2, m3, m4],
    model_names=names,
    se=True,
    star=(0.1, 0.05, 0.01),
    mtitle=True,
    stats=["N", "r2"],
)
```

#### `star(...)` changes the layout, not just the cells

| | `b se` | `star(...)` |
|---|---|---|
| column width | 13 | **16** |
| rule | `14 + 13n` = 66 | **`14 + 16n` = 78** |
| standard-error row | present | **gone** |
| name-abbreviation limit | 10 chars | **12 chars** |

The number right-aligns to offset 11 inside the 16-wide field and its stars follow immediately, so
`-.04352713` carries five trailing spaces rather than two.

#### `mtitle=True` switches to the `esttab` shape

A different table altogether: no `Variable |` gutter (the label takes the first 12 columns), a
`12 + 16n` rule (76 for four models), a `(1) (2) ...` row above the model names, coefficients at
three significant figures below 1 and four at or above with the leading zero kept, and a statistics
footer closed by two unpadded note lines.

**The star run hangs AFTER the number.** The number right-aligns in a 13-wide field and the stars
follow, which is why `.103***` reaches column 28 while `(0.00621)` beneath stops at 25, and why
`-.0745**` ends one column earlier than `-.0841***`.

`stats` accepts esttab's names: `N`, `r2`, `r2_a`, `rmse`. An unknown name keeps its label and prints
blank cells instead of raising.

### Verified

Both shapes compared byte for byte against live Stata on grilic: 20 lines for `b se`, 27 for
`star(...)`, 31 for the full `esttab ..., se r2 mtitle star(...)`. Full suite: **6208 passed,
3 skipped, 0 failed**.

---

## [0.3.9] - 2026-11-12

### Added — `ws.render_estimates_table`, Stata's `estimates table`

`estimates table` is a **different command** from `esttab`, and the package only had the latter.
`etable_as_stata` / `render_esttab` also cap the table at two models, so a four-model comparison was
impossible.

```python
ws.render_estimates_table([m1, m2, m3, m4],
                          model_names=["ols_no_iq", "ols_with_iq", "tsls", "liml"],
                          se=True)
```

The geometry is **derived, not tabulated**:

| item | rule |
|---|---|
| rule length | `14 + 13 * n` (40 / 53 / 66 for 2 / 3 / 4 models) |
| `+` in the separator | at index 13 |
| column width | 13, of which the value right-aligns in the first 11 |
| names | centred, odd remainder on the LEFT |
| long names | past ten characters: eight + `~` + the last character (`ols_with_iq` → `ols_with~q`) |
| values | eight **significant figures** at or above 1, eight **decimals** below, trailing zeros trimmed |

Verified byte-identical to a live `estimates table ols_no_iq ols_with_iq tsls liml, b se`: 20 lines,
zero differences including trailing spaces.

### Note — the robust VCE differs between `regress` and `ivregress`

Worth recording because it silently changed every standard error in that table:

| Stata | westata |
|---|---|
| `regress ..., r` | `cov_type="HC1"` |
| `ivregress ..., r` | `cov_type="HC0"` |

Using `HC0` for the Regress columns scales every SE by `sqrt(n/(n-k))` — on grilic, `0.0061852491`
against Stata's `0.0062098752`.

---

## [0.3.8] - 2026-11-12

### Added — `hausman ..., sigmamore` / `sigmaless`

Stata's two sigma options now work. `hausman.ado:162-173` rescales one VCE **before** differencing —
the consistent estimator's for `sigmamore`, the efficient one's for `sigmaless` — by the square of
the `s2` ratio, where `s2` is `e(sigma)` falling back to **`e(rmse)` itself**, not its square
(`hausman.ado:113-116`).

```python
ws.hausman(iv, ols, constant=True, sigmamore=True)
```

Measured against a live Stata on grilic (`reg` + `ivregress 2sls`, then `hausman iv ols`):

| options | chi2 | df |
|---|---|---|
| default | 3.422654895 | 6 |
| `constant` | 3.422654895 | 7 |
| `sigmamore` | 3.843794583 | **1** |
| `sigmamore constant` | 3.843794583 | **1** |
| `sigmaless` | 3.437051055 | **1** |

`df` is the **rank** of the differenced matrix, which Stata takes from `MatGinv` using
`tol = max(singular value) * n * 1e-9` (`hausman.ado:606-628`); NumPy's default tolerance is about
1e-16 relative and keeps directions Stata discards, putting the statistic on the wrong df.

### Fixed — `hausman` notes and the constant row

* The five-line rank note now opens the output when the rank is below the number tested:

  ```
  Note: the rank of the differenced variance matrix (1) does not equal the number
          of coefficients being tested (6); be sure this is what you expect, or
          ...
  ```

  Continuation lines indent eight spaces; `test.` is followed by two spaces.

* `(V_b-V_B is not positive definite)` is appended as the last line when the difference needs a
  generalised inverse.

* The constant row is labelled `_cons` (was `Intercept`), and coefficients use a magnitude-dependent
  decimal count — **six places at or above 1, seven below** — so `3.2180433224` prints as
  `3.218043` rather than `3.2180433`.

All four option combinations are byte-identical to Stata (20, 21, 27 and 28 lines), provided the
caller labels the estimates the way `estimates store` would via `estimation_label`.

### Docs — `first_stage()` vs `estat firststage`

`render_first_stage()` now states the split explicitly. The two are different Stata outputs and both
were already implemented:

| Stata | westata | shape |
|---|---|---|
| `ivregress ..., first` | `result.first_stage()` | coefficient table |
| `estat firststage` | `ws.estat_first_stage(result)` | R-sq panel, no coefficients |

---

## [0.3.7] — the `tsset` axis for the serial-correlation tests (2026-11-12)

Released together with everything still listed as `[Unreleased]` below, since 0.3.6
was the last build published to PyPI.

Reported as a user question: "Stata needs `tsset` before `estat bgodfrey`; what is the
equivalent here?"  Answering it turned up three defects that all four commands shared.

### Added
* **`time=` on `ws.estat_bgodfrey` / `ws.estat_dwatson` / `ws.wntestq` /
  `ws.estat_correlogram`** — the `tsset` equivalent.  Either a column name of the
  retained estimation frame or the period values themselves, plus `delta=` for
  `tsset, delta(#)`.  With it, a period absent from the sample makes that lag
  MISSING, which is what `L.` does; without it the lags come from row order, as
  before, so every existing call is unchanged.
* `n_gaps` on all four results, and Stata's own announcement reproduced byte for
  byte: `Number of gaps in sample = N` (bgodfrey/dwatson) and
  `(note: time series has N gap(s))` (wntestq/corrgram).
* `result.estat_bgodfrey()`, `result.estat_correlogram()` and `result.wntestq()`.
  `estat dwatson` got this wiring in round 93; the other three were reachable only
  as module functions, so the serial commands had inconsistent surfaces.
* `ws.wntestq` and `ws.estat_correlogram` accept a **bare numeric series**, which is
  what `wntestq e1` takes in Stata; previously a raw array raised
  `ConsistencyError` even though `docs/API.md` promised it worked.
* Refusals matching Stata: clustered VCE (`vce(cluster)` sets `e(vcetype)=Robust`,
  which `bgodfrey.ado:5-10` rejects), panel data spanning several units
  (`sample may not include multiple panels`, r(459)) for all four commands, and
  non-`regress` fits (`estat bgodfrey not valid`, r(321)).
* New module `westata/postestimation/ts_lags.py` holding the shared time-axis
  arithmetic, because four commands need it and four divergent copies is how one
  bug becomes four different wrong answers.

### Fixed
* **Lags were taken by ROW POSITION instead of on the time axis.**  Dropping
  `time == 5` from icecream.dta and re-fitting: Stata reports `estat bgodfrey`
  4.220/4.476/4.787/5.048, `estat dwatson` .8930395 and `wntestq` Q 3.9550; this
  package gave 3.286/3.363/3.403/5.084, 1.0868969 and 4.3302.  All three now match
  with `time=`, and a test pins the disagreement so the flag cannot become
  decorative.
* **The default lag order was `(n - k)//2`.**  `ac.ado:71` and `corrgram.ado:18`
  both say `max(1, min(int(n/2) - 2, 40))`: independent of the previous
  regression's parameter count and **capped at 40**.  The two rules agree only at
  `k == 4`, which every fixture in this repository happened to have, so the bug was
  invisible on the documented examples; at n = 758 the old rule claimed 377 lags
  where Stata reports `chi2(40)`.  Verified at n = 10, 20, 30, 40, 50, 60, 70, 80,
  90, 95, 99, 101, 120, 150, 200, 500, 758.
* `wntestq`'s and `corrgram`'s docstrings claimed the default was `(n - k)//2`
  "measured against Stata"; the measurement had been taken on a four-parameter fit
  and generalised without varying `k` or reaching the 40 cap.
* `postestimation/serial.py`'s module docstring declared `estat bgodfrey`
  "deliberately NOT implemented"; it has been implemented since round 191 in
  `bgodfrey.py`, so the claim was stale.

---

## [0.3.7] — `ws.synth2` non-graphics feature set (2026-11-11)

Goal: "implement synth2's non-graphics features".  Design approved in
`docs/superpowers/specs/2026-11-11-synth2-design.md`; three decisions were
made up front (full non-graphics scope, per-quantity measured grading against
live Stata, and `frame()`/`symbol()` replaced by result-object attributes).

### Added
* `ws.synth2` / `Synth2Result`: a frozen dataclass exposing Stata `synth2`'s
  own e() surface.  `synth2` is a WRAPPER -- all optimisation is delegated to
  `ws.synth` (`synth2.ado:157/269/417/516`) -- so it adds NO estimator.
* Fit statistics (`rmse`/`r2`/`att`) per `synth2.ado:636-672/753`, including
  the NON-standard `R2` whose denominator is the SYNTHETIC outcome's
  pretreatment deviations (`:647`).
* 6-column covariate balance table (`bal`) per `:174-183` with
  `Bias% = (Value/Treated - 1)*100` and the "Average Control" column.
* `U_wt` (non-zero unit weights, descending) and `V_wt` (V diagonal).
* **In-space placebo**: re-run `synth` for every fake treatment unit, build
  the `mspe` matrix `[PreMSPE, PostMSPE, RatioPostPre, RatioTrCtrl]`, apply
  `cut()` filtering, compute the aggregate probability and pointwise
  two-sided / right-sided / left-sided `pval` (`:409-459`, Mata `:935-960`).
  The treated unit is INCLUDED in every denominator with `>=` comparisons.
* **In-time placebo**: re-run `synth` for each fake treatment period, exposing
  the re-estimated trajectories.  NO mspe/pval (`:502-552`), pinned by a test.
* **Leave-one-out**: re-run `synth` excluding each positive-weight donor,
  returning per-period min/max envelopes (`:261-299`).
* Full Stata input-validation contract (`:61-132`): `trunit`/`trperiod`
  presence, `counit`/`ctrlunit` conflict, `preperiod`/`postperiod` row deletion,
  placebo `period()` < trperiod, `cutoff` >= 1.
* Graphics-only options explicitly refused: `figure`/`nofigure`/`savegraph`/
  `show`/`symbol`/`frame`.

### Evidence
* 5 full-precision live-StataNow-19.5 captures
  (`tests/conformance/stata_fixtures/synth2_*.json`): main, `placebo(unit)`,
  `placebo(unit cut(2))`, `placebo(period(1985))`, `loo` (+ frame envelopes).
  `scripts/capture_synth2_fixtures.py` regenerates them.
* `tests/conformance/test_stata_synth2.py` compares every e() quantity;
  `tests/test_synth2.py` (35 unit tests, TDD) pins the formulas, validation
  paths and two mutation guards (R2 denominator, p-value self-inclusion).
* MEASURED per-quantity bounds: `e(N/T/T0/T1/K/J)` exact; `e(bal)` <= 6.6e-14,
  `e(U_wt)` exact, `e(V_wt)` <= 1.2e-14 (machine precision); `e(r2)` <= 1.4e-8,
  `e(att)` <= 2.7e-7, `e(rmse)` <= 2.7e-5; `e(pval)` <= 3.8e-6 (no cutoff)
  / <= 1.8e-2 (cut(2)); `e(mspe)` per-row max|d| median 1.5e-3, 80% <= 1e-2,
  max 2.1e1 on 2 of 39 degenerate fake units (rank-deficient QP, same E2 root
  cause as `synth`).  E3 excluded as a whole-command claim.
* Registry 96 -> 97 entries (E2 27 -> 28); `NO_TABLE["synth2"]` added.
* Two "absence guards" (`test_the_two_missing_features.py`,
  `test_zero_scored_but_present.py`) converted to presence + behaviour checks.

### Fixed (while implementing)
* `_average_control_means` used the global `xperiod` window for predictors
  carrying their own `(period)` suffix, producing NaN for `cigsale(1975)`.
  Stata's `synth2_balance` (`:574-575`) uses each predictor's OWN window.
* `ws.synth`'s QP feasibility check rejected SLSQP's benign ~4e-4 equality
  residual BEFORE clip+renormalisation, which broke in-space placebo re-fits
  on some degenerate fake units.  Fixed by normalising first and refusing only
  a genuinely infeasible point.  No regression on the existing 218 tests.
* `synth2`'s `control_units` were in first-appearance order (year-major panel),
  mis-aligning the `mspe` rows.  Now sorted like Stata's `levelsof`.

### Result
Full `pytest -q` green (see the release run).  Graphics remain out of scope;
external PyPI/GitHub push is still blocked by the environment (GitHub TLS +
missing PyPI token) and is a separate confirmation.

---

## [0.3.7] — close the remaining non-graphics gaps (2026-11-11)

Goal: "finish the remaining gaps by priority".  Three items, done in order.

### P1 — `keep()` layout bug (FIXED)

The previous implementation wrote a **69-row vertical concatenation**
(J + T).  Live StataNow 19.5 shows `keep()` uses `svmat` to append the weight
and outcome blocks as COLUMNS starting at row 0, giving **38 rows = max(J, T)**
for J=38, T=31: `_Co_Number`/`_W_Weight` populated on all 38 rows,
`_Y_treated`/`_Y_synthetic`/`_time` on the first 31.  Verified cell by cell
against a fresh live capture: shape `(38,5)`, non-null counts
`38/38/31/31/31`, `_Y_synthetic[0] = 133.07500119018556` (full precision),
`_time` 1970..2000, trailing rows NaN.

Also fixed: `_Co_Number` is now a NUMERIC column with Stata VALUE LABELS
(`to_stata(value_labels=...)`), not a string column that silently turned
trailing rows into empty strings.  `SynthResult.unit_labels` / `unit_codes`
carry the labels.  With `unitnames()` the labels are the supplied strings;
without it Stata derives labels from the `.dta` file, which a plain DataFrame
does not carry, so the codes are shown (documented, not faked).

**Corrected an earlier mis-statement**: this capture found
`e(Y_synthetic)[0] == keep _Y_synthetic[0] == 133.07500119018556`.
A previous note claimed `keep()` used a pre-roundmat W — that was specific to
an earlier capture and is NOT a general rule.

### P2 — `ml` optimisation options (ADDED)

Stata's `synth.ado:41` forwards arbitrary `ml maximize` options via `*` and
`:434` parses them with `mlopts`; `wrapml` passes them to `ml model d0`.
Measured live: `technique(bfgs)` changes nested RMSPE
(6.5268 -> 6.2639), `iterate(2)` changes it (6.5630), while
`nonrtolerance` / `difficult` / `search(on)` do not change the single-start
result.  `westata.synth` now accepts, validates and RECORDS
`technique` / `iterate` / `nrtolerance` / `nonrtolerance` / `difficult` /
`search` / `trace` on the nested/allopt path.  `iterate()` maps faithfully to
the outer optimiser's iteration budget.  Rejected on the non-nested path
(they would be inert there).

### P3 — the irreducible boundaries (ASSESSED, documented not faked)

* **Fixed a real bug**: a small `maxiter` (e.g. 10) used to truncate SLSQP and
  silently return an unconverged W (RMSPE 16.5 instead of 19.7).  Stata's
  `maxiter(10)` and `maxiter(1000)` give IDENTICAL results, so `maxiter` is now
  an upper bound with a safe SLSQP floor plus an explicit infeasibility check.
  A regression test pins this.
* **Assessed and stopped**: `sigf` / `margin` / `bound` shift Stata's RMSPE
  through its C++ interior-point plugin's convergence (measured
  `sigf(7) -2.1e-3`, `margin(0.05) +4.6e-8`, `bound(1) +5.3e-8`), and
  `technique()` switches Stata's closed-source `ml` NR/DFP/BFGS optimiser.
  Our SLSQP/Powell solvers have no counterpart.  An `ftol` sweep gave a
  NON-MONOTONIC, chaotic RMSPE response (no faithful mapping), and a
  single-start Powell sweep never lands on Stata's nested RMSPE 6.5268
  (it converges to 6.2580).  Forcing a match would be coefficient-fitting,
  which this project refuses.  These options are ACCEPTED and RECORDED, and
  `SynthResult.numerically_inactive` explicitly flags the ones that do not
  move any number.

### Result

`keep()` now reproduces Stata's exported file cell-for-cell.  All `ml`
options Stata accepts are accepted.  The remaining gap is confined to
Stata's closed-source optimiser semantics and is explicitly flagged rather
than approximated.

---

## [0.3.7] — adaptive interior-point QP refinement (2026-11-11)

Goal: "further approach" the two remaining E2 gaps.  Root cause found and
reproduced with a **principled** solver change (not coefficient fitting).

**Diagnosis.**  In the two divergent cases `V` is concentrated on one
predictor (`Vmax` = 0.992 / 0.989), so `H = Xco' V Xco` is effectively rank 1
and the QP optimum face is very high-dimensional.  Stata's `synthopt.plugin`
is a Vanderbei/LOQO **interior-point** solver (`synth.sthlp:264-266`) and
returns an EARLY-STOPPED interior iterate: one dominant weight (0.65 / 0.82)
plus tiny (1e-3) weights spread across 33-37 of 38 controls.  scipy SLSQP
instead converges to a sparse vertex (9 / 3 nonzero weights).  Both are on
the same optimal face (QP objective agrees to ~1e-6), so the difference is
which point on the face is selected, not the optimum value.

**Fix.**  `_solve_w_interior()` runs the primal-dual log-barrier Newton system
and stops when the complementarity gap falls below a threshold derived from
Stata's public `margin=0.005`.  `synth()` selects it adaptively when
`Vmax > 0.98` (a property of the data, not a per-case switch) and keeps SLSQP
otherwise, because SLSQP already matches Stata EXACTLY on the other 6 cases.
`SynthResult.qp_solver` records which path was used.  The gap stop is stable
across two orders of magnitude of the threshold (measured 1e-6..1e-2), i.e.
a trajectory feature rather than a tuned constant.

**Re-measured grading (8 cases):**

| Quantity | before | after |
|---|---|---|
| `W_weights` worst | 1.76e-1 | **9e-3** |
| `X_balance` worst | 1.8e-1 | **9.3e-2** |
| `Y_synthetic` worst | 1.8e0 | **2.9e-1** |
| `RMSPE` worst | 4.74e-1 | **6.9e-2** |
| `V_matrix` worst | 1.4e-13 | 1.4e-13 (unchanged, machine precision) |
| cases with W exact | 6/8 | 6/8 (unchanged — no regression) |

`nested` / `allopt` unchanged.  Registry tolerance `5e-1 -> 1e-1`; conformance
tolerances tightened to the measured values (`ATOL_W 2e-2`, `ATOL_DERIVED 4e-1`,
`ATOL_RMSPE 1e-1`) so a future regression is caught.

---

## [0.3.7] — extended `synth` feature set (2026-11-10)

Goal: "implement all Stata `synth` features except graphics, keeping numerical
differences as close to machine precision as possible".  That literal target
was **corrected before execution** (AGENTS.md §0/§7): machine precision is not
physically attainable for RMSPE because `H = Xco' V Xco` is rank-deficient
(rank <= K << J), so the QP optimum is non-unique and Stata's C++ plugin stops
off the optimal face at `margin=0.005`.  The approved scope is A-E with
per-quantity measured grading.

### Added
* `unitnames()` — string labels on `W_weights` rows ONLY; all numbers unchanged.
* `var(period)` predictors — single period, `&` concatenation and
  `a(b)c` numlist windows; each window is ONE predictor (K counts windows).
  Verbatim Stata `e(V_matrix)` row names preserved in
  `SynthResult.stata_predictor_names`.
* `keep()` / `replace` — the stacked 5-column results `.dta`
  (`_Co_Number`, `_W_Weight`, `_Y_treated`, `_Y_synthetic`, `_time`). NOT a graph.
* `margin` / `maxiter` / `sigf` / `bound` exposed as validated parameters
  (defaults from `synth.ado:35-38`, not the stale 2014 help file).
* `missing_warnings` — the `-ignored for averaging` messages Stata's
  `missingchecker` prints; `method` / `optimizer_settings` for auditability.
* `nested` / `allopt` — algorithm-equivalent outer V search (Powell over the
  `synth_ll.ado:27` objective), NOT Stata's closed-source `ml model d0`.

### Fixed
* **Unit row ordering**: `e(W_weights)` rows now follow Stata's `levelsof`
  ascending order (`synth.ado:53,62-64`).  A year-major long panel's
  first-appearance order had silently permuted the rows; V was already exact
  (~1e-13) while W appeared to differ by 0.4-0.8.  See `error.md`.

### Measured grading (16 new live captures, `synth_features.json`)
| Quantity | Measured | Grade |
|---|---|---|
| `V_matrix` | <= 1.4e-13 on all 9 comparable cases | machine precision |
| `W_weights` | exactly 0 in 7/9 cases; worst 1.76e-1 in 2 degenerate donor pools | E2 overall |
| `X_balance` / `Y_synthetic` | 0 / 3e-14 in 7/9; worst 1.8e0 | follows W |
| `RMSPE` | <= 3.6e-4 on well-posed pools; worst 4.74e-1 | E2 |
| `nested allopt` W / RMSPE | dW = 0, dRMSPE = 3.5e-9 | near machine precision |
| `nested` | our loss 6.2580 < Stata 6.5268 (single-start `wrapml`) | E2, algorithm-equivalent |

**Correction to the 0.3.6 notes**: the claim "two identical Stata runs differ
by 1.471e-11" was data/setup-specific.  The extended capture ran the same
default command twice and got identical RMSPE (difference 0.0); `sigf(7)`
shifts RMSPE by 2.1e-3 while `roundmat()` keeps `e(W_weights)` identical.
The default path IS deterministic; E3 is still excluded as a whole-command
claim because of QP non-uniqueness, not a jittery reference.

Still refused: `figure` (graphics, explicitly out of scope), `synth2`'s
placebo/LOO, and any inferential quantity (Stata `synth` has no `e(V)`).

---

## [0.3.6] - 2026-11-10

### Added — `ws.synth` (B grade, evidence E2), plus the documentation pipeline fixes

This release publishes the synthetic-control work that was committed as `7aa470b`
(and the four subsequent `ovtest` / `prais` documentation commits) under a fresh
version number. PyPI 0.3.5 already carried `ws.synth`; 0.3.6 is the first release
whose source tree matches the full committed documentation set.

* **`ws.synth` / `SynthResult`** implement Stata `synth`'s DEFAULT path
  (regression-based V + inner constrained QP) and expose the six `e()` matrices
  verbatim: `V_matrix`, `W_weights`, `X_balance`, `RMSPE`, `Y_treated`,
  `Y_synthetic`, plus `gap`. No coefficient VCE or inference is fabricated.
* The two compiled Mata kernels were **solved exactly** by black-box
  identification against live StataNow 19.5: `normalize()` = sample SD (ddof=1)
  of `[treated | controls]`; `regsval()` = normalised sum of SQUARED per-period
  multivariate cross-sectional Regress coefficients. `scripts/verify_synth_mata_formulas.py`
  verifies both in pure Python without a Stata licence (4/4, ~8e-14).
* Six full-precision Stata captures committed in
  `tests/conformance/stata_fixtures/synth_*.json`; `StataCapture.capture_matrices()`
  added to the oracle; `tests/conformance/test_stata_synth.py` compares every
  quantity.
* **E2, measured bounds**: `|dV| <= 1e-10` (observed ~1e-13), `|dW| <= 1e-3`
  (observed 0 at Stata's 3-dp `roundmat()`), `|dRMSPE| <= 1e-2` (worst 5.6e-4).
  The P1 design's provisional `|dRMSPE| <= 1e-8` was **falsified by measurement**
  and widened (design S2: measure before writing): `H = Xco' V Xco` is
  rank-deficient, so the QP optimum is non-unique and Stata's C++ plugin stops
  off the optimal face at `margin=0.005`. **E3 / bit-for-bit is excluded** —
  Stata's own two identical runs differ by `1.471e-11` in RMSPE.
* Refused with `UnsupportedError`: `nested`/`allopt`, `synth2`, figures,
  `keep()`, placebo. Rank-deficient `Sxx` raises `ConsistencyError`.
* Registry: 96 entries (54 E3 / 27 E2 / 15 E1); `UNACCOUNTED FOR: 0`.
* API reference: 16 previously undocumented public names now have prose; the
  renderer emits the robust-VCE preamble itself, so a plain re-render no longer
  deletes it. EN/ZH README, GUIDE, API, USING_WITH_STATA, GAP_REGISTER and the
  [B-grade design spec](docs/superpowers/specs/2026-11-09-synth-b-design.md) are
  synced.
* Also in this release (from the four commits after `7aa470b`): `estat ovtest, rhs`
  collinearity notes and its guard fix, plus the `prais` iteration-log / rho
  investigation write-ups in `NOTES_AUDIT.md`.

Full suite at release: `pytest -q` green on the committed tree (5963 passed,
3 skipped, 0 failed); doc guards 77 passed; `twine check` PASSED on both
0.3.6 artifacts built from a clean `git archive HEAD` export.

**Release status (2026-11-10)**: this version bump, the changelog and the built
artifacts are committed locally. The external push is **NOT done**: GitHub
`git push` failed with `Connection was reset` / `Failed to connect to
github.com port 443` on three attempts (TCP/DNS reachable, TLS/HTTP blocked in
this environment), and `twine upload` failed with `Credential not found for API
token` (no `.pypirc`, no `TWINE_*`/`PYPI_API_TOKEN`, no keyring entry). PyPI
therefore still shows 0.3.5 as latest. Pushing 0.3.6 requires a network path
to GitHub and a PyPI API token, and must be done by the user. The 0.3.6 wheel
and sdist are in `dist/` (gitignored).

---

## [0.3.2] - 2026-11-09

### Fixed — 表格布局与格式的多样本复核（第 175–221 轮）

前几轮均在**单一捕获样本**上对齐表格。本轮把每张表拿到**多个不同 n、不同尺度、不同设定**上复核，
发现单一捕获掩盖的缺陷远比预期多。以下均为与实时 Stata 逐字符比对后修正。

#### 表格几何

* **`var_select_order` 的判定列右对齐到 55/65/75 列，星号不占宽度。** 此前使用起始列映射
  `{56: 49, 66: 59, 76: 69}`，那只是**满宽情形**；短值如 `5.574` 会少两个空格。
  根因是宽度计算没有 `rstrip("*")`。现 **n = 100/200/300/900/1500 全部一致**。
* **`var_stable` 的行几何。** 两种形态的左栏都结束于第 13 列；复数另加符号在第 15 列、
  虚部起于 17 列。此前复数行整体晚一列。现 **n = 60/200/900/1500 全部一致**。
* **`vec_stable` 的模数列**改用与 `var_stable` 相同的 0.1 阈值规则
  （≥0.1 用 6 位有效数字，<0.1 用 6 位小数），3/3 样本一致。
* **`dfuller` 的增强版表头。** `lags > 0` 时 banner 为 "Augmented Dickey-Fuller" 且
  **独占一行**，观测数移到 Variable 行。列位置由 `dfuller.ado` 的
  `col = tablen-14-3-maxlen+1` 决定，`_col()` 从 1 开始计。**8/8 组合一致**。
* **`overid` 的统计量右对齐到第 34 列**（此前固定两个空格，短值错位）。
* **`ovtest` 的 Prob 行与 F 行同宽**，不是固定缩进一个空格。
* **离散模型表头的 `=` 在第 70 列**，标签宽度按 `70 - _left_width` 派生
  （普通拟合 14、`xtlogit, re` 17、`truncreg` 落在 66）。

#### 数值格式

* **`estat summarize` 的列宽是 9 而非 8**，三个格式区间：≥1 用 7 位有效数字、
  <1 用 7 位小数去尾零、<1e-5 用两位尾数的科学计数法。
* **`var_wle` 的小 chi2 去掉前导零**（`0.1923409` → `.1923409`）。
* **`dwatson` 的统计量 <1 时用 7 位小数去尾零**（`.0070096`，而非 `.00701`）。
* **`zip`/`zinb` 的对数似然用 7 位有效数字**，其余 ML 命令用 8 位。
* **`estat ic` 的 `df` 列对吸收拟合计入常数**（`df_m + 1`）。

#### 数值正确性

* **`estat ic` 在吸收拟合后的 `e(ll_0)` 是"仅固定效应模型"的似然**，
  不是普通截距模型。此前用中心化 `tss` 得 −761.417，Stata 为 −353.98962。
* **`zip` 表头打印的 p 值是 `chi2.sf(chi2, df_m)`，不是 `e(p)`。**
  零膨胀族把 `e(p)` 存在 `rank-1` 自由度上（Stata 自身如此），
  两者对 zip 不同：`e(p) = 0.9727` 而表头应为 `0.6320`。
  **不修改 `e(p)`** —— 它是对的，只是显示约定不同。
* **`/lnalpha` 的 z 与 P 列因命令而异**：`zinb`/`zip` 有，`nbreg`/`xtpoisson` 无。

#### 多方程表结构

* **辅助参数排在每个方程块之后**，不是第一个块之内。
  `_stata_order` 的多方程分支提前返回，跳过了辅助参数规则，
  导致 `/lnalpha` 排在 `_cons` 之前、`_cons` 落进 inflate 块。
* **方程块的主标题 `cnt |` 会打印**（此前缺失），
  **每个 `_cons` 前的多余空标题行已消除** ——
  后者来自第 218 轮为 `xtreg` 因子块写的守卫，
  它对"上方无因子"的方程块也成立。

#### 名称与文案

* **`estat summarize` 表头写 Stata 命令名**：`reghdfe` → `areg`，并剥离 `, re` 之类的选项后缀。
* **`var_stable` 的两条稳定性提示**：`At least one eigenvalue is at least 1.0.`
  与 `VAR does not satisfy stability condition.`（原文案不同）。

### Notes

* 每处修正都附**多场景守卫**（新增 20 余个测试文件），且守卫在修复落地前会失败。
* **6 处剩余差异经查为数值路径差异**，不是格式问题：
  `estat vif` 的 1/VIF 第 9 位、`var_stable` 在 n≥300 时特征值第 9 位、
  VECM 系数末位、`zip`/`zinb` 系数第 7 位有效数字。
  这些**记录在 `options.md` 而非调格式掩盖**。
* **未实现的功能按要求记录跳过**：`bwselect`、`msetwo`、`synth`、`synth2`、
  `panel_serial`、`ztp`、`ztnb`、`teffects aipw` 等。
* `error.md` 新增第 27 条：几何对不上两次就该读 `.ado` 源码，不要第三次反推。

---

## [0.3.3] - 2026-11-09

### Added — `estat bgodfrey, nomiss0`

`bgodfrey.ado` declares `noMiss0` and passes it to its `Calc` subroutine under the macro name
`dm`, where the entire difference is three lines (180-184): the **default** replaces the
leading missing values of the lagged residual with zero and keeps the full sample, while
**`nomiss0`** leaves them missing so the auxiliary regression loses `p` rows.

Both paths are implemented because they produce different statistics from the same data,
measured on a 200-row series:

| lag | default | `nomiss0` |
|---|---|---|
| 1 | 187.976 | **191.674** |
| 2 | 188.371 | **191.009** |

The statistic is `e(N) * e(r2)` with `e(N)` the **auxiliary** regression's observation count,
which is why shortening the sample by `p` changes the statistic itself and not only its
degrees of freedom.

```python
ws.estat_bgodfrey(fit, lags=(1, 2))                 # default: zero-fill
ws.estat_bgodfrey(fit, lags=(1, 2), nomiss0=True)   # keep them missing
```

Verified against a live Stata at three sample sizes and three lag orders: **6 of 6
byte-identical across both modes**. Eight new guards, one of which asserts the two modes must
disagree — a future refactor that merges the paths would fail it immediately.

---

## [0.3.4] - 2026-11-09

### Fixed — `prais ..., corc` printed the wrong table

The **estimates** for `corc` had been right since round 170 — coefficients, `rho` and standard
errors all matched Stata. The **table** around them did not. Comparing a live
`prais consumption temp price income, corc` against the package showed six differences:

| item | Stata | package (before) |
|---|---|---|
| banner | `Cochrane–Orcutt AR(1) regression` | `Prais–Winsten ...` |
| leading blank lines | none | **two** |
| `Number of obs` | **29** | 30 |
| `Total` df | **28** | 29 |
| `Total` MS | **.002589018** | .002499741 |
| `Adj R-squared` | **0.6068** | 0.5927 |
| coefficient rows | `_cons` **last** | `_cons` **first** |

**The statistic block was computed on the wrong sample size.** `corc` drops the transformed first
observation, so it fits `N-1` rows and its total degrees of freedom are `N-2`. Every statistic
that divides by them shifts. RSS, MSS and R-squared never depended on that, which is why the
numbers looked right while the summary did not.

**The banner and the leading blank lines were hard-coded** for the Prais–Winsten variant.

**The coefficient row order was wrong for BOTH variants.** The design matrix carries the constant
first, so iterating the parameter names put `_cons` at the TOP of every `prais` table. Stata's
`e(b)` follows the **written formula order** and puts `_cons` last:

```
prais consumption temp price income  ->  temp, price, income, _cons
prais consumption price income temp  ->  price, income, temp, _cons
```

The two variants are now byte-identical to a live capture, 19 lines each.

### Notes

* A pinned fixture in `tests/test_prais_convergence.py` carried the wrong row order because it had
  been transcribed from the package's own output rather than from a live capture — the failure
  mode `error.md` already records. It now carries the captured table.
* New result attributes: `PraisResult.df_total` and `PraisResult.corc`.
* Eight new guards; `tests/test_prais_corc_table.py` pins the banner, the leading lines, the two
  sample sizes, the two adjusted R-squared values and the row order for both variants.

### Known, unchanged

The `corc` estimates themselves were already exact and are untouched. Six numerical differences
recorded in `options.md` (the `estat vif` 1/VIF ninth figure, `var_stable` eigenvalues at n >= 300,
VECM last digit, `zip`/`zinb` seventh figure) are unrelated to this release and remain open.

---

## [0.3.5] - 2026-11-10

### Fixed — `estat ovtest, rhs`, two defects in the same command

**A model with three or more indicators raised instead of reporting.** The guard compared the number
of generated power columns (three per continuous regressor) against the count of every non-constant
name, dummies included, so one continuous variable beside a two-level factor read `3 <= 3` and the
command refused:

```
reg y x1 i.grp      Stata  F(3, 293) = 0.17      package  ValueError
```

`ovtest.ado` refuses only a model with NO continuous regressor — that is what its message says. The
guard now derives the count from the power columns themselves.

**The auxiliary model was assembled in the wrong order.** `ovtest.ado:420` is

```stata
`ver' _regress `lhs' `zlist' `rhs' `wgtexp'
```

so the generated powers enter BEFORE the user's own regressors, and `_regress` omits any column the
earlier ones can reproduce. Testing the powers against the finished model gives a different answer
whenever a user variable duplicates a power — measured on `grilic.dta` with `expr2 = expr^2`:

| | F | p |
|---|---|---|
| Stata | `F(11, 741) = 1.73` | `0.0626` |
| powers last (wrong) | `F(10, 741) = 1.27` | `0.2421` |
| powers first (correct) | `F(11, 741) = 1.73` | `0.0626` |

The package had been reporting `F(12, 739) = 1.9e+26`: with `expr2` and `expr^2` both in the design
the auxiliary matrix is singular (condition number 2e10) and the Wald form inverts it.

Order also explains why the reported `df` is 11 rather than 17 — `test zlist` tests only the powers,
while the regression carries twelve powers plus six regressors minus the two omissions.

### Notes

* Both fixes were found by **reading `ovtest.ado`**, not by tuning: four attempts to infer the rule
  numerically failed because the two candidate omissions differ in projection residual by only
  `4.7e-08` and `6.3e-08`. The ordering separates them and is stated in one line of the source.
* Verified against a live Stata on ten specifications across `grilic.dta` and synthetic data.
* Nine new guards; `tests/test_ovtest_rhs_design_order.py` pins the design order, the singularity
  threshold (statistic must stay below 100) and the indicator handling.

---

## [0.3.7]

### Added — `ws.synth`: Stata's synthetic control, default path (evidence E2)

Implements Stata `synth`'s default (regression-based V + inner constrained QP)
path as a frozen `SynthResult` dataclass exposing the six `e()` matrices
verbatim: `V_matrix`, `W_weights`, `X_balance`, `RMSPE`, `Y_treated`,
`Y_synthetic`, plus `gap`.  No coefficient VCE, standard errors or inference
are fabricated — Stata's synth has none.

The two compiled Mata kernels previously filed as "information unavailable"
were **solved exactly** by black-box identification against live StataNow 19.5
(P0, 2026-11-09): `normalize()` is the sample SD (ddof=1) of
`[treated | controls]`; `regsval()` is the normalised sum of SQUARED
per-period multivariate cross-sectional Regress coefficients.  `e(V_matrix)` is
directly exportable and `regsval` is a deterministic pure function of its
four matrix arguments.  `scripts/verify_synth_mata_formulas.py` verifies both
in pure Python without a Stata licence.

Six full-precision `e()` captures (StataNow 19.5 MP / `synth.ado` 0.0.8) are
committed in `tests/conformance/stata_fixtures/synth_*.json` and compared in
`tests/conformance/test_stata_synth.py`.  **Measured** E2 bounds across all
six: `|dV| <= 1e-10` (observed ~1e-13), `|dW| <= 1e-3` (observed **0** at
Stata's 3-dp `roundmat()`), `|dX_balance|`/`|dY_*| <= 1e-3`,
`|dRMSPE| <= 1e-2` (worst 5.6e-4).

**E3 is explicitly excluded.** `H = Xco' V Xco` has rank `<= K << J`, so the
QP optimum is non-unique; Stata's C++ `synthopt.plugin` stops off the optimal
face at `margin=0.005`, while scipy's SLSQP solves it more tightly.  Stata's
own two identical runs already differ by `1.471e-11` in RMSPE.  The P1
design's provisional `|dRMSPE| <= 1e-8` was **falsified by measurement** and
widened to the observed bound (design S2: measure before writing).

Refused with `UnsupportedError`: `nested`/`allopt` (Stata's closed-source `ml`
optimiser), `synth2`, figures, `keep()`, placebo.  Rank-deficient `Sxx` is
refused with `ConsistencyError` (Stata's `invsym()` sweep order is not
reproduced).  Registry: 95 -> **96 entries, E3 54 / E2 27 / E1 15**.  The
four "absence guards" were deliberately retired/converted as their own
docstrings instructed.  See
[the B-grade design spec](docs/superpowers/specs/2026-11-09-synth-b-design.md).

REA reverse engineering was evaluated and **not used**: `rea-agents@6.5.0`
has zero support for Stata Mata `.mlib` bytecode, and all four native engines
(Hopper/Ghidra/IDA/JADX) are absent on this machine.  The algorithm was
recovered from the readable 931-line `synth.ado` + live-Stata oracle instead.

### Fixed — v3 report audit: twelve real defects, eleven claims that did not reproduce

The `westata_vs_Stata_替代评估报告_v3.md` audit produced both kinds of result, and the second kind
took as much work to establish as the first.

REAL DEFECTS FOUND AND FIXED:

* **`prais, corc` standard errors were up to 4.7% wrong.** The final residual variance was computed
  from the Prais-Winsten transform for BOTH variants, but `corc` drops the transformed first
  observation instead of scaling it by sqrt(1-rho^2) -- which changes the first row of the design
  AND the row count. Coefficients and rho had always matched; every z, p and interval was wrong.
* **`IPW.from_formula` could not run at all.** `_LogitPropensity` prepended a constant
  unconditionally while `_prepare` already emitted one through patsy, so the logit had a duplicate
  column, a singular Hessian, and raised "did not converge in 100 iterations". Raising maxiter
  changed only the number in the message.
* **`nbreg` stopped in a local optimum.** A single BFGS run landed at alpha = 1.05 with log
  likelihood -302 where Stata reaches alpha = 1.03e-09 and -196. The likelihood was never wrong --
  fixed alpha = 1e-09 gives -196.129752 -- so the fit now restarts from several dispersions and
  keeps the best. Two constraints came out of measurement: the start list stops at 1e-9 (below it
  the gamma terms cancel catastrophically and 1e-12 reports a SPURIOUSLY HIGHER likelihood), and
  the improvement threshold is 1e-3 (a genuine interior optimum was otherwise displaced by a
  boundary artefact).
* **`nbreg`'s `e(df_m)` did not net out `k_aux`**, so the header read "LR chi2(2)" beside a
  statistic whose p-value used one degree of freedom.
* **`nbreg`'s `LR test of alpha=0` compared against the constant-only model** instead of the
  Poisson fit, printing 69.88 where Stata prints 0.00 -- a model test wearing the dispersion test's
  label.
* **A boundary dispersion reported a standard error.** At alpha -> 0 the observed information is
  rank-deficient; Stata prints "." for the SE and leaves the interval blank.
* **`fevd_table` omitted Stata's all-zero step-0 row**, shifting every value against the wrong Step
  label. Two call sites and five test references had encoded the same off-by-one.
* **`irf_table` defaulted to a single column** instead of one per (impulse, response) pair, and
  once widened its column order was the array's, not Stata's.
* **`summarize` was missing its leading blank line**, which cost a quarter of the line-match ratio
  on every `predict ...; summarize ...` case.
* **A plain `regress` did not close its coefficient table**, so every ordinary regression ended one
  line short of Stata's.
* **`DIDRegress.n_used` read 0 until `fit`**, even though listwise deletion depends only on which
  cells are missing.

CLAIMS THAT DID NOT REPRODUCE, each verified against a live Stata:

* "`PanelRegressFE.fit(cov_type=...)` fails entirely on linearmodels 7.x" -- on 7.1 all three of
  `robust`/`HC1`/`cluster` succeed and produce different standard errors, so the variance is
  genuinely computed;
* "the integer factor `C(m)` is not expanded" -- it expands to 12 parameters with F = 1.4245
  against Stata's 1.42 and R-squared 0.1061 against 0.1061;
* "`estat endogenous` scores 0.00" -- 6 of 6 lines match;
* "`predict lev` / `predict p` / `margins, dydx(*)` score 0.00" -- all match exactly;
* "weighted `logit, or` is missing its closing rule" -- the rule is present and every digit matches;
* "`from_formula`'s first parameter should be a formula string" -- `SeeminglyUnrelatedRegress` takes a LIST of equations
  and the `teffects` family mirrors Stata's `(y) (t) (x)` two-formula syntax; a single formula
  cannot express either, so this is structure rather than a defect.

### Added — `wald_test` accepts a constraint string

`result.wald_test("s = 0")` raised `ValueError: could not convert string to float` where statsmodels
accepts a formula-like expression. The parsing already existed on `result.test()`, which speaks
Stata's constraint syntax and returns the same `statistic`/`pvalue`/`df_denom` shape, so the string
form now delegates to it. A matrix argument is unchanged, including the shape check.

### Added — `cov_type="robust"`, mapped per command family

The report's section 4 item (5): the same word meant three different things and `cov_type="robust"`
was rejected outright. The mapping is genuinely per-family, so it lives in two places --
`regress` maps ROBUST to HC1, `ivregress` maps it to HC0 (which is what
`ivregress ..., vce(robust)` computes). The result stores the CANONICAL name, because echoing an
alias would reproduce the confusion the report describes.

### Added — `PraisResult` implements `conf_int` / `cov_params` / `summary`

It carried its bounds privately (`_conf_int`) and exposed nothing, so `result.conf_int()` raised
AttributeError while every `StataResults` answered it. `cov_params()` reports the off-diagonals as
NaN rather than zero: only the diagonal was ever stored, and a zero would assert the estimates are
uncorrelated.

### Fixed — `IRF` and `FEVD` tables match Stata character for character

`irf_table` now prints one column per (impulse, response) pair, in Stata's order (impulse outer,
NOT the array's `[step, response, impulse]` layout), with header geometry measured so all eight
lines are byte-identical. `fevd_table` prepends Stata's all-zero step-0 row.

### Changed — `summary()` now defaults to Stata's layout

`result.summary()` and `render_summary(result)` defaulted to `style="statsmodels"`, so a plain
`regress` fit printed a statsmodels table while a `var` or `sureg` fit printed Stata's -- three of
the five `summary` methods in the package already defaulted to `"stata"`, and only the shared
`StataResults` path and the module-level renderer lagged behind.

Both now default to `"stata"`. **This is a behaviour change for callers who relied on the default**:
the statsmodels table is still available, but it must be asked for by name.

```python
r.summary()                      # Stata's table (was: statsmodels')
r.summary(style="statsmodels")   # the previous default
```

Tests that assert statsmodels-only spellings (`coef`, `AIC:`, `No. Observations:`,
`R-squared:`, `std err`) now pass `style="statsmodels"` explicitly, so each one names the surface
it is checking instead of depending on whichever default is in force.

### Fixed — output blocks that were one blank line, rule or row away from Stata

A systematic check of every renderer's RAW prefix (`str(out)[0]`) plus a line-by-line comparison
against live Stata found twelve blocks that were missing structure. In each case the **numbers were
already right**, which is why the shape had gone unexamined.

| Block | Was | Now |
|---|---|---|
| `estat ic` | no rules at all | three 77-wide rules; 9 lines |
| `estat endogenous` | no leading blank | exact |
| `estat bgodfrey` | no leading blank; whole table off by one row | exact |
| `estat dwatson` | no leading blank; six decimals, not six figures | exact |
| `estat vif` | no leading blank | exact |
| `estat imtest` | no blank after the title, no rules | 12 lines, exact |
| `estat summarize` | no blank after the header, no closing rule | 11 lines, exact |
| `margins` | 10 lines where Stata prints 14 | exact |
| `lincom` | no leading blank | exact |
| `contrast` | 9 lines where Stata prints 12 | exact |
| `test()` | no leading blank | exact |
| ML summaries (`logit`, `probit`) | no leading blank | exact |

The last one had a cause worth recording: the ML branch **explicitly deleted** every leading blank
line, on a comment claiming "Stata's header starts with the banner line and has no leading blank".
A live `logit rns s expr tenure, nolog` starts with a newline. Two earlier attempts to *add* the
blank upstream were silently undone by that strip; it was found by tracing executed line numbers
rather than by reading the source.

### Fixed — `teffects`: four estimation errors, all from a missing constant or a discarded tie

These were not layout problems. Each made the reported effect wrong.

| Command | Reported | Stata | Cause |
|---|---|---|---|
| `teffects ipw` ATE | 1589.9166 | **1641.315** | treatment logit fitted without an intercept (3.1% error) |
| `teffects aipw` ATE | 1616.9959 | **1619.053** | outcome regression fitted without an intercept |
| `teffects ra` ATE | 1679.0065 | **1621.583** | per-arm regression fitted without an intercept (3.5%) |
| `teffects nnmatch` ATE | 2039.4582 | **1906.126** | only the k-th nearest neighbour kept; Stata keeps every TIED neighbour (7%) |

The nnmatch cause was found by exporting Stata's own match set with
`teffects nnmatch ..., generate(q_)`: it writes **eight** variables on the reference data (`q_2`
populated for 90 rows, `q_3` for 42, …), so ties are real. Averaging each unit's matched set
equally, ties included, reproduces both estimands to the printed digit — ATE 1906.1262, ATET
2453.0763, and nn(1) through nn(5) all match.

The intercept omissions had one shared subtlety: `from_formula` builds the design through patsy,
which already emits an `Intercept` column, while a caller passing arrays does not. Adding a second
constant made the cross-product singular and broke 21 tests; `_has_intercept` now decides.

### Added — `ereturn list`

`result.ereturn_list()` renders Stata's four-block dump (scalars, macros, matrices, functions) and
matches a live run **34 of 34 lines**. `format_ereturn_list(result)` now delegates to it — the two
had drifted apart (38 lines against 34, no leading blank, a different scalar order, an extra
`e(sigma)` row), and the method is the one that was measured.

Only an ordinary `regress` has a measured published-scalar set; other commands keep every scalar
rather than having rows dropped on a guess. `e(cmdline)` stays absent on purpose: it records the
command **as the user typed it**, and inventing one would be a fabricated value.

### Fixed — `e(F)` is the mean-square ratio, which is what Stata stores

`e(F)` was computed through the Wald form, which is algebraically identical for a non-robust
covariance but not bit for bit. Stata's own `e(F)` **is** `(e(mss)/e(df_m)) / (e(rss)/e(df_r))` —
recomputing it inside Stata from those macros reproduces it to all sixteen digits — so a classical
fit now uses the ratio and robust or clustered fits keep the Wald form.

An earlier attempt at this was reverted after it appeared to break factor models; the apparent
break was a measurement error (a hand-picked column subset), and the two forms were then confirmed
to agree to 3e-15 on a plain regressor and 6e-14 on a factor model.

### Fixed — `xtnbreg`, `xtpoisson`, `xtlogit` and the factor syntax

* `xtlogit y x1 i.year` could not be written at all: `_panel_frame` moves the time column into the
  index, so a formula naming it failed with `NameError`. The index levels are now exposed to patsy
  when -- and only when -- the formula mentions one, which is what keeps listwise deletion intact.
* Factor level labels were right-aligned; the indent is `name_width - 1 - len(text)`, measured from
  two live captures (`Foreign` and `1971`) that disagree with any single fixed-width rule.
* Random-effects rows no longer leak into the conditional variant. The test was a substring match
  on `"re"`, which also matches the word "reg**re**ssion".
* A count model's random effect is **Gamma**, not Gaussian, and it is closed form, so there is no
  "Integration method" row; a conditional fit prints neither distribution nor integration rows.
* `xtnbreg, re` is **not implemented**. It accepts only `method='fe'`, with a clear
  `UnsupportedError`. Stata's random-effects variant needs a Beta negative-binomial mixture; the
  specification is read from `xtnbreg.sthlp:172-180` and a verified group-level likelihood
  prototype is in `tests/test_xtnbreg_beta_likelihood_prototype.py`, but the estimator around it
  (joint optimisation of `(b, r, s)`, observed-information covariance, the Beta table) is not done.

### Fixed — `predict` aliases, `summary(first=)` and factor names

`predict lev`/`p`/`resid`/`r` are accepted as Stata's spellings of `leverage`/`pr`/`residuals`;
`summary(first=True)` renders the first-stage block for `ivregress ..., first`; `C(var)[T.level]`
column names are parsed rather than splitting on `(`.

### Known limitation (not fixed, recorded)

* `synth` / `synth2`: the core is Mata bytecode with no readable source in the installation.
* `panel_serial`: no `.ado` file exists; Stata itself raises `r(111)`.
* `rd_robust` automatic bandwidth selection, `teffects` AI-robust variance, `arimasoc`: unimplemented.
* Numeric differences characterised and deliberately not chased: the last digit of a `logit ..., or`
  odds ratio and of an `ologit` cut point, where both implementation's likelihoods agree to fifteen
  digits and only the optimiser's stopping point differs.

### Fixed — `estat imtest, white` reported one degree of freedom too many

`result.estat_information_matrix_test(white=True)` disagreed with Stata's `estat imtest, white`.
The statistic was right; the **degrees of freedom** were not, and that changed
the p-value and the verdict.

`imtest.ado:101` regresses the squared residual on ``rhs rhs2``, where ``rhs2``
holds ``x_i*x_j`` for every pair. The ``rhs2`` block therefore contains
``x_i^2`` for every regressor — and an indicator satisfies ``x^2 == x``, so its
square is **exactly collinear** with the regressor itself. Stata's ``_regress``
drops it and reports the reduced ``e(df_m)``. The package counted nominal
columns instead:

| on `regress mpg weight foreign` | Stata | before | after |
|---|---|---|---|
| White `chi2` | 9.7941482778 | 9.7941482778 | 9.7941482778 |
| White `df` | **4** | **5 (wrong)** | **4** |
| p-value | 0.0440 | 0.0813 | 0.0440 |

`chi2tail(d, x)` rises with `d`, so the extra degree of freedom **nearly doubled
the p-value** and moved a 5%-level rejection to a non-rejection. Six nominal
auxiliary columns do not imply six degrees of freedom.

The same rule applies to all four decomposition components, which also route
through ``e(df_m)``; ``df_t`` was 8 against Stata's 7 for the same reason. Both
now use ``np.linalg.matrix_rank(design) - 1``.

**A precision caveat, recorded rather than emulated.** ``imtest.ado:35`` sets
``local type = cond("`double'" != "", "double", "float")``, so Stata's DEFAULT
run is single precision and its own two captures differ around the 8th
significant digit: ``9.794147910432786`` (default) against
``9.794148277797737`` (``, double``). This module computes in double, so it
agrees with ``estat imtest, white double`` to 1e-12 and with the default only to
~1e-8. That is deliberate — reproducing float32 accumulation bit-for-bit would
make the answer depend on summation order, which is a property of Stata's
storage type rather than of the statistic. Both columns are committed so the
difference stays documented instead of argued about.

**Verification.** ``scripts/capture_imtest_fixtures.py`` runs a real StataNow
19.5 and commits 20 cases to
``tests/conformance/stata_fixtures/imtest_auto.json``: five models × {float
default, double} × {``,white``, decomposition}, spanning a single continuous
regressor, three continuous regressors (no column collapses), an indicator, a
price equation, and a two-indicator model. All ten ``r()`` scalars match
``, double`` at ``rel < 1e-9``. The df guard has two controls: a
continuous-only model must keep its nominal df (9), and a two-indicator model
must collapse more than one column (14, against 28 nominal). Mutation check: put
``shape[1] - 1`` back and five tests go red.

### Fixed — `estat hettest` did not match Stata (`method="iid"` and the default)

`result.estat_heteroskedasticity_test()` and `result.estat_heteroskedasticity_test(method="iid")` returned numbers
that disagreed with Stata's `estat hettest` / `estat hettest, iid`. The cause was
not arithmetic — the auxiliary regression, the statistic formulas and the
standardisation were all right. It was **which columns the auxiliary regression
used**.

`hettest.ado:110-115` says, in the clearest possible terms:

```stata
if "`varlist'" == "" {    // use fitted values
    tempvar z
    qui _predict double `z' if `touse'
    local varlist `z'
}
```

The package treated `variables=None` as "every regressor" instead. On
`regress mpg weight foreign` those two readings give:

| call | Stata | westata (before) | westata (now) |
|---|---|---|---|
| `estat hettest` | 7.8901385636, chi2(1) | 24.1734740727, chi2(2) | 7.8901385636, chi2(1) |
| `estat hettest, iid` | 2.5303870865, chi2(1) | 7.7524933353, chi2(2) | 2.5303870865, chi2(1) |
| `estat hettest, rhs` | 24.1734740727, chi2(2) | *(unreachable)* | 24.1734740727, chi2(2) |

Both numbers look like ordinary test statistics, which is what made this
survive: nothing errored, and no existing test could catch it because the test
suite compared against a second hand-transcription of the same ado — written
from the same misreading, so test and code agreed with each other and disagreed
with Stata.

Four more defects came out of checking the same ado line by line:

* **`rhs` was not implemented.** It is how Stata asks for the multi-regressor
  test, and without it the `rhs` column above had no spelling at all.
* **A varlist names SOURCE variables.** `estat hettest rep78` after
  `regress mpg weight i.rep78` regresses on the raw 1-5 column: chi2(1) =
  12.7679378754. The `e(b)` dummies give 24.3032013861 on chi2(5). Naming
  design columns only made the raw-variable spelling unreachable.
* **Weights were ignored.** `hettest.ado:103-105,138` passes `` `wgt' `` to
  `_regress`, so the auxiliary regression is weighted too. On an `aweight=rep78`
  fit the iid statistic is 3.5160742742 (not 2.5303870865) and `fstat`'s
  denominator is 67 (not 72); on `fweight`/`iweight`, `e(N)` is `sum(w)` = 235,
  so `df_r` is 233.
* **`noconstant` was not refused.** Stata answers `estat hettest` after
  `regress, noconstant` with r(301), "not appropriate after regress, nocons".

And one behaviour that looked like a bug but is Stata's:
**`mtest()` is silently dropped for a single-regressor auxiliary regression**
(`hettest.ado:126-128`). Since the no-varlist default is a single column, the
package was returning a `mtest` family where Stata returns only the simultaneous
test and no `r(mtest)` matrix at all. `estat_heteroskedasticity_test(mtest=...)` now does the
same; pass `rhs=True` to get a family.

**How this was verified.** `scripts/capture_hettest_fixtures.py` runs
`tests/data/auto.dta` through real StataNow 19.5 and commits 90 cases to
`tests/conformance/stata_fixtures/hettest_auto.json`: three models ×
{fitted, rhs, explicit varlist} × {normal, iid, fstat}, the four weight types,
two factor-variable models, the `r(mtest)` family for two models, and the three
refusals. All 90 match to `rel < 1e-9`. The tests read that file, so they can no
longer pass by agreeing with the implementation's own reading of the ado.

## [0.2.0] — 2026-11-06

Aligns the package with the v2 gap report (`westata_vs_Stata_差距评估报告_v2.md`): its four P0
findings and most of its P1s, each measured against a live StataNow run.

### Fixed — four P0s

- **Panel clustered standard errors.** The `(n, 1)` form was refused outright, which is the
  form `linearmodels` itself accepts. `lin_1992` now matches Stata to every printed digit:
  `ltlan .154461106203`, `ltwlab .060334025167`, `ltpow .058925780613`. The report described
  this as "all paths broken"; 1-D arrays and `cov_type="robust"` already worked, and I initially
  said they were 3.7x off because I compared by POSITION rather than by name.
- **`estat ovtest, rhs`** counted each indicator as two test columns. `grilic` with two dummies
  went from `F(11, 741) = 5.21` to Stata's `F(9, 743) = 2.03`.
- **`margins, atmeans` under fweight** took the means before expanding the weights, so the
  `At:` block showed `.3333` where Stata prints `.0495229` and the child MEM was 18% off.
  All five means and both MEMs now match character for character.
- **`df_gls`** still does not match, and is recorded rather than shipped: the report says it
  omits the division by the standard error, but it already divides — the statistic has the
  wrong SIGN (`+0.806` against `-1.284`), and a grid over the detrending parameters never got
  closer than `-0.1188`. `df_gls` is builtin in this Stata, so its source cannot be read.

### Fixed — P1s

- **`teffects psmatch caliper()`**, and `nn(1)`–`nn(5)` exact. The `nn(3)` gap blamed on a
  "tie-handling difference" was a tie tolerance too wide by one order of magnitude: `1e-6`
  merged two controls 6e-7 apart, `1e-9` separates them.
- **`prais ..., corc`**: Cochrane-Orcutt drops the first observation where Prais-Winsten scales
  it, so both coefficients and rho differ; slopes now agree to 8 significant digits.
- **`margins, dydx(*)`**: the wildcard form, which used to raise `KeyError: column '*'`.
- **`ivregress ..., first`**: the first-stage regression table, `result.first_stage()`, 14/14
  lines identical. `estat firststage` and it are different outputs and both are kept.
- **`esttab` text output**: `ws.etable_as_stata(...)`, 12/12 lines identical, including stars
  that hang past the aligned number and a constant printed LAST.
- **`xtreg, mle`**: a different estimator from `xtreg, re`, not a variant — `sigma_u` differs by
  60%. Log-likelihood agrees to 9 significant figures.
- **`vec_rank`**: the 5% critical-value table was indexed by nothing, so a three-variable system
  printed `nan`; `lags(2)` statistics now reproduce Stata exactly after finding that lagged
  differences belong in BOTH residualisations.

### Added — statsmodels ecosystem surface

`res.t_test`, `res.f_test`, `res.get_influence` and `res.model`, each verified against
statsmodels itself (`t = 7.1974807336` both sides). Plus `beta_labelled`/`alpha_labelled` and
`resid_series`/`fitted_series`: the report wanted those attributes to CHANGE TYPE, but an
existing test failed with `KeyError: (0, 0)` the moment that was tried, so the labelled views are
additional names instead. `cov_params()` still returns an ndarray, by explicit user instruction.

### Known limitation (not fixed, recorded)

`rd_robust` bandwidth selection: the algorithm is transcribed from `rdbwselect.ado` and two
helpers are exact, but the selector lands 6x off and is NOT wired in. `rd_robust` still refuses
to guess. Three-variable `vec_rank` remains 15% high after QR+SVD removed an impossible >1
eigenvalue. `synth`/`synth2` are absent: the function that builds V lives only in
`lsynth_mata_subr.mlib`.

## [0.1.0] — 2026-11-06

A minor bump rather than a patch: the public surface grew, and several outputs that
0.0.6 printed were wrong and now differ from it.

### Added — eight modules that did not exist

| name | Stata command | note |
|---|---|---|
| `summarize` | `summarize` | the plain six-column table; `estat_summarize` is the estimation-sample variant and could not substitute |
| `treatment_effects_nnmatch` | `teffects nnmatch` | the whole estimator was missing, not just `caliper()` |
| `treatment_effects_psmatch` | `teffects psmatch` | all-controls-at-the-k-th-distance tie rule |
| `treatment_balance_summarize` | `tebalance summarize` | 7 of 8 covariates exact; `age` differs and is documented |
| `rcm` | `rcm` | exact when `selected=` is supplied; the forward search is not aligned |
| `rd_robust` | `rd_robust` | point estimate exact; robust SE not reproducible (compiled `lrobust.mlib`) |
| `MultinomialLogit` | `mlogit` | base-outcome block inserted, not dropped |
| `var_granger` | `var_granger` | 10/10 rows character-exact |
| `format_ereturn_list` | `ereturn list` | the four-block dump |

`ws.summarize` also unblocks report cases C04-04, C05-08 and C09-04, which all ended
with "you have to summarize yourself" -- none of them named the missing command.

### Fixed — numerics

- `estat firststage` reported the wrong denominator: `F(1,20) = 17967.770` against
  Stata's `F(1,21) = 18866.2`, **5% off**. The denominator is
  `N - rank - (n_instruments - 1)`; the old formula matched two-instrument fits and
  was one too low on every single-instrument one.
- `vec_rank lags(1)` was refused for six rounds on the theory that Stata "searches a
  different space". At one lag there are no lagged differences to regress out, so both
  sides are residualised on a constant alone; computed directly it reproduces Stata's
  eigenvalues `.64575/.00769` and trace `172.5034/1.2744` exactly.
- `logit ..., or` (previously absent), and `margins` elasticities, which used
  `mean(dy)*mean(f)` where Stata uses `mean(dy*f)` -- 0.2% low.
- `VAR`/`var_wle` lag labels printed `L.` for lag 1 where Stata prints `L1.`.

### Fixed — layout, each measured against a live reference

- plain `regress` printed a stray `Linear regression` banner; the ANSI/ANOVA branch
  rebuilt the line list and re-inserted it, so suppressing it at the earlier append
  point had no effect. `regress y k` now opens directly at `Source | SS df MS`.
- `estat ic`: log-likelihoods printed five decimals where Stata prints four, and the
  outer rules carried a `+` column that Stata does not print.
- `estat overid`: Sargan used `%8.5f` and Basmann `%8.4f`, so the two rows disagreed
  with each other and neither matched Stata's six decimals.
- `estat endogenous`, `test`, `lincom`: indentation off by one or two columns.
- `newey_west` prints `Newey–West` with an EN-DASH; an ASCII hyphen compares unequal while
  looking identical in a diff.

### Documentation

`docs/API.md` and `docs/API.zh-CN.md` regenerated: 154 exports, **202/202 prose
entries (100%)**, up from 174. 28 names had no prose -- the eight modules above plus
20 VAR/VECM and postestimation functions that had been exported for many rounds
without being documented.

### Known limitation (not fixed, recorded)

`cov_params()` still returns an `ndarray` rather than a DataFrame, by the user's
explicit instruction.

Not reproduced, each traced to a mechanism rather than left unexplained:
`synth`/`synth2` (V is built by a function that lives only in `lsynth_mata_subr.mlib`
and depends on the outcome paths as well as the predictors), `rd_robust` robust SE,
`teffects ra` SE (the sandwich is inside the builtin `gmm`), `panel_serial` (absent from
both ado paths), and `rcm`'s automatic model search (a different regression setup, not
a different search space).

## [0.0.6] — 2026-11-04

### Fixed — `xtlogit, re` reported `e(sigma_u)` 150x too large

`xtlogit, re` returned `e(sigma_u) = .0037` where Stata reports `.0000243`, and
`/lnsig2u = -11.18` against Stata's `-21.25`. The estimator was fine; the adaptive
Gauss-Hermite integrator it shares with `xtprobit, re` and `xttobit` was not.

`_adaptive_log_integral_batch` re-centres each panel and evaluates at
`sqrt(2)*scale*x + mu`, so its log integrand has to carry the importance ratio between that
proposal and the prior:

```
log f(tau) - 0.5*log(pi) + log w
           - log(sigma) + log(scale)      <- Jacobian of u -> x
           - 0.5*(tau/sigma)**2 + x**2    <- proposal over prior
```

It carried `-log(sigma) - 0.5*log(2*pi)` instead — `log(scale)` was missing. That made the
fixed-point iteration run the wrong way: each pass narrowed the scale, which narrowed the
effective weights, which narrowed the scale again. Measured trace: `.7071, .5774, .5,
.4472, ... .18`, never settling. As `sigma -> 0` the objective grew to ~`1e8`, so the
optimiser stopped at `lnsig2u = -11.18` instead of near `-21`.

How it was pinned down: a **constant** conditional log-likelihood must integrate to that
constant for every sigma, because the Gaussian integrates to one. The old code returned
`-5.0055` at `sigma = 1` and `-1205` at `sigma = 1e-8`. Working that closed form backwards
gave the missing terms.

Verification is against closed forms and `scipy.integrate.quad`, not against the previous
output:

| check | result |
|---|---|
| constant integrand, sigma 1.5 / 1 / 0.5 / 0.01 / 1e-4 | returns the constant exactly |
| Gaussian (centred, off-centre) and logistic vs `quad` | ~1e-16 |
| `xtlogit, re`, real random effect | `sigma_u` 2.4047049 vs Stata 2.4040464; `ll` matches to 6 d.p. |
| `xtprobit, re`, same frame | 1.3880278 vs 1.3879297 |
| `xttobit`, same frame | 1.2921733 vs 1.2921733 (identical) |

On a frame where the random effect is genuinely absent, `sigma_u` now stays below `1e-5`
and `e(ll)` equals the pooled logit's likelihood, which is the correct limit as
`sigma_u -> 0`.

Two things worth reading in `docs/GAP_REGISTER.md` §8.5:

* **A guard that passes against the buggy code is not a guard.** The first convergence tests
  used a frame with `sigma_u ~ 2.4` and passed unchanged against the pre-fix file, because
  the two versions agree there. The defect only appears as the variance goes to zero. The
  tests were moved to the frame where it was observed and re-checked: 2 of 3 fail against
  the old code.
* On the scan frame the residual `sigma_u` difference is a **flat likelihood**, not an
  error: `lnsig2u = -25, -30, -40` all give the same `ll`, and that value equals the pooled
  logit's likelihood exactly. Every `sigma_u` on that plateau is equally correct.

## [0.0.5] — 2026-11-04

### Fixed — every estimator table now matches Stata's rendered layout (59/59)

`scripts/scan_all_layouts.py` runs each command in a real Stata session and diffs its
printed table against what `summary(style="stata")` produces, line by line. **59 scan
specifications, 59 matching** — covering all 53 registered estimation commands plus their
variants. `MATCH` means character-identical; `SKELETON` means the same text skeleton with
only digit counts differing (different random samples must differ there).

The comparison carries a **truncation guard**: if the two sides contain a different number
of table rules the verdict is `SUSPECT` and the command is not counted as matching. That
guard earned its place in round 42, when `ologit`/`oprobit` had silently regressed from
`MATCH` to seven rules: a split-rule bookkeeping change keyed on parameter NAME gave every
ordinal threshold (`/cut1`..`/cut4`) its own rule instead of one for the family.

**Coverage is itself a test.** `scripts/audit_registry_coverage.py` requires every entry in
`tests/conformance/registry.yml` to be either exercised by the scan or listed in a
`NO_TABLE` map with a stated reason, and exits non-zero otherwise;
`tests/test_registry_coverage_audit.py` runs it in the suite. This exists because the figure
reported during the sweep was twice measured against the wrong denominator — once using the
53-entry header map as if it were the whole registry (94 entries), and once while three E3
commands (`areg`, `xtabond`, `sureg`) had no scan spec at all and were silently never
compared.

Representative fixes, each traced to a measured difference rather than a guess:

* `areg` printed a Source/SS table Stata does not print for it, and dropped the
  `clustertable` for clustered fits when its header branch was replaced;
* `xtabond` used the command name as its banner and emitted no design block at all;
* `sureg`/`mvreg` printed generic Regress statistics instead of their equation summary tables
  ("Params" in one, "Parms" in the other) — and the equation-prefix logic, once built, had
  to stop treating `x1#x2` (an interaction) as an equation split;
* `reghdfe` needed its HDFE header and the absorbed-degrees-of-freedom table, plus
  `e(absorbed_names)` parsed from the formula's `|` block;
* `manova` had no table whatsoever — `ManovaResult` only defined `__str__`;
* `arima` needed `ARMA`/`ar`/`L1.` nesting and `/sigma` keeping its z and p columns;
* `xtlogit, pa` needed the GEE banner merged into its first row and a 78-wide geometry;
* `intreg` needed `sigma` derived from `/lnsigma` by the delta method;
* `etregress`/`heckman` needed the `/athrho`+`/lnsigma` pair under one rule plus the
  rho/sigma/lambda derived block; the scan had also been comparing Stata's default (ML)
  against the package's default (control function) — a comparison of two different
  estimators;
* `xtivreg, fe`'s `F test that all u_i=0` required two measurements: `end1_tpb` is
  `predict xb` + `predict u` from `xtreg, fe` (`xb` at the ORIGINAL levels plus the
  constant; `u` a group constant), and the within regression's dependent variable is `y`,
  not the endogenous regressor. `F_f` now reproduces 1.102521616 against Stata's
  1.1025216.

Several conclusions recorded during the sweep were wrong and are retracted in
`docs/GAP_REGISTER.md` §8.5: `reghdfe` "does not implement absorption" (it does — the
formula's `|` block), `etregress` "needs athrho implemented" (the ML path existed), and
`tnbreg`'s chi-bar-squared test "cannot be computed" (`2*(ll-ll_0)` with a 50:50 mixture
tail reproduces Stata digit for digit). Two of those three had the SCAN, not the code, as
the root cause.

### Known limitation (not fixed, recorded)

`xtlogit, re` renders the right layout but its `e(sigma_u)` is `.0037` where Stata reports
`.0000243`, and `/lnsig2u` is `−11.18` against `−21.25`. **A matching table does not mean
the numbers behind it are right**, and this entry is here so that distinction stays
visible.

## [0.0.4] — 2026-11-02

### Added — `Areg`: Stata's `areg` as its own command, and `PanelRegressFE` weights

`areg` and `reghdfe` are different commands, and the package only had the second
identity. A caller asking for `areg` got `e(cmd)="reghdfe"`, no `e(title)`, no
`e(predict)`, and — the substantive part — no intercept, because `reghdfe` reports slopes
only. `ws.Areg` is now a subclass of `RegressHighDimFixedEffects` that overrides the identity, the constant and
the small-sample convention:

    e(cmd)           areg
    e(title)         Linear regression, absorbing indicators
    e(title2)        Absorbed variable: firm      ("firm year" for two-way)
    e(predict)       areg_p
    e(marginsnotok)  Residuals SCore D XBD
    absorb=          required, as in Stata

**The intercept took four attempts**, and the wrong ones all produced plausible numbers:

| rule | result | verdict |
|---|---|---|
| `mean(y - b'x)` | 1.2096712084 | right POINT, wrong variance |
| `rmse^2 / G` | 0.0054 | against a true 0.0009 |
| `rmse^2 / N` | 0.000906 | close enough to look right |
| `[_cons]` from a full dummy design | 0.029182 | against Stata's 0.03015498 |

What reproduces the fixture is `c = (1/G)·[0,…,0,1,…,1]` over the full dummy design —
which gives the variance AND the covariances with the slopes. A shortcut that widens the
matrix and leaves the off-diagonals at zero gets the standard errors right and the
covariance wrong, so the whole matrix is compared.

`vce(hc2)`/`vce(hc3)` were then reachable for the first time: `RegressHighDimFixedEffects` refuses them
because PyFixest hides the leverage of the dummy design, while `Areg` builds that design
itself. `noabsorb` (Stata's `noabsorbtest`) skips the absorbed-indicator F test, leaving
`e(F_absorb)`/`e(p_absorb)` absent rather than present-and-empty.

### Fixed — three degrees-of-freedom conventions that look alike and are not

Each of these was found by measuring, not by reading, and each one looked correct until
it was compared against the right reference:

1. **`_cons` was equal-weighted; `areg` weights by group size.** The two coincide only
   on a balanced panel, which is exactly what `areg.json` is (30 groups x 6 periods) — so
   the fixture could not distinguish them. The Nunn & Qian panel has 129 countries of very
   uneven size, where they differ in the fourth decimal.

2. **Clustered standard errors depend on how the cluster variable relates to the absorbed
   dimension.** Applying the correction unconditionally fixed the nested and multiway cases
   and broke the crossed one by 9%, where westata was already exact. `e(rank)` has no
   single meaning here: PyFixest reports 31 (dummies included) when the two are crossed and
   2 (slopes only) when nested.

3. **Multiway clustering is not a parameter-count difference.** Stata's `reghdfe` and
   westata's `RegressHighDimFixedEffects` agree exactly (both 0.1023861); `areg` reports 0.11086346, and
   solving for the implied K gives 0.13 — not an integer. The factors differ in structure,
   so `Areg` rebuilds the CGM covariance on the full design instead of scaling RegressHighDimFixedEffects'.

Also added: `level(#)` package-wide (`Regress`, `IV2SLS`/`IVLIML`/`IVGMM`, `RegressHighDimFixedEffects`, `Areg`),
which was missing from `StataResults`, from `conf_int()` and from every `fit()`;
`clustertable` for multiway fits, with the joint counts MEASURED rather than multiplied;
and `Bootstrap`/`Jackknife` resampling of an `areg` fit.

`PanelRegressFE` now accepts `weights=`/`weight_type=`, so the documented `xtreg` equivalent can
estimate the AJR paper's weighted columns directly instead of forcing a detour through
`RegressHighDimFixedEffects`. A missing weight drops the row (Stata's `[aweight=]` marks it "not to be used"),
and weights align by position rather than by label.

### Corrected — a "defect" that was a wrong reference

The AJR write-up recorded `Areg`'s weighted clustered SE as 11% off. Measuring both Stata
commands settles it: `areg` gives .45292274 and `xtreg` gives .40751063, and `Areg`
reports .45292274 while `RegressHighDimFixedEffects` reports .40751063. Both are right, each against its own
command. `Areg` claims to replace `areg`, so comparing it with `xtreg` was guaranteed to
show 11% and says nothing about the implementation.

### Fixed — `estat summarize` weight semantics (rounds 17 and 31 closed)

Round 17 recorded "no evidence that the aweight SD matches Stata" and round 31
found the SD moved with the weight scale but left it unfixed, on the grounds that
"which normalisation Stata applies here is unverified".

**That reason was wrong: the rule was already in the repository.**
`westata/data/weights.py` states it and every estimator follows it —

```python
# aweight and pweight are both normalized so that the weights sum to N
normalized = w * (n_obs / total)
```

Measured, the two paths contradicted each other: an aweighted fit's `bse` is
identical for `w` and `7w`, while the descriptive SD was `1.85307` at `w` and
`1.85071` at `7w`. Same weight type, two conventions — an internal inconsistency,
not an open question about Stata.

The descriptive path now normalises `aweight`/`pweight`/`iweight` to `sum(w) = N`
first, so both paths agree and the SD is scale-invariant. `fweight` is untouched:
it means literal replication.

**Three existing tests had to change**, because they asserted the old behaviour.
`test_constant_weight_scales_variance_by_the_known_factor` applied the identity
`c(N-1)/(cN-1)` to an **aweight** — true only for `fweight`. It is now split:
`fweight` keeps the scaling assertion, `aweight` asserts *invariance*, and new
tests cover `pweight`/`iweight` and the unchanged `Obs`.

**Estimation weights are now applied automatically.** `estat_summ.ado:208-231`
rebuilds the weight expression when `e(wtype)` is set, so Stata's descriptive table
is weighted without the caller restating anything. westata required an explicit
`weights=` and otherwise returned **unweighted** statistics:

| case | before | after |
|---|---|---|
| weighted fit, no weights passed | unweighted mean `-0.07361` | weighted mean `0.00762` |

The weight specification was never retained on the result; it now is
(`results.weight_spec`), and explicit `weights=` still takes precedence.

**`fweight` verified against expanded data**, all five columns to 1e-12
(`Obs` 123, mean −0.157677806783, SD 0.919349283257, min/max). That is the
strongest check on the weighted path: it validates the mean, the variance
denominator, `Obs` and the range against a construction sharing no code.

Also confirmed `estat_summ.ado` stores no `e()` or `r()` at all, so
`estat_summarize` having no `e()` surface is correct.

One third-party defect recorded, not worked around: `RegressHighDimFixedEffects` with both weights and
absorbed fixed effects panics inside PyFixest's Rust layer
(`called Option::unwrap() on a None value` at `src/demean.rs:71`).
`PanelRegressFE` and `IV2SLS` do not accept weights, so `Regress` is the only affected path
and the fix covers it fully.

**Tests: 1995 → 2007 passing.**

### Added — a complete bilingual API reference, generated from the code

`docs/API.md` (English) and `docs/API.zh-CN.md` (中文), ~6,200 lines each, covering all 172
public names: 126 exports, 34 result methods, 29 result properties, plus `StataResults` and
`model_data`. Every entry gives the Stata command, a description in both languages, the
signature, and a RUNNABLE example whose output is captured from an actual run.

**Nothing mechanical is hand-written.** ``docs/collect_api_reference.py`` obtains signatures
through ``inspect`` and executes every example through the same runner the tests use;
``docs/render_api_reference.py`` merges that with the prose and emits both files. A name
without prose renders with a visible warning rather than being dropped, so a half-written
section looks half-written. ``--check`` reports missing prose, failing examples, unpaired
caveats and duplicate keys before anything is rendered.

That design is a direct response to this repository's own history: a README test count that
lagged the suite, a Quick start that had never run, and ``e(aic)`` documented as a Stata macro
when ``regress`` stores nothing of the sort. Generating the mechanical parts removes those
failure modes; only the prose is reviewable, and it is checked for presence, pairing and
non-stub-ness in both languages.

**Writing it surfaced four library defects, all fixed.**

A single-cluster clustered VCE raised ``ConsistencyError`` from ``logit`` but a plain
``ValueError`` from Regress and IV — the same user error with two exception types, so
``except WestataError`` caught only one. ``ConsistencyError`` now inherits
``(WestataError, ValueError)``, following the precedent ``FormulaError`` already set:
existing ``except ValueError`` callers are unaffected, and ``except WestataError`` finally
catches the VCE refusals. The three sites now agree.

``cov_kwds`` spelled the cluster labels differently per family — ``groups`` for Regress/ML,
``clusters`` for IV, ``cluster`` for hdfe — and each rejected the others. Moving a call
between families failed on the name. All three spellings are now accepted, through one
accessor instead of four separate lookups.

``OrderedProbit`` emitted ``invalid value encountered in multiply`` for any outcome: the
normal-density derivative ``-z phi(z)`` becomes ``inf * 0`` at ``±inf``. The correct limit
is 0, so the product is computed where finite and zeroed elsewhere.

``e(seed)`` was never recorded for ``bsqreg``/``sqreg``, although the code's own comment
promised the unseeded draw "picks a seed now and records it". An unseeded fit was therefore
unreproducible — even by the person who had just run it. The seed is now resolved by the
caller and stored, so ``fit(seed=result.e['seed'])`` replays a draw exactly, which is the
guarantee Stata's ``c(seed)`` discipline gives.

**Tests: 3715 → 3742 passing** (18 of them check that the manual stays in sync: every
example executes, every name has a section, no unresolved warnings, caveats paired across
languages, Chinese not a stub).

### Added — the display layer brought in line with captured Stata output, and a copied error removed

**Three rendering defects, all found by comparing against committed captures rather than
against the design document.**

``xtpcse``/``xtgls`` print a design block above their table — `Group variable`,
`Time variable`, `Panels`, `Obs per group`, and three `Estimated ...` counts. This package
printed none of it, so a reader could not tell which panels the correlation structure was
estimated over. Adding it exposed a trap: the renderer REPLACES its ``lines`` accumulator in
the ANOVA branch, which is exactly the path those commands take, so the block vanished on
first attempt.

``xtpcse`` also reports a **``Wald chi2`` model test** while using ``z`` per coefficient —
both visible in the same captured output (``p9_outputs.txt:504-506``). The renderer keyed the
model line on ``dist``, and ``xtpcse``'s ``dist`` is ``"t"``, so it printed ``F(1, 1398)``, a
statistic the command does not report. The package had already stored
``e(chi2type) = "Wald"``; the display simply ignored it.

The xt non-linear commands need a SHORTER block than ``xtpcse`` — no ``Time variable:``, no
``Panels:``, no ``Estimated ...`` rows (``p9_outputs.txt:14-22``). A first widening of the
gate applied the full shape to ``xtlogit`` and produced three rows of ``.``.

**``e(ic)`` was wrong in four places, not one.** The help files say "number of iterations"
(``logit.sthlp:257``, ``xtlogit.sthlp:587``) and the ``poisson_sim`` fixture settles it
numerically — ``ic = 1.0`` with two parameters, so ``k + 1`` cannot produce it. Round 238
fixed ``discrete.py``; rounds 253-254 found the same wrong comment, the same ``+1`` formula,
and tests asserting the wrong value, copied into ``panel_nonlinear.py`` and twice into
``limited.py`` (``heckman`` and ``etregress`` ML). The sweep is now parametrised across every
estimator that stores ``ic``, with a guard that the sweep can actually discriminate.

**``e(aic)`` has three different situations and no single answer.** The ML family's value
agrees with ``estat ic`` exactly; ``regress``'s is on the Gaussian-deviance scale and differs
by exactly ``N(1 + log 2pi)`` (asserted numerically); ``tobit`` stores no ``e(aic)`` at all,
matching its help file, while ``estat ic`` still works there because it computes on demand.
An inconsistency is not automatically a defect — flattening these would destroy information.

``tobit``'s ``Group variable`` row also printed a bare ``.`` because ``model_data`` carries
coded group labels rather than column names; the estimator now records ``e(ivar)``/``e(tvar)``.

**Tests: 3634 → 3715 passing.**

### Added — key scoping, indirect macro routes, and a correction forced by real output

**Keys leak and keys go missing, and both need checking.**

``logit.sthlp:243-244`` defines ``e(N_cds)``/``e(N_cdf)`` as "number of completely
determined successes/failures"; ``probit.sthlp`` documents the same. ``poisson.sthlp`` does
NOT, yet this package added them there too — a count model reporting ``N_cds = 179``, a
quantity that needs a target count to mean anything. The pair is now restricted to the
binary families, and the separation identity ``e(N) == e(N_cds) + e(N_cdf)`` from
``frac_154.ado:679`` is asserted on constructed data.

**"Not found by grep" is not "does not exist".** Round 233 searched ``poisson.ado`` for
``ereturn local title``, found nothing, and concluded the macro was absent. Round 241 found
the real mechanism: ``poisson.ado:241`` passes ``title(Poisson regression)`` to ``ml`` as an
option, and ``poisson.sthlp:247`` documents the key. ``nbreg`` does the same
(``nbreg.ado:352``); ``ologit``/``oprobit`` set it directly. All four now record it.

**Two program names are truncated by Stata's 8-character limit.** ``e(predict)`` is
``poisso_p`` (not ``poisson_p``) and ``oprobi_p`` (not ``oprobit_p``). Building the name as
``command + "_p"`` produces two names that do not exist, so the mapping is transcribed and
a test checks the filesystem rather than a naming rule.

**``e(vce)`` and ``e(vcetype)`` are different strings, and the ML default differs from
Regress.** ``arch.ado:1470-1474`` shows both branches at once: ``e(vcetype) == "Robust"`` in the
robust case and ``est local vcetype "OIM"`` otherwise. So the linear family defaults to
``ols``/``Ols`` (``regress.ado:68``) while the ML family defaults to ``oim``/``OIM``. The HC
forms are two words — ``didregress.ado:477``: ``ereturn local vcetype "Robust HC2"`` — which
``token.capitalize()`` cannot produce.

**Then the real output overturned a change from three rounds earlier.** Round 237 read
``design.md:209``, which specifies ``Coef. / Std. Err. / [95% Conf. Interval]``, and
capitalised the renderer to match. Round 248 read the committed captures of actual Stata
runs instead:

```
p8_outputs.txt:25   (qreg)   y | Coefficient  Std. err.      t  P>|t|  [95% conf. interval]
p10_outputs.txt:106 (nl)     y | Coefficient  Std. err.      t  P>|t|  [95% conf. interval]
p6p7_outputs.txt:18 (logit)  y | Coefficient  Std. err.      z  P>|z|  [95% conf. interval]
```

``Coefficient`` spelled out, ``err`` in lower case, ``conf. interval`` all lower case — in
three different commands. Captured output outranks the design document: the document
recorded an intention, the captures record what Stata printed. The header is now
``Coefficient  Std. err.  …  [95% conf. interval]``, while round 237's genuinely useful find
— that ``95%`` was HARD-CODED, mislabelling any other ``level`` — is kept.

Round 247 also removed the ``Model:`` and ``Covariance type:`` rows, which Stata's table does
not have (``p10_outputs.txt:97-98`` opens straight into ``Source | SS df MS``).

A batch edit of the header strings briefly rewrote an assertion in ``test_nonlinear.py``
that checks ``LincomResult.__str__`` — a SEPARATE renderer that still prints ``Coef.``. The
full suite caught it, and the test now pins the two renderers as different on purpose.

**Tests: 3517 → 3634 passing.**

### Added — turning `e()` macros into an executable self-check, and two meanings fixed

This batch ran the audit in a new direction: instead of asking "what does Stata have that we
lack", it asked "what do our OWN macros claim, and does the code deliver it".

**`e(marginsok)` is a capability inventory, and four commands were lying.**

``tobit.ado:145-148``, ``intreg.ado:421-425``, ``heckman.ado:491`` and ``etregress.ado:423``
each list the prediction types their command supports. Treating those lists as a checklist
against ``SUPPORTED_TYPES`` found fenced-off capabilities one command at a time:

| command | missing types |
|---|---|
| ``tobit`` | ``pr(a,b)`` |
| ``intreg`` | ``pr``, ``e``, ``ystar`` |
| ``heckman`` | ``psel``, ``mills``, ``nshazard``, ``ycond``, ``yexpected`` |
| ``etregress`` | ``cte``, ``yctrt``, ``ycntrt``, ``ptrt``, ``xbtrt`` |

Round 231 then automated the sweep, and it immediately found the OPPOSITE defect three times:
``heckman``, ``etregress`` and ``intreg`` had the types implemented but never published the
macro. Four rounds of hand-checking had all looked one way.

Two traps in that work. ``intreg`` stores ``/lnsigma`` while ``tobit`` stores ``sigma`` —
reading the last parameter as sigma gives ~0.0006 and saturates every probability to 0 or 1,
numbers that look like probabilities and are wrong. And ``heckman``'s selection statistics
live on the FULL sample (400 rows) while its outcome statistics live on the SELECTED rows
(256); aligning them with "the first N rows" broke ``ycond = xb + lambda*mills`` in the third
decimal, because selection is interleaved.

**Two meanings were simply wrong.**

``e(ic)`` was implemented as ``params.size + 1``, read as an AIC penalty term.
``logit.sthlp:257`` says "number of iterations", and the fixtures settle it: ``logit_sim``
has ``ic = 4.0`` with three parameters, but ``poisson_sim`` has ``ic = 1.0`` with **two** — one
formula cannot produce both, while "iterations" describes both. The test that had locked this
in was literally named
``test_e_ic_is_the_aic_penalty_term_not_the_iteration_count``; a neighbouring test's failure
message read "looks like an iteration count, not a penalty term" and had been overruled.

``qreg.ado:189`` is a bare ``ereturn local title``, which CLEARS the macro rather than setting
it empty. Recording ``title: ""`` was wrong and an existing test caught it — the same
distinction ``tobit``'s explicitly-empty ``marginsnotok`` illustrates from the other side.

**The display layer was showing things Stata does not.**

``regress``'s summary printed AIC/BIC, which Stata's ``regress`` does not store at all (its
fixtures contain neither key); the printed values were on the Gaussian-deviance scale and
differ from ``estat ic`` by exactly ``N(1 + log 2pi)``. They are now shown only where the
command stores them.

ML fits printed the Regress block — ``R-squared: .``, ``Adj. R-squared: .``,
``F-statistic: .``, ``Df Residuals: 250`` — a row of dots that made a discrete-choice table
look like a broken regression one. They now print ``Pseudo R-squared`` and ``LR chi2``.
``tobit`` is what rules out keying this on ``dist``: its ``dist`` is ``"t"`` yet it reports
LR chi2 with no F statistic.

``style="stata"`` used one fixed banner for every command; it now uses ``e(title)``
(``Linear regression``, ``Logistic regression``, …). The coefficient header said
``Std. err.`` and ``[95% conf. interval]`` against the project's own spec
(``design.md:209`` requires ``Std. Err.`` / ``[95% Conf. Interval]``), and the ``95%`` was
hard-coded — a ``level=0.90`` result was still headed "95%", silently mislabelling every
number beneath it.

**One key was deliberately NOT added.** ``e(predict)`` is documented for ``regress``
(``regress.sthlp:441``) but no ``regress_p.ado`` exists anywhere, so its value cannot be
confirmed. ``e(estat_cmd)`` *was* added, because ``regress_estat.ado:2`` declares the program
and ``estat.ado:10-11`` dispatches on the macro.

**Tests: 3406 → 3517 passing.**

### Added — auditing the `e()` surface in reverse, and treating `e(marginsok)` as an inventory

Ten rounds working the OTHER direction: not "what does Stata have that we lack", but "what
do we expose that Stata does not, and what do our own macros say we should support".

**`e(aic)` is not a Stata macro.** ``regress.sthlp``'s stored-results block has no ``aic``
at all, and across ``ado/base`` only ``binreg``/``glm``/``factor`` document one — none of
the families implemented here. The keys stay (callers rely on them) but are on the Gaussian
deviance scale ``N log(rss/N) + 2k``, which omits ``N(1 + log 2pi)``; that omission is
exactly the constant by which they differ from ``estat ic``. A test now READS the help file
and asserts ``aic`` is absent, so a Stata upgrade that adds it will be noticed.

The same audit confirmed only three extra keys on ``regress`` (``sigma``, ``aic``,
``bic``) and that ``tss`` is correctly absent. One self-correction on the way: a grep over
``{cmd:e(...)}`` with ``[a-z_0-9]`` silently missed ``e(N)`` and ``e(F)`` — uppercase — and
very nearly got them deleted as "not in Stata".

**The `ereturn local` block is only in the ado, not the help file.** ``logit.ado:253-266``
sets ``title``, ``marginsok``, ``marginsnotok``, ``predict`` and ``estat_cmd`` with literal
strings; the help file documents ESTIMATES, not the plumbing. Transcribing them is not
invention, so ``title`` was removed from the "underivable" list — ``vcetype`` and
``cmdline`` stay there.

**`e(marginsok)` turned out to be a capability inventory.** ``margins`` did not read the
macro at all, so it accepted ``stdp``/``residuals`` after ``logit`` — exactly what
``logit.ado:254-263`` forbids. Wiring it in made the macro honest; treating it as a
checklist then found four rounds of missing predict types:

| command | missing |
|---|---|
| ``tobit`` | ``pr(a,b)`` |
| ``intreg`` | ``pr``, ``e``, ``ystar`` |
| ``heckman`` | ``psel``, ``mills``, ``nshazard``, ``ycond``, ``yexpected`` |

``intreg`` hides a scale trap: it stores ``/lnsigma`` while ``tobit`` stores ``sigma``.
Reading the last parameter as sigma gives ~0.0006, which saturates every probability to 0
or 1 — numbers that look like probabilities and are simply wrong. ``_scale_sigma`` now
resolves by parameter NAME.

``heckman`` has two shapes that differ on purpose: ``psel``/``mills``/``nshazard`` come
from the selection equation fitted on the FULL sample (400 rows), ``ycond``/``yexpected``
from the outcome equation on the SELECTED rows (256). A first attempt aligned them with
"the first N rows" and broke the identity ``ycond = xb + lambda*mills`` in the third
decimal, because selection is interleaved. The mask is now derived from where the outcome
is missing, and the identity holds exactly.

**Tests: 3279 → 3406 passing.**

### Added — `linktest`, `suest`, and the `score` semantics corrected twice

**``linktest`` was the last missing command after ``logit``.** ``logit_postestimation.sthlp``
lists three; ``estat classification`` and ``estat gof`` already worked.
``linktest.ado:106-134`` refits the same estimator with ``_hat`` and ``_hatsq`` added and
reports the t statistic of the squared term. ``df`` comes from the REFIT (n − 3, not
n − 2). Verified both ways: a correctly linear fit is not rejected, a fit missing a real
quadratic is rejected below 0.001. The seven commands ``ado:52-66`` refuses are refused
here too — with real multi-equation fixtures rather than skips.

**``suest``** stacks fits into one parameter vector and a simultaneous sandwich
covariance (``suest.sthlp:84-88``). The point is the CROSS-model block: two fits on the
same observations have correlated scores, so a block-diagonal stack would report zero
covariance between related coefficients. `test`/`lincom`/`cov_params`/`df_resid` followed
in round 212, and `vce(cluster)` in 213 — verified by the boundary case that singleton
clusters reproduce the unclustered matrix exactly. Building it exposed that ``regress``
had no ``score`` predict type at all, though ``regress_postestimation.sthlp:193`` says
"score is equivalent to residuals in linear regression".

**The ``score`` option took two corrections, and the second was mine.**

Round 214 read ``logit_p.ado:4``'s ``[, SCores *]`` as the plural option name and
registered ``scores`` for logit/probit. Round 216 undid it: ``SCores`` is Stata's PARSER
abbreviation, which matches the documented ``score``, and ``predict.sthlp:192-195``
reserves plural ``scores`` for MULTI-EQUATION models. Neither help file documents
``scores`` for these two. They now expose singular ``score`` — which, it turned out, had
never been registered before.

**Round 217 found a real bug: ``probit`` was returning the LOGIT score.** Its own score is
``(y - p) phi(eta) / (p (1 - p))``, not ``y - p``. The tell was the first-order condition:
with an intercept ``sum_i d ll_i / d eta_i`` must be zero, and probit's sum was 0.25.

That identity is now a general acceptance test across ``regress``/``logit``/``probit``/
``poisson``, paired with a guard that it does NOT hold without an intercept — otherwise a
function returning zeros would pass.

**``ologit``'s ``scores`` stays unregistered, with evidence.** Its ``predict, pr``
probabilities do not agree with hand-built ``F(cut_k - eta)`` values (249.06 against
232.6 summed), so the internal parameterisation differs from the textbook form and the
score's denominator cannot be derived reliably.

**Tests: 3185 → 3279 passing.**

### Added — the last three `estat` commands, plus documentation and evidence wiring

``regress_postestimation.sthlp`` lists SEVEN ``estat`` subcommands; four existed. All seven
now work.

**``estat szroeter``** — Szroeter's rank test. The formula was transcribed from
``szroeter.ado:158-178``, which is readable source: ``Q = (n²/(2(n-1)))·(h-mh)²/vh`` where
``h`` is the residual-squared-weighted mean rank. Ranks rather than levels are used because
the alternative is a variance MONOTONE in the variable. The four refusals match
``szroeter.ado:13-22`` verbatim (only after regress; no weights; no cluster).

**``estat esize``** — eta/epsilon/omega-squared. ``esize.ado`` hands the arithmetic to
compiled builtins, so the formulas come from the literature the help file itself cites
(Kerlinger 1964; Grisson & Kim 2012). ``eta2 == e(r2)`` exactly and is asserted; the other
two rest on the cited formulas and are labelled E1 accordingly.

**``estat moran``** — and here the evidence genuinely runs out. ``estat_moran.sthlp:56-59``
points at a "Methods and formulas" section that is NOT in the help file, and there is no
``estat_moran.ado`` in ``ado/base``. Stata's ``r(chi2)`` therefore cannot be reproduced
locally. What is implemented is the standard randomisation-based Moran test (Moran 1950;
Cliff & Ord 1981); its p-value is exact for "no spatial correlation" but MAY differ from
Stata's. The package has no ``spmatrix`` toolchain, so the weighting matrix is supplied by
the caller. This is marked E1 in the registry and ⚠️ in the command table rather than
presented as verified.

**Two documentation gaps, found by making them checkable.** Six ``estat`` commands had
detailed sections but no row in the register's summary table; eight ``predict`` types were
implemented but undocumented, two of them (``ystar``, ``fitted``) appearing NOWHERE. Both
are now covered by parametrised tests over the actual code surface — 18 methods and 25
types respectively.

**The evidence registry had no ``estat`` entries at all** — 87 rows, all estimators. Six
were added, each graded E1 because none has been contrasted with a Stata run. The
register's own schema caught a mistake while doing it: only ``invariant``,
``published_output``, ``r_crosscheck`` and ``statsmodels_reference`` are valid source
types, and I had invented three others.

**``EndogenousResult`` alone lacked a ``test`` attribute** while both sibling result types
carried one, so ``getattr(result, "test", None)`` returned ``None`` for exactly one of
three branches. Fixed, and the full label table — including Stata's own ``robwool``
abbreviation — is now pinned by tests, with a guard that the SAME command reports a
DIFFERENT test under a different VCE.

A stale statistic was also corrected: ``GAP_REGISTER.md`` claimed 76/11/0 E3/E2/E1 when the
registry held 52/26/12.

**Tests: 3064 → 3185 passing** (93 registry entries).

### Added — `VAR`/`VECM` postestimation, and the four `estat endogenous` branches

**`VARResults` and `VECMResults` are standalone dataclasses** — they do NOT inherit the
``StataResults`` surface — so the ``estat ic``/``summarize``/``vce`` commands that
``var_postestimation.sthlp:45-47`` and ``vec_postestimation.sthlp:44-46`` both list were
entirely missing.

Wiring them up exposed three real defects:

* ``e(cmd)`` was never stored, so ``estat ic`` printed ``.`` in its Model column;
* the shared ``estat ic`` infers ``df`` from ``result.cov_params()`` as a CALL, while
  ``VARResults.cov_params`` is a PROPERTY — ``TypeError: 'numpy.ndarray' object is not
  callable``;
* ``var`` stores no ``e(ll_0)`` and the renderer printed the literal text ``nan`` for the
  absent ``ll(null)``, where Stata prints ``.``. A ``nan`` reads as a number; a dot reads
  as "not available".

``estat vce`` after ``var`` also had DUPLICATE index labels: a two-equation VAR repeats
``L.y1``/``_cons`` once per equation, so ``frame.loc["L.y1"]`` returned two rows and the
matrix could not answer "what is the variance of this coefficient". Qualifying each name
with its equation made the index unique. (I did not invent a multi-equation layout —
``post_estatvce.sthlp`` gives none — only fixed the data-level defect.)

**``estat vce`` after ``vec`` is REFUSED with a reason.** A VECM's parameters live in
three blocks of different shapes (``alpha`` 2x1, ``beta`` 2x1 identified only up to a
normalisation, ``gamma``), while ``cov_params_default`` is 10x10; no single flattening
matches its rows, and a matrix labelled under the wrong normalisation is worse than none.

**``vec``'s ``e()`` is NOT ``var``'s.** ``var`` stores ``e(k)``; ``vec`` stores
``e(k_rank)`` — "number of unconstrained parameters" — and has no ``e(k)`` at all. Nine
keys were missing, including ``e(k_ce)``, ``e(n_lags)``, ``e(beta_iden)`` and the three
information criteria. ``e(detsig_ml)`` first came from ``cov_var_repr`` and produced
``-9.3e-50`` — a negative determinant is impossible for a covariance matrix, which is what
exposed the wrong source (``raw.sigma_u``).

**A consistency check caught a regression I had just introduced:** round 196 computed
``e(aic)`` from ``k_rank`` but left ``estat_ic`` using ``e(k)``, so the table and the macro
disagreed on the same fit (1310.9062 vs a different total). Both now use ``k_rank``, and
``table.aic == e(aic) * N`` is asserted.

**``estat endogenous`` has four VCE branches** — Durbin/Wu-Hausman unadjusted, robust
regression F under clustering, robust score under HC, HAC score under HAC — returning
three different result types. They are genuinely different statistics, so the tests assert
the shared CONTRACT (``to_dict``, rendering) rather than a uniform field name: the
unadjusted branch reports TWO p-values, and forcing one ``pvalue`` would be false symmetry.

**Tests: 2893 → 3064 passing.**

### Added — `estat mundlak`, `VECMResults`, and the `e()` surface for panels and time series

**``estat mundlak`` was the last missing `xtreg` subcommand.** ``xtreg_estat.ado:5`` lists
``"hausman mundlak vce"`` plus the two routed to ``estat_default``; four of the five
existed. The test adds the within-group means of the regressors and tests them jointly to
zero (``xtreg_postestimation.sthlp:366-370``) — those means are what carry any correlation
between the unobserved effect and ``x``. Verified in both directions: correlated data
rejects below 0.001, uncorrelated data does not reject.

Two API facts surfaced while building it: ``model_name`` is Stata's spelling
(``"xtreg, re"``), and ``panel_entity`` holds the coded GROUP LABELS rather than a column
name — so the augmented refit cannot be rebuilt from the result alone, and ``entity=`` is
required with an explanation rather than a bare ``TypeError``.

**A real `e(chi2)` bug caused by inheritance.** ``PanelRegressBE`` and ``PanelRegressFD``
inherit from ``PanelRegressRE``, which sets ``_stores_wald_chi2 = True``; the flag came
along, so ``be`` and ``fd`` reported a Wald chi-square Stata does not store — and its value
was just ``F * df_m`` under another name. ``xtreg.sthlp`` gives ``e(chi2)`` only in the
``re`` block (891-951), not in ``be`` (1014-1067) or ``fe`` (1068-1144). A reader seeing
``e(chi2)`` on a ``be`` fit would reasonably conclude the model test was a Wald test.

**`arima`: 13 missing `e()` entries** — ``k``, ``ar_max``, ``ma_max``, ``rc``, ``N_gaps``,
``ic``, ``depvar``, ``eqnames``, ``covariates``, ``tmin``/``tmax`` and their formatted
forms. ``ar_max``/``ma_max`` report the EFFECTIVE lag, so a seasonal term contributes
``P * s``: ARIMA(1,0,0)(1,0,0,4) has ``ar_max = 5``, not 1. ``e(depvar)`` was absent
entirely, even for a named Series.

**`var`: nine missing macros**, including ``e(depvar)``/``e(eqnames)``/``e(endog)`` — which
for a VAR are whitespace-separated LISTS, not single names — plus ``e(lags)`` as the lag
list. One existing test required every ``e()`` value to be a float; that was true only
while the macros were missing, since Stata's macros are strings.

**`VECM.fit` did not return the package's own result type.** ``VAR.fit`` returns
``VARResults`` with a full ``e()``; ``VECM.fit`` returned statsmodels' object directly, so
generic postestimation code worked for ``var`` and raised ``AttributeError`` for ``vec``.
``VECMResults`` now supplies ``e()`` (including ``k_ce`` for the cointegration rank and
``k_ar_diff == lags - 1``). Wrapping had a cost the conformance suite caught immediately —
``stderr_alpha`` disappeared — which is why the wrapper FORWARDS unknown attributes to the
native object instead of re-binding them one at a time: it exists to add Stata's surface,
not to replace statsmodels'.

**Tests: 2792 → 2893 passing.**

### Added — `estat weakrobust`, and a full audit of the IV postestimation commands

**A real numerical bug in `estat firststage`.** ``ivregress_estat.ado:581`` defines the
F denominator as ``e(N) - rank - df_a - nendog``; we used the auxiliary regression's own
``df_resid``, which counts the intercept and the instrument but NOT the endogenous
regressor being explained. On a 400-row fit that is 398 against Stata's 396, making F
0.25% too small. Two existing ``mineig`` identity tests had encoded the wrong
denominator too and were corrected — the identity ``partial_r2 = F/(F + df_denom)`` only
holds when both use the SAME denominator.

**The table shape depends on the endogenous count.** ``sthlp:408-414``: one endogenous
regressor reports R-squared/adjusted/partial/F; several report Shea's partial R-squared
instead. We always drew the R-squared block, so a multi-endogenous model showed a table
Stata does not print while the Shea values — computed all along — were never rendered.
That is round 149's unrendered ``constraint`` again.

**Two options that were missing:** ``all`` (``sthlp:408-412``, forces the R-squared block)
and ``forcenonrobust`` (``sthlp:416-422``, reports the minimum-eigenvalue statistic under
a robust VCE anyway, since its critical values assume i.i.d. normal errors). The
suppression is exposed as a ``reports_mineig`` property rather than by setting
``mineig=None``, because ``None`` cannot distinguish "not available for this model shape"
from "not applicable under this VCE".

**``estat overid, forcenonrobust``** switches a robust VCE from Wooldridge's score test
back to Sargan/Basmann, and lets LIML run at all under a robust VCE — the ado's own
message is literally "use forcenonrobust to override". Verified by the fact that Sargan
and Basmann depend only on the residuals, so forcing them on a robust fit must reproduce
the classical numbers exactly. Clustered errors remain refused: the option is about the
distributional assumption, not about clustering.

**``estat weakrobust`` did not exist.** ``sthlp:364-375`` makes the reported test depend on
identification: Anderson-Rubin for a just-identified model, CLR (Moreira 2003) for an
overidentified one. Only AR is implemented — it is a restricted F test with a closed form,
verifiable against two Regress fits, and its distribution does not depend on instrument
strength, which is the point of the command. CLR needs a simulated conditional
distribution and Stata's implementation is a compiled builtin with no ``ado/base`` source,
so it refuses with that reason rather than reporting AR under a CLR label. ``betanull``
supports Stata's two spellings (name mapping, positional sequence), with unspecified
coefficients defaulting to zero; the structural check is that setting the null to the
estimated value must collapse the statistic to exactly zero.

**Tests: 2691 → 2792 passing.**

### Added — `margins, dyex()` (semi-elasticity), and the `at()` ordering bug it exposed

``margins.sthlp:265-266`` defines four derivative forms. Only ``dydx`` existed; the other
three fell through to ``TypeError: margins() got an unexpected keyword argument`` — which
reads as "this package has never heard of it" when Stata does have the option.

**All three are now recognised.** ``dyex`` is implemented; ``eyex`` and ``eydx`` refuse
with the real reason.

**Why exactly one of the three is implementable:** the scaling factor must be applied per
observation, to the estimate AND its gradient, before averaging.

| form | factor | varies per observation? |
|---|---|---|
| `dyex` | `x_i` alone | for a linear predictor the derivative is constant, so it factors out of the average |
| `eyex` | `x_i / E[y_i]` | yes — through `E[y_i]` |
| `eydx` | `1 / E[y_i]` | yes |

So ``dyex == dydx * mean(x)`` exactly, and the standard error scales by the same factor
(the delta-method variance is ``G'VG``). Verified to 1e-10.

**The new ``at()`` test caught a real bug.** ``at()`` was applied AFTER the derivative
form was chosen, so ``margins(dyex="x1", at={"x1": 2})`` returned exactly the unadjusted
number — a plausible value computed with the wrong factor. Moving the adjustment above
the form dispatch fixed it; with every ``x`` at 2, ``dyex`` is now ``2 * dydx``.

That bug would have escaped a test that only checked the unadjusted identity.

**``over`` uses the group's own mean**, checked against ``dydx`` per group on data where
the two groups' covariate means differ by 5 standard deviations — a guard, because with a
constant derivative a pooled mean would produce two identical numbers and pass a weaker
assertion.

**Tests: 2674 → 2691 passing.**

### Added — `to_dict()` on every postestimation result object

Round 149 found ``WaldTest.constraint`` had been populated all along but never rendered.
The same audit — "the field exists, but can the caller reach it by the documented name?" —
turned up five result objects with no ``to_dict`` at all:

| object | command | `r()` shape |
|---|---|---|
| `WaldTest` | `test` | `F`/`df`/`df_r`/`p`, or `chi2`/`df`/`p` |
| `LincomResult` | `lincom` | `estimate`/`se`/`df`/`t`\|`z`/`p`/`lb`/`ub` |
| `LRTestResult` | `lrtest` | `chi2`/`df`/`p` |
| `HausmanResult` | `hausman` | `chi2`/`df`/`p` |
| `MarginsResult` | `margins` | `b`/`se`/`t`/`p`/`ll`/`ul` |

The statistic key follows the model's OWN distribution: a logit `test` stores `r(chi2)`
and has no `r(F)`, exactly as Stata does.

**Three places where the right answer was to leave something out:**

* `logit.lincom` has no degrees of freedom — the key is ABSENT, not zero or ``None``.
  A z-based fit genuinely stores no ``r(df)``.
* `LRTestResult`'s two log-likelihoods are not ``r()`` scalars; Stata keeps them in
  ``e(ll)`` of the fitted models.
* `MarginsResult` does not record whether its statistic is a t or a z, so the key is
  ``t`` and the docstring says the label cannot be verified — naming it after a
  distribution we cannot check would be a guess dressed as metadata.

Each is verified by relations BETWEEN the fields rather than by re-running the same
arithmetic: ``lb < estimate < ub``, ``t == estimate/se``, ``p == chi2.sf(chi2, df)``,
``chi2 == 2*(ll_unrestricted - ll_restricted)``.

**Tests: 2647 → 2674 passing.**

### Fixed — `test` comma syntax, the opposite meaning in `lincom`, and missing restriction rows

**`test x1 = 0, x2 = 0` failed outright.** Stata separates multiple restrictions with a
comma; we only accepted separate arguments, so the comma form died with
``KeyError: coefficient '0,x2' not found``. The entry point now splits on commas, and
both spellings give the identical joint statistic (``F=156.355926``, ``df=(2, 297)``).

**`lincom` means something ELSE by a comma, and must not share the splitter.**
``lincom.sthlp`` gives the syntax ``lincom exp [, options]`` — one expression, with the
comma introducing options. ``lincom "x1 + x2, x1 - x2"`` was raising a bare ``KeyError``
naming ``x2,x1``; it now explains that ``lincom`` takes one combination and points at
``test`` for several. A test asserts the two commands' OPPOSITE behaviour on the same
string, so a future "unify the parsers" change cannot quietly alter what a comma means.

**``test`` never printed the restrictions it tested.** ``WaldTest.constraint`` already
held the numbered text — one restriction per line — but ``__str__`` dropped it, leaving a
statistic with no statement of the hypothesis. The table now prints:

```
  ( 1) x1 = 0
  ( 2) x2 = 0

F(2, 197) =       0.25
Prob > F        =     0.7777
```

My first version wrapped the stored text in another ``( n)`` prefix, which would have
printed ``( 1) ( 1) x1 = 0``; a count assertion now catches that.

**One of my own expectations was wrong:** I asserted ``test "x1 = x2"`` prints
``"x1 = x2"``. It prints ``x1 - x2 = 0`` — the restriction is moved to the left-hand side,
which is how Stata states it. The normalisation was right; the assertion was not.

**Tests: 2625 → 2647 passing.**

### Added — option COMBINATION tests, and a full ``estat`` eligibility matrix

Round 143 shipped a bug that no per-option test could have caught: a local variable named
``labels`` held the CLUSTER vector, so ``cluster=`` shadowed ``labels=`` and the two
arguments only broke together. The structural lesson is that testing N options one at a
time covers N of 2^N cases; for ``estat summarize``'s three options that is 37.5%.

**``estat summarize``: all eight combinations** of ``noweights``/``noheader``/``labels``
are now exercised twice — once for "renders", once for "each switch keeps its own effect
in the presence of the others" — with ``cluster=`` always attached, since that is the
argument that exposed the shadowing. The ``cluster`` block is asserted to survive every
combination.

**``estat vif``: two options that genuinely interact.** ``vif.ado:4`` declares
``[, UNCentered NOSORT]``, and the cross-product shows behaviour absent from either
option alone:

* ``uncentered`` ADDS a ``_cons`` row (``vif.ado:115-118``);
* the sort is ``gsort -vvv nms`` over ALL rows (``:121-123``), so with ``uncentered`` the
  constant lands in the MIDDLE of the sorted table — position decided by its VIF, not by
  a special case;
* ``Mean VIF`` divides by the number of REPORTED rows (``:145``), so ``uncentered``
  changes the mean twice over.

A cross-combination identity is asserted as well: ``tolerance == 1/VIF`` under all four
settings.

**The eligibility matrix** is recorded against the dispatch chain rather than inferred
from ``e()`` contents — rounds 79-84 showed that inference errs in both directions:

| command | Regress | Logit | Poisson | IV2SLS |
|---|---|---|---|---|
| `summarize` / `vce` / `ic` | yes | yes | yes | yes |
| `vif` | yes | **no** | **no** | **no** |

``estat_default.ado`` contains no ``vif`` at all, and ``ivregress_estat.ado`` never
dispatches it — which is why an IV fit used to return exactly the Regress VIF (round 102): a
plausible number for a model it was not fitted on.

**Tests: 2583 → 2625 passing.**

### Added — the remaining `estat summarize` options, and a shadowed parameter they exposed

`estat_summarize.sthlp:31-35` lists five options; three are now implemented.

**`noweights`** ("ignore weights", `:35`). By default the command ADOPTS the estimation
weights, so a `fweight` fit reports `Obs` as the weight sum. The option restores raw
counts. I first expected an explicitly supplied `weights=` to win over the option, then
reread the text: `noweights` is a statement about the OUTPUT, so honouring a
hand-passed weight while claiming to ignore weights would be the same silent
contradiction in the other direction.

**`noheader`** (`:93`). The header is the "Number of obs" line ABOVE the table; the
column headings belong to the table and stay. Suppressing those too would leave a wall
of numbers — the option would "work" and the output would be useless. The cluster block
below the table is likewise untouched.

**`labels`** (`:90`). Two rules, both about not inventing information: the label column
is appended AFTER the statistics (putting it beside the name would shift every other
heading), and an unlabelled variable gets an EMPTY cell rather than falling back to its
name, which would read as real metadata.

**And `noweights` was not the only weight-related defect.** `estat_summarize.sthlp:96-99`
says the weight variable itself is summarised UNWEIGHTED. We weighted it:

| variable | before | after (= Stata) | raw |
|---|---|---|---|
| `y` | `Obs=393` | `Obs=393` | — |
| `w` | `Obs=393`, `Mean=2.303` | `Obs=200`, `Mean=1.965` | `200`, `1.965` |

Weighting the weight column by itself computes `Σw²/Σw` — a number with no meaning.
`weight_spec` stores the values but no column NAME, so the column is identified by value
matching. A guard asserts the other variables stay weighted, so the fix cannot trade one
wrong row for several.

**The `cluster=` path was shadowing the `labels=` parameter.** A local named `labels`
inside `estat_summarize` held the cluster vector, so passing `cluster=` clobbered the
label mapping and the constructor then tried to `dict()` a numpy array. Two full-suite
runs caught it — the per-module tests never combined the two arguments. The local is
renamed, and the constructor now refuses a non-mapping with a message naming the type
instead of raising an "ambiguous truth value" error.

**Tests: 2561 → 2583 passing.**

### Fixed — two options that were taken but did nothing

**`estat gof, group()` after `poisson` was silently ignored.** `poisgof.ado:3` parses
only `[, Pearson]` — there is no `group()` — so Stata rejects the call, while we
accepted the argument and ran the UNCOLLAPSED deviance test. The caller believed they
had asked for a Hosmer-Lemeshow collapse. The two statistics are not interchangeable,
and only the label would have hinted at it. Now a `ValueError` naming the reason.

**`estat summarize, noweights` was not implemented.** `estat_summarize.sthlp:35`
defines it as "ignore weights"; by default the command ADOPTS the estimation weights
(`estat_summ.ado:208-231`), so a `fweight` fit reports `Obs` as the weight sum. The
option now restores the raw counts:

| mode | `Obs` | `Mean` |
|---|---|---|
| default (weighted) | 400 | -0.227511 |
| `noweights` | **200** | **-0.181012** |
| raw column | — | **-0.181012** |

**A judgement call I got wrong first:** I expected an explicitly supplied `weights=`
to beat `noweights`. The option text is a statement about the OUTPUT ("ignore
weights"), not about where the weights came from, so honouring a hand-passed weight
while claiming to ignore weights would be the same silent contradiction. Implemented
per the documentation, with the reasoning recorded in the test.

**An audit of the reverse direction** — options that ARE implemented — found no
defects: unknown kwargs raise `TypeError` in `estat_vif`/`estat_summarize`/`estat_ic`,
and `nosort`, `correlation` and `variables=` all change the output. The `nosort` check
needed care: with two nearly equal VIFs the sorted and unsorted orders coincide, so a
broken `nosort` passes. That is the same trap round 33 hit; the fixture now forces VIFs
of 329 against 1.0 and asserts the two orders differ BEFORE testing either.

**Tests: 2544 → 2561 passing.**

### Added — `estat gof, group(#)`, the Hosmer-Lemeshow test

`lfit.ado:268` collapses observations into quantile classes of the fitted probability
(`q = group * cumw / obs`), then forms the Pearson statistic over those classes with
`df = group - 2`. The type was previously refused.

**Three attempts at the class boundary, and only the third was right:**

| attempt | class sizes |
|---|---|
| increment when `scaled[i] >= current + 1` | `[199, 100, …, 1]` |
| same, judged on the previous row | still shifted |
| **`floor(scaled) + 1`, capped at `group`** | **`[99, 100, …, 101]`** |

The first version still produced a perfectly plausible chi-square. Only inspecting the
**size distribution** exposed it, so a test now asserts each class is within 2 of
`n / group`.

**Testing it needs a continuous regressor.** With a discrete one the number of distinct
fitted probabilities caps the class count — a 4-level covariate can only form 4 classes
(`df = 2`), so asserting "10 classes" there would be asserting a fiction.

**Adding the branch also meant copying its display and return contract, which I did
not do at first:**

* the header hardcoded `"logistic"`, so a **probit** fit reported "Goodness-of-fit test
  after logistic model" — a statement about which model was fitted, not a cosmetic
  difference;
* `Variable: <response>` was missing, because only the Pearson branch passed `depvar`;
* `to_dict()` omitted **`N`** — `lfit.ado:91-98` returns five scalars and we returned
  four, while the docstring quoted the full range.

A guard now asserts the grouped statistic differs from the uncollapsed one: if
`group(#)` silently returned the plain Pearson number, both would agree and the
mislabelled result would look correct.

**Tests: 2540 → 2544 passing.**

### Added — `estat auc`, the area under the ROC curve

`logit_estat.ado:19-21` dispatches `estat auc` to `lroc, nograph`, and `lroc.ado:47-49`
integrates the ROC curve by trapezoid:

```stata
replace `p' = sum((`spec'-`spec'[_n-1])*(`sens'+`sens'[_n-1]))
return scalar area = `p'[_N]/2
```

That integral is identically the Mann-Whitney U statistic over the two group sizes, and
it is implemented in that rank form: numerically stable, and checkable against
`scipy.stats.mannwhitneyu` rather than against a re-run of the same integral. Measured
on the same data both give 0.942624.

`lroc` returns exactly two scalars — `N` and `area` — which `to_dict()` reproduces.

**Two of my own test assumptions were wrong, and both were the same mistake.** I
expected flipping the outcome, and negating the predictor, each to turn AUC into
`1 - AUC`. They do not: the model REFITS, the coefficient changes sign (measured
-2.4234), and the predicted ordering is preserved. AUC depends only on the ranking, so
any monotone transformation of a single predictor leaves it unchanged — which is now
what the test asserts, across negation, affine scaling and `exp`.

Because an invariance test cannot detect an inverted implementation, a companion test
supplies the sensitivity check: more noise must give a lower area, and a useless
predictor must sit near 0.5.

**A cross-check worth keeping:** `logit` and `probit` give the *same* AUC to 1e-10. The
link function changes the probabilities but not their order, and the ROC curve depends
only on the order — so the agreement validates both code paths at once.

Eligibility follows the dispatch: `logit` and `probit` (`probit.ado:259` sets
`e(estat_cmd)`), not `ologit`, which sets no `e(estat_cmd)` and whose help file has no
`auc` section. A single-class response is refused rather than reported as 0.5, which
would disguise "nothing to discriminate" as "no discrimination".

**Tests: 2527 → 2540 passing.**

### Fixed — refusals that named the wrong reason for `predict, scores`

Every command documenting `scores` creates **multiple** variables — one per equation:

* `nbreg` — the regression score and the dispersion score (`nbreg_postestimation.sthlp:172-181`);
* `ologit` — "The number of score variables created will equal the number of outcomes";
* `tobit`/`truncreg`/`intreg` — the regression equation plus the auxiliary parameter's equation.

`predict` returns one array per call, so the shape cannot be honoured. The refusal used
to be the generic `predict: 'tobit' supports (...); got 'scores'`, which reads as "this
package lacks the feature". That is a different claim from "the shape cannot be
returned here", and it hides the real danger: returning only the regression score
silently drops the others, and reusing the Poisson `y - mu` ignores the dispersion
entirely. All five now say so.

**The spelling asymmetry is Stata's own** — `poisson` documents `score` (singular, one
equation), everything else `scores`. A test compares both help files directly, so a
future "tidy up" cannot rename one away from its documentation.

**One more type falls out of the same audit:** `alpha`/`lnalpha`/`stdplna` are
documented as **`gnbreg`-only** predictions. Plain `nbreg` fits a constant alpha, so a
per-observation alpha column would be one number repeated — implying the dispersion
varies when the model says it does not. They are correctly absent, now pinned.

**Getting the message to actually appear took three attempts** — the check lives in two
separate dispatch branches (`declared` and the `else` fallback) plus an earlier
`dispatch` guard, and `nbreg` has `declared is None`. Extracting
`_unsupported_reason(model, kind, allowed)` and calling it from both places is what
made one message cover every path. Same lesson as round 125: duplicated logic has to be
changed everywhere, so it should not be duplicated.

**Tests: 2510 → 2527 passing.**

### Added — `predict, pr(n)`, `pr(a,b)`, `ir` and `score` for the count families

Four documented prediction types were missing from `poisson`/`nbreg`:

| type | meaning | source |
|---|---|---|
| `pr(n)` | `Pr(y = n)` | `poisson_postestimation.sthlp:147-148` |
| `pr(a,b)` | `Pr(a < y < b)` | `:106` |
| `ir` | incidence rate `exp(xb)` | `:141-142` |
| `score` | `d ll / d eta` | `:163-164` |

**Two mistakes worth recording, both caught by tests rather than by reading.**

**`pr` means different things in different families.** In `logit`/`probit`/`ologit` it
is the plain predicted probability and takes no argument; in the count families it is a
mass point and requires `n`. The first implementation dispatched on the spelling alone,
so every logit `pr` call suddenly demanded a count. It is now gated on the family.

**`nbreg` is not a Poisson.** The first version reached for `poisson.pmf` for both.
Measured against the correct negative binomial — `Var(y) = mu + alpha*mu²`,
`alpha = exp(lnalpha)`, so `nbinom(size=1/alpha, p=1/(1+alpha*mu))` — the Poisson result
disagrees. The wrong version looks entirely reasonable and ignores the dispersion the
model was fitted to estimate.

**The interval form is a strict one.** `:106` prints `Pr(a {ul:<} y {ul:<} b)`, so both
endpoints are excluded: `pr(2,3) == 0`, not `P(y=3)`. That identity is asserted directly,
because `cdf(b) - cdf(a)` — the natural-looking implementation — fails it.

**`nbreg`'s `score` is deliberately NOT registered.** Its score carries the dispersion
factor; returning the Poisson expression would be a number computed for a different
likelihood. A registry entry that raises is exactly the defect the registry test exists
to catch, so the type is absent rather than apologetic.

The internal "registered but has no implementation" check caught my own misplacement of
the `ir`/`score` branches twice — it is more reliable than testing by hand.

**Tests: 2490 → 2510 passing.**

### Fixed — one parameter-mapping implementation instead of three

Rounds 123 and 124 each turned up a postestimation table disagreeing with the
coefficient table about how a parameter is spelled: `estat vce` printed the
interaction as `x1:x2` (patsy) where the table printed `x1#x2` (Stata), then
`estat vif` did the same. Each module carried its **own** `_display_name`, and the
copies had drifted — the VIF one handled the constant but never the separator.

`estat vce` also used patsy's **row order**, putting `_cons` first while the table
put it last. That is the more dangerous half: a covariance matrix is square, so any
permutation looks structurally fine while `names[i]` refers to a different parameter
in each table.

**Both are fixed by removing the duplication.** The mapping now lives in
`westata/postestimation/names.py`; `vce` and `vif` delegate to it and keep a thin
`_display_name` wrapper so existing imports still work. A test asserts the two
wrappers agree with the shared function for every spelling, and another asserts all
three tables name the same regressors — set equality across tables is the check that
would have caught the original drift immediately.

The new module also states a distinction that three separate fixes have now depended
on:

| function | produces | slash |
|---|---|---|
| `stata_param_names` | the names `e(b)` **stores** | dropped (`ologit.json` holds `cut1`) |
| `stata_display_name` | the names the **matrix tables** print | dropped |
| (coefficient table) | the names the **table** prints | **added back** |

Conflating the first and third is what made `nl`'s `/b0` disappear in round 122.

**Tests: 2464 → 2490 passing.**

### Fixed — `estat ic`'s Model column, and `estat summarize` on a factor model

**`estat ic` printed a literal `"."` in its Model column.** A dot reads as "not
available", yet the command name was always known — it is `e(cmd)`. The column now
shows `regress` / `logit` / `poisson`. The dot survives only as a last resort for a
result built with no command at all, because a blank cell is less informative than a
visible "unavailable".

`estat ic` is a builtin with no `e/estat_ic.ado`, so the exact cell width cannot be
read out of Stata's files; what the row is FOR settles the label. That limit is stated
in the test docstring rather than papered over.

**`estat summarize` crashed on any categorical variable:**

```
ValueError: could not convert string to float: 'b'
```

One factor column lost the WHOLE table, including the numeric variables the caller
asked about. Stata reports the underlying variable
(`estat_summarize.sthlp:38` mentions factor-variable labelling); it cannot compute a
mean of a string, so the row keeps `Obs` and leaves the numeric cells missing. Missing
cells now print as Stata's `.` rather than `nan` — Stata never prints `nan`.

**The factor path also exposed a rendering inconsistency, and fixing it took three
wrong attempts.** Because `stata_param_names` refuses on ambiguous factor terms, the
fallback rendered patsy's `Intercept` — so the SAME command showed `_cons` on a numeric
model and `Intercept` on a factor one. The three failures were:

1. renaming in the fallback but not reordering — right names, wrong order;
2. applying `order` to labels a second time — **every row showed its neighbour's
   coefficient**;
3. a whitelist for slash-displayed parameters — `nl`'s `/b0` disappeared.

What actually holds: `stata_param_names` already returns Stata's order (no second
permutation); only the fallback path needs `order`; and the slash is decided from the
ORIGINAL spelling rather than a list.

> Reordering and renaming are two independent axes. Mixed together they misalign — and
> a misaligned table is structurally perfect, with the right number of rows. Only
> checking each label against its own value finds it.

**Tests: 2443 → 2464 passing.**

### Fixed — `F_f` used the wrong R², and an existing test had locked the bug in

**The symptom needed no reference at all:** on weakly clustered panel data `e(F_f)`
came out as **-0.00891**. An F statistic is a ratio of mean squares; it cannot be
negative.

**The cause is a trap Stata's own author flagged in a comment**
(`xtreg_fe.ado:505-506`):

```stata
/* not the same as e(r2) returned from _regress */
scalar `r2' = 1 - e(rss)/e(tss)
ereturn scalar F_f = ((`r2'-`r2c')/e(df_a))/((1-`r2')/e(df_r))
```

The `r2` in that formula is `1 - rss/tss`, NOT `e(r2)`:

| quantity | `xtreg_fe.json` |
|---|---|
| `1 - rss/tss` | 0.9531797 |
| `e(r2)` | 0.9299367 |

Substituting `e(r2)` gives 17.075 where the fixture records **28.085188842551904**.
The fixture's `p_f` confirms the fix independently: `f.sf(28.085, 29, 148)` reproduces
the stored p-value exactly, which also pins `df_a=29`, `df_r=148`.

**A pre-existing test asserted the wrong formula.** `test_fe_F_f_compares_within_r2_against_pooled_r2`
recomputed `F_f` from `e["r2"]` and passed — because the implementation made the same
mistake. That test now uses `1 - rss/tss` and additionally asserts `F_f >= 0`, so the
negative value could never come back.

**The rendered line now appears below the table** with Stata's exact wording:

```
F test that all u_i=0: F(39, 159) =  .578879
Prob > F               =     0.9765
```

I first wrote "F test of u_i=0", taken from `xtreg.sthlp:1098`'s *description*. The
*printed text* is in `whatsnew13.sthlp:1165-1168`: the statistic is "reported below the
results table as 'F test that all u_i=0'". The words `that all` are part of the output,
and a test now asserts both that the correct string is present and that the paraphrase
is not.

Checked across 24 DGPs (6 seeds × 4 entity-effect strengths): `F_f` is never negative.

**Tests: 2426 → 2443 passing.**

### Added — the panel variance-decomposition block under the coefficient table

`xtreg` prints its variance decomposition beneath the table:

```
     sigma_u |      .3587119
     sigma_e |      1.052965
         rho |      .1039869   (fraction of variance due to u_i)

       corr(u_i, Xb) =    .04905242
```

The four keys are confirmed present in `xtreg_fe.json` (`sigma_u`, `sigma_e`,
`rho`, `corr`), so this is reconstruction rather than guesswork.

**One deliberate omission.** Stata prints a standard error beside each sigma, but
`e()` stores no such standard error — only the estimates. The block prints the
estimate alone, and a test asserts the line carries exactly one number. Borrowing
a standard error from `e(sigma)` or deriving one would fill a column Stata sources
differently.

**The rho identity is checked on the printed values**, not just their labels:
`rho == sigma_u² / (sigma_u² + sigma_e²)`. Printing three numbers from three
independent sources would pass a "labels present" test while describing three
different fits.

**Tests: 2421 → 2426 passing.**

### Added — Stata's ANOVA table for Regress-style fits

Stata prints the sums of squares as a table with the fit statistics BESIDE it
(``p10_outputs.txt:97-102``):

```
      Source |       SS           df       MS
-------------+----------------------------------   Number of obs   =  100
       Model |  .044144718         1  .044144718   F(1, 98)        = 0.04
    Residual |  107.398435        98  1.09590219   R-squared       = 0.0004
-------------+----------------------------------   Adj R-squared   = -0.0098
       Total |  107.442579        99  1.08527858   Root MSE        = 1.0471
```

The right-hand column REPLACES the stacked header — printing both would repeat
"Number of obs" and "R-squared", which Stata never does. `Total` SS is derived
(`mss + rss`; `regress` stores only the other two) and `Total` df is
`df_m + df_r`, which equals `N - 1` with a constant.

**Three things this broke, all worth naming:**

1. **A deleted helper.** I replaced `_header_block_kind` while adding the helper
   functions and left the call site dangling. Rebuilt from the `_HEADER_BLOCK` table
   that already existed — and made the table the first lookup, which also restored
   `arima`'s "no fit block" behaviour that my hand-rolled `dist` heuristic had lost.
2. **`ivregress` classified as ML.** 2SLS is a regression: it has an F/Wald test AND
   `R-squared`, but `dist == "z"`. It now takes the Regress block explicitly.
3. **`summary()` crashed on factor terms.** `stata_param_names` deliberately REFUSES
   when a factor's Stata spelling is ambiguous (Stata emits a level row plus a zero
   base row; we hold one column). That refusal is right for a name-mapping caller,
   but a RENDER must not die on it — it now falls back to the names it has.

**Tests: 2407 → 2421 passing.**

### Fixed — the last invented `e()` keys, and the dependants a rename breaks

Continuing the reverse audit, checked in the evidence order the previous round
established (fixture first, then ado, then help file):

| key | fixture | ado | help | verdict |
|---|---|---|---|---|
| `N_cds`/`N_cdf` | yes | — | `logit.sthlp:243-244` | **correct, left alone** |
| `n_truncated` | no | no | no | invented, removed |
| `lower`/`upper` (truncreg) | no | no | `llopt`/`ulopt` | renamed |
| `lnsigma` (intreg) | no | no | no | invented, removed |
| `n_left`/`n_right`/`n_interval`/`n_uncensored` | no | no | `N_lc`/`N_rc`/`N_int`/`N_unc` | renamed |

`TruncatedRegress._extra_scalars` now returns only `{"llopt": ..., "ulopt": ...}`, and
`IntervalRegress._extra_scalars` returns `{}` — the correct counts already come from
`_interval_counts` and `se_sigma` from the delta method. The truncation count stays
an internal attribute for diagnostics rather than pretending to be a Stata scalar.

**`xttobit` had the same stale names.** `xttobit.sthlp:241-243` and `:274-275`
confirm `N_unc`/`N_lc`/`N_rc`/`llopt`/`ulopt`, so `panel_nonlinear.py` was corrected
too — a family-wide rename means checking every module, not just the obvious one.

**One of my expected values was wrong, not the code.** For mixed censoring I
expected `N_lc = 80` from `isneginf(lower)`, but the implementation said 68: twelve
rows have BOTH bounds infinite (indices where `%5` and `%7` coincide), so they carry
no information and belong to no category. `_interval_counts`'s mutually-exclusive
classification was right; the test now asserts the four kinds sum to LESS than `n`
and says why.

**The rename broke four tests, and that is the instructive part.** `predict.py` still
read `e("lower")`, so `predict, e` and `predict, ystar` silently fell back to "no
limit". The reader now prefers `llopt` with the old spelling as a fallback, and six
test references were updated.

> This is the **second** time in this session that a producer-side change broke a
> consumer silently — the first was round 74's deleted `reghdfe` registration.
> Renaming or removing a capability requires searching every reader.

**Tests: 2407 passing** (the count held: ~11 assertions were rewritten in place
rather than added).

### Fixed — auditing what we OVER-report, and a rename that caught its own dependency

Rounds 98-109 chased keys we were **missing**. This round went the other way: take
every key we report and check whether Stata has it at all.

**`rreg` was reporting 11 keys that are not macros.** `rreg.ado` contains exactly
ONE `ereturn` statement (the `cmdline` at line 219) and inherits everything else
through `ereturn repost`; `scale`, `aa`, `lambda` and `tune` are `tempname` locals
inside the ado. The 11 keys moved to a `rreg_detail` attribute — still available for
diagnostics, no longer pretending to be `e()` scalars.

**Then I over-corrected, and the fixtures caught it.** I removed
`consonly`/`k_autoCns`/`noconstant` from the logit family because they are not in
`logit.sthlp`. They ARE real:

```
logit_sim.json   consonly=0.0  k_autoCns=0.0  noconstant=0.0  k_eq_model=1.0  rc=0.0
nbreg.json       same five keys
ologit.json      same five keys
```

These come from the shared estimation machinery, so no single command's help file
lists them. **The fixtures outrank the help file** — restored, with the reasoning in
the code so nobody repeats the mistake.

The distinguishing test between "invented" and "real but undocumented" is **whether a
captured Stata run contains it**, not whether a `.sthlp` mentions it.

**`tobit`'s censoring limits were misnamed.** `tobit.ado:131-132` stores them as
``e(llopt)``/``e(ulopt)`` — the option names — while we called them `lower`/`upper`,
so `e(llopt)` read as missing.

**That rename broke four tests, which is the useful part.** `predict.py` still read
`result.e.get("lower")`, so `predict, e` and `predict, ystar` silently fell back to
"no limit". The reader now checks `llopt` first and keeps the old spelling as a
fallback. A rename in the producer needs a search across consumers — the same lesson
as round 74's deleted `reghdfe` registration.

**`N_cds`/`N_cdf` were verified, not changed.** Both fixtures report `0.0`, but that
is a property of their data (every covariate pattern contains variation), not a
hardcoded zero: with a continuous regressor each observation is its own pattern and
the two counts partition the sample. Both behaviours are now asserted.

**Tests: 2403 → 2407 passing.**

### Fixed — four `e()` keys we stored under names Stata does not use

A static audit of every relevant ado separated `ereturn local NAME "value"`
(sets the macro) from `ereturn local NAME` with no value (**clears** it). The
forward direction came back clean — no estimator reports a macro Stata only ever
clears. The reverse direction found four gaps, and all four had the same shape:
**the number existed, under a name no Stata consumer would look for.**

| we had | Stata has | source |
|---|---|---|
| `n_uncensored` / `n_left` / `n_right` | **`N_unc` / `N_lc` / `N_rc`** | `tobit.sthlp:254-256` |
| — | **`N_bf`** (obs before truncation) | `truncreg.sthlp:247` |
| — | **`N_unc`/`N_lc`/`N_rc`/`N_int`** | `intreg.sthlp:242-245` |
| — | **`se_sigma`** | `intreg.ado:416-417` |
| — | **`sum_w`** | `qreg.ado:279`, `qreg.sthlp:507` |

That is more insidious than a missing feature: the number is right and the feature
works, but `e(N_unc)` raises a `KeyError` for anyone following the manual. The old
`tobit` spellings are kept as aliases so existing callers do not break.

**Two details that had to be got right:**

* `N_bf` is the count **before** truncation. It has to be captured in
  `from_formula` *before* the out-of-range rows are dropped — one step later and
  the original size is gone forever.
* `se_sigma = sigma * se(lnsigma)` (`intreg.ado:416-417`), the delta method on
  `sigma = exp(lnsigma)`. Taking `sigma`'s own diagonal entry instead gives a
  different number entirely. `truncreg` has no `/lnsigma`, so it must NOT get the
  key — asserted separately.

**Verified against the data, not just against the docs:** the `tobit` counts sum to
`e(N)`, the `intreg` kinds partition the sample, `sum_w == N` unweighted, and the
`se_sigma` identity holds to 1e-10.

**Tests: 2392 → 2403 passing.**

### Fixed — `k_aux` on the remaining limited models, and reading `qreg`'s ado correctly

**`tobit`, `truncreg` and `intreg` were missing `e(k_aux)`, which all three set.**
`tobit.ado:153`, `truncreg.ado:252` and `intreg.ado:418` each carry
``k_aux = 1`` (one auxiliary parameter — ``lnsigma`` / ``sigma``). `nbreg` and
`ologit` already had it.

All three gaps came from the same cause as round 105: these estimators **build
their own `e()`** rather than sharing `_DiscreteBase` (`tobit.py`'s MRO is
`(Tobit, object)`; `truncreg`/`intreg` live in `limited.py`).

**Usefully, `logit` and `poisson` correctly LACK the key** — their ado files
contain no `k_aux` at all, so a blanket "add it everywhere" would have invented a
zero where Stata has no key. That absence is now asserted too.

**Three models, two `rank` conventions.** I first asserted the single formula
`rank == df_m + 1 + k_aux` and failed twice before getting the picture:

| model | `rank` is | formula |
|---|---|---|
| `tobit` | slopes + intercept + `lnsigma` | `df_m + 1 + k_aux` |
| `nbreg` | slopes + intercept + `lnalpha` | `df_m + 1 + k_aux` |
| `ologit` | slopes + **cut points** (no intercept) | `df_m + k_aux` |

A second failure was my own arithmetic: three categories have **two** cut points,
not three. Both errors were in my model knowledge, not the code.

**`qreg`'s missing keys turned out to be correct.** `qreg.ado` uses two forms of
the same statement with opposite meanings:

* `ereturn local name "value"` — sets the macro;
* `ereturn local name` with **no value** — CLEARS it.

`qreg.ado:175-194` issues a bare block of ``ereturn local r2``/``mss``/``rss``/
``rmse``/``r2_a``/``ll``/``ll_0``/``title``/``model`` inside the `fvops` branch.
Reading those lines as documented stored results is precisely how an invented key
gets added — they report nothing. `vcetype` and `kernel` are conditional
(`qreg.ado:266-273`) and absent at the defaults, also correctly.

**Tests: 2377 → 2392 passing.**

### Fixed — panel inheritance leaks: a coincidental `theta` and a fabricated sigma family

**`xtreg, be` was publishing six keys it does not have.** `xtreg_be.ado:148-166`
contains

```stata
corr `XB' `depvar'
est scalar r2_o = r(rho)^2
```

`corr` there is the **command**, and `r(rho)` is its return value; they build
`r2_o`/`r2_w` and are not `e()` keys at all. Reading them as keys put
`sigma_u`/`sigma_e`/`sigma`/`rho`/`corr`/`ui` on a between-estimator result. The
between fit is Regress on the entity means, so there is no panel/epsilon decomposition
to report. A `_stores_sigma` flag now scopes the family to `fe`/`re`.

That is a "false friend" worth naming: **grepping a word in an ado can hit a
command, an option or a comment** — the context decides.

**`xtreg, fd` was correct by accident.** It inherits from `PanelRegressRE`, so
`_stores_theta` was `True`; the key was absent only because the theta block is
guarded by `isfinite(sigma_u)` and `fd` happens to have no `sigma_u`. A future
change that started computing one would have silently begun reporting theta for a
model that never quasi-demeans. Every panel estimator now declares its own flags
explicitly, and a test pins all of them.

**Kept, not swept up in the cleanup:** `be` genuinely sets `r2_b`
(`xtreg_be.ado:132`), so removing the inherited sigma block must not remove it —
asserted separately.

**One gap recorded rather than guessed:** `xtreg, fd` is documented with
`r2_w`/`r2_o`, which we do not store. `xtreg.ado` contains neither — they are set
by the per-method sub-programs `xtreg_fe`/`xtreg_re`/`xtreg_be`, and `xtreg, fd`
has no sub-program of its own. Its within/overall R-squared definition cannot be
read out of the ado, and the help file lists it in a block mixing every variant.
A formula derived from the pooled regression would be a number with no source, so
the gap is pinned by a test instead.

**Tests: 2367 → 2377 passing.**

### Fixed — panel `theta`: a missing distribution branch and an inherited leak

**`xtreg, re` was reporting a single `theta` on unbalanced panels.**
`xtreg_re.ado:368-379` branches on `e(Tcon)`:

```stata
if e(Tcon) {
    est scalar theta = <thetav>
}
else quietly {
    summ thetav, d
    est scalar thta_min/p5/p50/p95/max
}
```

The two forms are **mutually exclusive**. With unequal group sizes there is no
single theta to report — each entity's theta depends on its own `T_i`. The code
computed one theta from the AVERAGE group size: a plausible number inside [0, 1],
with no population behind it. Unbalanced panels now store `thta_min/5/50/95/max`,
verified against a per-entity recomputation to 1e-12 and checked for ordering.

**`xtreg, be` was carrying a `theta` it should not have.** `xtreg_be.ado` contains
no `theta` at all — the between estimator runs Regress on the entity means and never
quasi-demeans. The cause was inheritance: `PanelRegressBE(PanelRegressRE)` picked up
`_stores_theta = True`. The flag is now switched off explicitly, and a test pins
that `fe`, `be` and `fd` store no theta while `re` does. This is the same trap as
round 91, where `_Ordered` overrode `fit` and bypassed a base-class fix.

**Where to look matters.** `xtreg.sthlp` mixes the `fe` and `re` keys in one
section, and I first read `thta_*` as a fixed-effects key. The real location is
`xtreg_re.ado` — **help files organise by topic, ado files by execution**, and the
latter is the authority.

Panel identities that came out exact: `rho = σu²/(σu²+σe²)`,
`theta = 1 − σe/√(T·σu²+σe²)`, `sigma = √(σu²+σe²)`, `r2 == r2_w`, and
`r2_b == 1` for a single regressor (a saturated between fit — recorded so it is
not later "fixed").

**Tests: 2348 → 2367 passing.**

### Added — an identity-checking layer, and the limits of each identity

Rounds 92–94 found two defects that only an **internal** comparison could expose:
a fabricated `e(df_r)` (caught by `N - df_r == rank`) and an over-broad fix that
stripped it from `xtivreg`. Existence checks never see either. The identities are
now tests, and the tests also record where each one does NOT apply.

**`e()` scalar identities** (`test_e_identities.py`):

| identity | holds for |
|---|---|
| `r2 == mss / (mss + rss)` | Regress, quantile |
| `ll == -N/2 * (log 2pi + log(rss/N) + 1)` | Regress |
| `chi2 == 2 * (ll - ll_0)` | logit, poisson |
| `ll_0` == the constant-only fit's `ll` | logit |
| `N - df_r == rank` | Regress-family |

**Three models break the last one, and NONE of them is a defect:**

| model | what happens | why |
|---|---|---|
| `Tobit` | `N - df_r` = 1 against `rank` 3 | `tobit.ado` sets `df_r = N - df_m`; `rank` also counts `lnsigma` |
| `PanelRegressFE` | `N - df_r` = 41 (= 60 groups + 1) | `df_r` absorbs the entity effects |
| panel `r2` | 0.0088 against `mss/tss` = 0.2244 | `r2` is the WITHIN R²; `r2_o` is the overall one |

Every one of those was my invariant being applied to the wrong model. The lesson:
**when an identity fails, ask first whether it applies — not whether the code is
wrong.** Each convention is now pinned explicitly rather than left implicit, and
the panel one is labelled as recorded-from-implementation because
`xtreg.sthlp:1023` does not spell it out.

**Postestimation vs `e()`** (`test_postestimation_identities.py`):

| check | result |
|---|---|
| `estat ic` AIC `= -2*ll + 2*rank` | exact |
| `estat ic` BIC `= -2*ll + log(N)*rank` | exact |
| `estat_ic.aic - e(aic)` `= N(1 + log 2pi)` | exact |
| `estat summarize` mean / SD vs the raw data | exact |
| `tolerance == 1/VIF`, `mean_vif` == column mean | exact |
| single-regressor VIF == 1; collinear pair > 20 | as expected |
| `estat vce` diagonal `== bse**2` | exact |

The `e(aic)` gap is the round-12 finding; pinning its **size** turns it from a
suspicious mismatch into a documented convention.

**Tests: 2326 → 2348 passing.**

### Fixed — `e(cmd)`/`e(properties)` restored, and a fabricated `e(df_r)`

**Two macros that every command carries were missing everywhere.**
`regress.sthlp:435-441` documents `cmd`, `properties`, `predict`, `title` and
`vcetype`; an audit found the first two absent from **every** estimator. Both are
recoverable without invention:

* `e(cmd)` — `model_name` already holds Stata's command name;
* `e(properties)` — documented as the **constant** `b V` in every help file.

`e(title)`, `e(vcetype)` and `e(cmdline)` stay absent. They are per-command English
strings ("Linear regression", "Robust") and `cmdline` records the command as the
user typed it — there is no field to recover any of them from, and a
plausible-looking fabricated string is worse than a missing key. A test pins the
absence so a future change cannot quietly start inventing them.

**A fabricated `e(df_r)` was found by an identity check.** For `Regress`,
`N - df_r == rank` held; for `logit` and `poisson` it gave 0 instead of 2. The
cause: `StataResults.__init__` injected `df_r` **unconditionally**. But
`logit`/`poisson`/`nbreg`/`ologit` document only `e(df_m)` — their tests are
z-tests with no residual degrees of freedom — so a logit result was carrying a
`200.0` Stata never stores.

**The fix could not key on `dist` alone.** Suppressing the injection for z-based
models also stripped `df_r` from `xtivreg` and `xtpcse`, and `xtivreg.sthlp` DOES
document it (three times). The rule is now: an estimator that passes `df_r` in its
own `e()` dict keeps it; only the unconditional injection is conditional.

`df_resid` — the statsmodels-facing attribute used by the t and F distributions —
is untouched. "Stata's `e()` has no such key" is not the same as "the number does
not exist".

One identity check was a **false alarm of my own**: `N - df_m - df_r == 1` fails
for `tobit`, but `tobit.ado` defines `df_r = e(N) - e(df_m)`, so the sum is `N` by
construction. The formula was right; my invariant was not.

**Tests: 2293 → 2326 passing.**

### Fixed — `e(depvar)` was missing across six estimator families

`lfit.ado:116-120` prints two header lines, and implementing the second
(`Variable: <depvar>`) exposed that the discrete results carried **neither**
`response_name` **nor** `e(depvar)` — even though `logit.sthlp:264` lists
"e(depvar) — name of dependent variable".

An audit showed the gap was far wider: `tobit`, `truncreg`, `intreg`, `ologit`,
`qreg` and `rreg` **all** document the macro, and none of those estimators set it.

**Two things made the shared fix insufficient:**

* `Tobit`'s MRO is `(Tobit, object)` — it does **not** inherit `_DiscreteBase`,
  so an upper-layer fix never reached it;
* `_Ordered` (`ologit`/`oprobit`) **overrides `fit`** with its own
  `StataResults` construction, bypassing the base class path.

**The fix is two-layered.** `StataResults.e` now falls back to `response_name`
when the estimator did not record `depvar` — deliberately in the property rather
than the constructor, because `response_name` is assigned after construction. Each
estimator then needed one line to set `response_name`.

All six now report it:

```
Tobit               depvar='y'
TruncatedRegress            depvar='w'
IntervalRegress              depvar='lo hi'   # an interval is TWO columns; Stata stores both
OrderedLogit        depvar='rep'
QuantileRegress  depvar='y'
RobustRegress    depvar='y'
```

Also corrected while in `lfit`: the header label. `lfit.ado:117-119` prints
"logistic" for logit and "probit" for probit; the implementation had "logistic"
hard-coded, so a probit table claimed to be logistic.

**The reusable lesson: a base-class fix is not a family-wide fix.** Every
estimator has to be checked for whether it actually goes through the shared path.

**Tests: 2279 → 2293 passing.**

### Added — `estat gof` after `logit`/`probit` (`lfit`'s Pearson test)

Round 85 recorded that `logit_estat.ado:17-19` dispatches `gof` to `lfit` — a
different test from the Poisson `poisgof` — and that the refusal named the wrong
reason. It is now implemented: `lfit.ado:44-97` collapses observations by
covariate pattern and forms

```
chi2 = sum_j (obs_j - exp_j)^2 / (exp_j (1 - exp_j / w_j)),   df = m - nvar
```

**Two details had to be read out of the ado rather than assumed.**

**`nvar` includes the intercept.** `Getivars` (`lfit.ado:480-504`) counts the
COLUMNS of `e(b)` and only strips `_cons` from the variable LIST — `nvar` itself
is never decremented. So `df = m - (regressors + 1)`. My first version asserted
`m - 1` and the test caught it.

**A pattern whose expected count leaves `(0, w)` still counts towards `m`.**
`lfit.ado:83-92` sets `touse = (w > 0)` — the expected count plays no part — then
`ret scalar m = r(N)`. Only the chi-square TERM is guarded. My first version
`continue`d before incrementing, so boundary patterns lost a degree of freedom:

| case | before | after |
|---|---|---|
| ordinary (4 patterns) | m=4, df=2 | unchanged |
| perfect separation (2 patterns) | m=0, df=-2 | **m=2, df=0** |

That is a quiet error by construction: `df` feeds the p-value, so dropping one
would inflate p while every number still looked reasonable.

**Weighted fits are refused, not guessed.** `lfit_p.ado:123-128` shows the test is
weight-aware in Stata, but a `freq_weights` fit here expands the result arrays
(`nobs = sum(w)`) while the design keeps one row per observation — the residual
vector came back with 5 entries against a 300-row design. The covariate-pattern
grouping cannot be recovered from those pieces, so the call refuses and says why
rather than mis-grouping rows silently.

**`group(#)` (Hosmer-Lemeshow) remains refused**: it needs the quantile-collapsing
loop at `lfit.ado:252-367`, and returning the Pearson number under the HL label
would be worse than refusing.

`lfit` is deliberately NOT exposed as a standalone command — `lfit.sthlp:6-8` calls
it out of date since Stata 9, superseded by `estat gof`.

**Tests: 2265 → 2279 passing.**

### Fixed — `estat` eligibility now comes from each command's dispatch table

Rounds 80-83 showed that inferring eligibility from `e()` contents fails in BOTH
directions at once. The panel estimators store `e(rss)`/`e(mss)` on their pooled
regression, so the least-squares guard let `estat hettest`/`ovtest` through (they
returned numbers Stata never reports) **while** `estat summarize` was refused for
lack of retained data (a gap — the frame was held all along).

The authority is `*_estat.ado`. `xtreg_estat.ado:15-28`:

```stata
if (substr(`"`subcmd'"',1, 2) == "su" | `"`subcmd'"' == "ic") {
    estat_default `ZERO'
}
local allowed_butsum "hausman mundlak vce"
if strpos(`"`allowed_butsum'"',`"`subcmd'"') == 0 {
    display as error "estat `subcmd' not valid"
}
```

`xtreg` allows exactly five: summarize, ic, hausman, mundlak, vce.

| call | before | after |
|---|---|---|
| `estat summarize` | refused ("data not retained") | **works** |
| `estat hettest` | returned a number | refused |
| `estat ovtest` | returned a number | refused |

`PanelRegressFE`/`PanelRegressRE` now retain `model_data` and `e(depvar)`; `hettest` and
`ovtest` refuse panel models by name.

**The same check cleared the other estimators** and confirmed they were right:

| command | allowed | source |
|---|---|---|
| `logit` | classification, gof, auc, + estat_default | `logit_estat.ado:8-24` |
| `rreg` | none (`e(estat_cmd)` cleared) | `rreg.ado:214` |
| `ivregress` | firststage, overid, endogenous, ... | `ivregress_estat.ado:20-56` |

**One genuine gap found and deliberately NOT closed.** `logit_estat.ado:17-19`
dispatches `gof` to `lfit`, which is a Pearson chi-square over covariate patterns
(`df = m - k`) or a Hosmer-Lemeshow statistic (`df = m - 2`) — a different test
from `poisgof`. Our refusal says "gof is only defined after poisson", which is the
**wrong reason**. Implementing it needs the quantile-collapsing loop in
`lfit.ado:252-320`, and bolting on a new statistic without its own verification
tests is the pattern this session keeps rejecting. The gap is recorded with a test
that asserts the mismatch explicitly, so nobody mistakes the current refusal for a
correct one.

**Tests: 2249 → 2265 passing.**

### Fixed — the estat grid over all 23 estimators: two crashes, two false positives, one real gap

Round 72 ran `estat` against 8 estimators. Widening it to all 23 found issues in
every direction.

**Two crashes.** `estat_summarize` raised a bare `KeyError` on `MultivariateRegress` and
`SeeminglyUnrelatedRegress`: their coefficient names carry an equation prefix (`y:x2`, `x1:_cons`),
which never matched a plain data column, so the variable list came out empty and
the fixed column selection failed. `estat_summ.ado:15` accepts an equation list, so
multi-equation support was always intended. The prefix is now parsed — before the
colon is an equation (= a response), after it a regressor — and `e(outcomes)` is
read where present. An empty list now raises a `ValueError` naming the available
columns instead of letting `KeyError` escape: **an uncaught exception is not a
refusal, because it does not tell the caller why.**

**Two silent false positives.** Both returned a number where Stata refuses, and
both looked entirely plausible:

| call | returned | why it is wrong |
|---|---|---|
| `estat vif` after `IV2SLS` | 1.000203 — *identical to Regress* | `ivregress_estat.ado:20-56` never dispatches `vif`; `estat_default.ado` offers ic/summarize/bootstrap/vce only |
| `estat hettest`/`ovtest` after `rreg` | finite statistics | `rreg.ado:214` sets `e(estat_cmd)` to **empty**, so Stata offers no estat at all |

The IV case is the most deceptive kind of bug: IV and Regress share the same design, so
recomputing the Regress VIF yields exactly the right-looking answer for the wrong
command.

**One real gap, found by questioning a refusal.** Round 79's grid showed
`estat_summarize`/`estat_vif` as `ref` on `RegressHighDimFixedEffects` and it read as a deliberate
limitation. It was not: `reghdfe` supports both, and the estimator had held the
frame all along — it was simply never attached to the result. `RegressHighDimFixedEffects.fit` now
retains `model_data`, `design_matrix` and `e(depvar)`.

That last one is the lesson worth keeping: **a refusal can mean "should not
support" (correct) or "could support but lacks the data" (a gap)**, and a matrix
marking both as `ref` cannot tell them apart.

**Tests: 2238 → 2249 passing.**

### Fixed — six "registered but broken" predict types, and an options audit

**A registry audit (24 models, ~90 registered types) found six entries that were
advertised and then refused** — the same defect class as round 74's `ue`.

| model | type | cause |
|---|---|---|
| `nbreg` | `n` | parameter count (3, incl. `/lnalpha`) vs design columns (2) |
| `newey_west` | `index` | a synonym for `xb` the base dispatcher cannot serve |
| `xtreg, fd` | `xb`/`stdp`/`stdf`/`fitted` | design had 2 columns against 1 coefficient |
| `zip`/`zinb`/`ztp`/`tnbreg` | `residuals` | Stata documents no residuals for these |

Two were genuine defects rather than bookkeeping. **`xtreg, fd`** kept a
two-column design against a one-coefficient model (differencing drops the
intercept), so every type failed with a matmul dimension error. **`nbreg`'s `n`
is its DEFAULT type** (`nbreg_postestimation.sthlp:91`: "number of events; the
default") yet was unreachable: `n = exp(xb)` needs only the design columns and the
existing slice already ignored `/lnalpha` — the guard was simply in the wrong
order.

The other four were removed from the registry, with the Stata source quoted in the
comment (`zip_postestimation.sthlp:86-93`, `tnbreg_p.ado:20`).

**Round 77 closed the audit's blind spot.** Seven models had been *skipped* because
the audit fixture could not build them — and skipping is not verification. Each is
now built with the arguments it actually needs (`select()` for heckman, `treat()`
for etregress, two LHS columns for intreg, `y >= 1` data for ztp/tnbreg). All
pass; no further registry lies.

**Round 78 audited the OPTION axis** — the one the method×estimator and
type×estimator grids never touched, and the same blind spot that hid
`SimultaneousQuantileRegress(seed=None)` for 70 rounds. All 26 documented option values run, and each is
asserted to *change* the output: `mtest()` (bonus/holm/sidak/noadjust, per
`_mtest.ado:84`), `hettest method()` (normal/iid/fstat), `vif uncentered`/`nosort`,
`imtest white`, `ic df()`, `classification cutoff()`, `vce correlation`.

**One false alarm, caused by my own test data.** `vif nosort` first looked ignored.
`vif.ado:121-122` sorts by VIF descending unless `nosort` is given — but the
fixture had two nearly identical VIFs (59.41 both), so sorted and unsorted order
coincided. With clearly different VIFs the effect is immediate: `[x2, x3, x1]`
versus `[x1, x2, x3]`. That is the third time this session that a *test fixture*
failed to distinguish the property under test.

**Tests: 2172 → 2238 passing.**

### Fixed — `IV2SLS` had no working `predict`, and `xtreg` now offers its FE components

**An audit of the full predict grid (18 types × 9 estimators) found an entire
column dead.** Every `IV2SLS` predict type raised "the design matrix was not
retained", because the IV result never received one. Per-type tests had all
passed, each "correctly" asserting the refusal — **seventeen refusals in a column
read as careful design, not a missing feature.** The design is now retained and
`xb`, `residuals`, `stdp` etc. work, with `xb + residuals` reconstructing the
response.

This complements round 72 exactly: there, methods that *should* refuse returned
plausible numbers; here, methods that should work refused everything. Both are
invisible without comparing the whole row or column.

**`xtreg, fe` gained its documented error-component types.** Round 73 refused
panel predict because the panel-effect semantics looked ambiguous; round 74 read
`xtreg_postestimation.sthlp:127-134`, which settles it:

| type | meaning |
|---|---|
| `xb` | `a + xb` — the default, WITHOUT `u_i` |
| `xbu` | `a + xb + u_i` |
| `ue` | `u_i + e_it`, the combined residual |
| `u` | `u_i`, the fixed error component |
| `e` | `e_it`, the overall error component |

Implementation detail that mattered: `fittedvalues` is `y - e_it` and therefore
**already includes `u_i`**, so the split is
`u_i = mean_by_entity(fittedvalues) - mean_by_entity(a + xb)`. Five identities now
hold, including the strongest independent check —

```
sd(u) == e(sigma_u)   # 0.36129872, exact
```

— where `u_i` is recovered from the fitted values and compared against the value
the estimator itself stored.

**Two "registered but non-functional" entries were removed**: `ue` (always raised
`UnsupportedError` before it was implemented) and `reghdfe` (no design matrix).
Advertising a type that then raises is worse than not listing it.

**One regression I caused and fixed.** Deleting the `reghdfe` entry in round 74
left an existing test still asserting `reghdfe` had predict types, so the full
suite showed one failure. The test is corrected and a new one pins that `reghdfe`
no longer registers — **the lesson being that removing a capability requires
searching the tests that depended on it.**

**Tests: 2150 → 2172 passing.**

### Fixed — a crashing default path, and two silently wrong `estat` results

**`SimultaneousQuantileRegress`/`BootstrappedQuantileRegress` crashed when no `seed` was given.** The bootstrap read
`DEFAULT_SEED`, a constant that was never defined:

```python
generator = Mt19937_64(DEFAULT_SEED if seed is None else seed)   # NameError
```

Every existing test passed `seed=...`, so the default path — the one a new user
takes first — was never executed. It now draws a fresh seed (matching Stata's
`c(seed)` behaviour) and records it; **deliberately not a fixed constant**, which
would have replaced a crash with "every run identical", a different wrong answer.

**Two `estat` methods returned plausible numbers where they should refuse.**
`estat_heteroskedasticity_test` and `estat_omitted_variables_test` are methods on every result, but both are
least-squares tests:

* `hettest.ado:108,155` uses `e(rss)/e(N)` and `e(mss)/2`;
* `ovtest` regresses residuals on powers of the fitted values and compares sums of
  squares.

A `logit` result stores neither `e(rss)` nor `e(mss)`, yet both ran anyway — and
the answers were nearly indistinguishable from the Regress ones:

| test | logit (meaningless) | Regress (correct) |
|---|---|---|
| `hettest` | 0.00496 | 0.00487 |
| `ovtest` | 1.3478 | 1.3508 |

Nothing looks wrong: right magnitude, no error, plausible test statistic. Both now
raise a typed `ValueError` naming the estimator. `estat_heteroskedasticity_test` on `nbreg` also
used to raise a raw `IndexError`, now the same refusal.

**Guards against over-correction.** `estat ic` and `estat vce` apply to any
estimated model and are asserted to keep working on non-linear fits, so a blunt
"refuse everything non-linear" change would fail loudly.

**New test dimension: default paths.** A full-matrix audit (8 estimators × 12
`estat` entries, plus the smallest legal call for 21 estimators and 2 bootstrap
variants) is now a permanent file, `tests/test_default_paths.py` — built precisely
because a test that always supplies an optional argument never exercises what
happens without it.

**Tests: 2103 → 2150 passing.**

### Added — equation-aware predict for `mvreg`/`sureg`, and a script-macro audit

**`mvreg` and `sureg` now predict per equation.** A stacked multiple-equation fit
has `nobs = equations * n` and one coefficient vector spanning every equation, so
`X @ b` is not defined; `_SystemResults.predict` therefore handles the
equation-aware form (`equation()` is 1-based, defaulting to the first equation).
`sureg`'s equations may carry different regressors, so its design is a **list** of
matrices, not one stacked array.

**An invented identifier was found and corrected.** Round 67 set
`e(predict) = "mvreg_p"` — a name derived from the command. `ado/base/m` has no
`mvreg_p.ado`; `mvreg.ado:124` says:

```stata
est local predict "reg3_p"
```

The error is silent by construction: `e(predict)` is a string, so nothing fails at
runtime. `sureg` also runs through `reg3` (`sureg.ado:14,45`) and had no
`e(predict)` at all; both now name `reg3_p`.

**A sweep for the same class of error.** A script collected every
`e(predict)`/`e(estat_cmd)`/`e(cmd)` from live results and checked each name
against the ado tree: **0 invented names**. But it exposed the reverse gap —
`newey_west.ado:218` sets `eret local predict newey_p`, and the package stored it only
as the Python attribute `predict_cmd`, **never in `e()`**. `newey_west.sthlp:168-180`
lists eight macros; all are now in `e()`, which grew from 7 keys to 15.

The lesson generalises: **an attribute existing is not the same as `e()` carrying
it.** A Stata-shaped consumer reads `e()`.

**One more column-order trap, in my own verification script.** I checked
`sureg`'s `xb` against `X @ b` with `X = [ones, x1]`, but `_design()` places the
constant LAST (`[x1, _cons]`, matching Stata's `e(b)`), so the check failed and
looked like an implementation bug. It was the third time this session that a
*verification* script had the column order wrong — not the code.

**Tests: 2089 → 2103 passing.**

### Added — `manova` predict, and `mvreg`'s `e(Sigma)`

**`manova` now implements `manova_p`.** Round 63 withdrew `e(predict)` because the
result kept neither the design matrix nor the coefficients — that judgement was
right at the time. This round retains them (`design_matrix`, `coefficients`,
`fitted_values`, `responses`), so the macro is accurate again.

Six types, following `manova_p.ado`: `xb`/`index` (fitted values), `stdp`,
`residuals`, `difference` (`xb1 - xb2`, `ado:100-106`) and `stddp`. `equation()`
is 1-based and defaults to the first dependent variable (`ado:38-44`).

**Two semantic errors in the first implementation, both caught by checking the
definition rather than the numbers:**

* `stdp` was `rmse/sqrt(n_cell)`. `manova_postestimation.sthlp:151-154` defines it
  as the standard error of the fitted value, i.e. `sqrt(x'Vx)`. On a saturated
  one-way design the two agree to the digit (0.15582963), which is exactly why the
  shortcut looked correct — it just is not the definition.
* `stddp` was `sqrt(se1² + se2²)`, which assumes the equations' errors are
  uncorrelated. They correlate at **0.17** here. The cross-equation term
  (`- 2 x'V12x`) matters: 0.23204 without it, 0.21149 with it, a **9% error** with
  no implausibility to give it away. Verified against an independently built
  `V12` to 1e-10.

**`mvreg` stores `e(Sigma)`.** `mvreg.sthlp:194` spells it with a capital S ("Sigma
hat matrix"); the package used lowercase `sigma`. Both spellings are now present —
`e["Sigma"]` matches Stata, `e["sigma"]` keeps older callers working — and
`sigma_ij = u_i'u_j/(n-k)` was re-derived independently (exact match). Eight macros
were added at the same time (`cmd`, `depvar`, `eqnames`, `properties`,
`estat_cmd`, `asbalanced`, `asobserved`).

**The round-63 rule fired again.** I first wrote `e(predict) = "mvreg_p"` for this
result too, then measured: its `predict` method raises `ConsistencyError` because
the design is not retained. **A method existing is not the same as a method
working.** The macro and both margins macros were withdrawn, with a test pinning
that absence.

**Tests: 2072 → 2089 passing.**

### Added — `manova`: the other three multivariate statistics, and a full `e()`

`docs/GAP_REGISTER.md` listed "Pillai/Lawley-Hotelling/Roy — only Wilks' λ
implemented". `mv_glossary.sthlp` gives all four as functions of the eigenvalues
λ of `E^-1 H`:

| statistic | definition |
|---|---|
| Wilks' lambda | `prod 1/(1+λᵢ)` |
| Pillai's trace | `sum λᵢ/(1+λᵢ)` |
| Lawley-Hotelling | `sum λᵢ` |
| Roy's largest root | `λ_max/(1+λ_max)` |

**A real numerical defect surfaced.** Wilks was computed as
`det(E)/det(E+H)`. On a design with `cond(E) ≈ 3e12` that disagreed with the
eigenvalue product by **2e-4** while the other three were exact — an error in the
4th digit, invisible without comparing the two routes. All four statistics now
come from a single eigen-decomposition, so they cannot drift apart.

**Three of my own assumptions were wrong:**

* `L + V = 1` holds only with *exactly one* eigenvalue (otherwise off by 1.4e-4);
* `eigvals(E^-1 H)` is unreliable — the matrix is not symmetric, and it returned a
  wrong-signed real root;
* at `cond(E) ≈ 3e12` no route gives "the" answer: the smallest eigenvalue is
  3.4e-11, so `E^-1/2` loses symmetry. I wanted to assert which route was correct;
  the data does not support that, so the test asserts the property that IS
  guaranteed — the implementation matches its own eigenvalues.

**`e()` went from 7 keys to 21**, covering `manova.sthlp:216-249`. The key point:
`e(r2)`, `e(rmse)`, `e(F)` and `e(p_F)` are **per-equation vectors**, not
multivariate tests —

> e(r2) — R-squared for **each equation**

Cross-checked against a separate `Regress` per response, exact to 1e-10:

| response | manova R² | Regress R² | manova F | Regress F |
|---|---|---|---|---|
| y1 | 0.36940469 | 0.36940469 | 25.482435 | 25.482435 |
| y2 | 0.17319174 | 0.17319174 | 9.111956 | 9.111956 |

An older test asserted *every* `e()` value is a float; too strong, since
`manova.sthlp` documents string macros and vectors. It now checks each kind
separately.

**One macro was withdrawn rather than faked.** Round 62 set
`e(predict) = "manova_p"`, but `ManovaResult` has no `predict` — `manova_p.ado:16`
uses `_pred_me` (equation-aware, supporting `equation()`/`stddp`/`difference`) and
needs the design and coefficient matrices, neither of which this result retains.
Advertising a function that raises `AttributeError` is worse than omitting it, so
`e(predict)` and the two margins macros are gone until predict exists.

**Refused:** `manovatest` prints an F approximation and p-value for each
statistic, but `_manovatest` is a builtin with no ado, no Mata source and no
documentation. The four statistic *values* have a definition in
`mv_glossary.sthlp` and are implemented; the F approximations have no basis, so
they are not invented.

**Tests: 2055 → 2072 passing.**

### Added — `newey_west`: regression with Newey-West standard errors

The HAC engine landed in rounds 27-30 and is verified against Stata; what was
missing was the command itself, which `docs/GAP_REGISTER.md` had listed as ⬜
"HAC regression (in-model HAC supported, standalone command not done)".

`newey_west` is **not a new estimator**: `newey_west.ado:96` fits the point estimates with
`_regress` and only the variance differs. The implementation therefore reuses
`Regress` with a HAC VCE rather than re-deriving anything, and the value comes from
the command surface.

**Validation, transcribed from `newey_west.ado`:**

| rule | source |
|---|---|
| `lag()` required, no default | `ado:15`, `sthlp:55` |
| negative lag refused | `ado:24-27` |
| `tflag == 2` (interval > 1) refused **even with `force`** | `ado:74-77` |
| `tflag == 1` (irregular) needs `force` | `ado:78-81` |
| only `aweight` accepted | `ado:15` (`[aw/]`) |

`lag(0)` reproduces **HC1**, not HC0 — the ratio is exactly `sqrt(N/(N-K))`,
cross-checking the round-30 finding independently.

**The surface had to be narrowed, not inherited.** `newey_west.ado:191` builds `e()`
with `mat post`, so it does not extend `regress`'s collection;
`newey_west.sthlp:156-187` lists exactly `N df_m df_r F p lag rank`. `regress`'s
`r2`/`rss`/`mss`/`rmse`/`sigma`/`ll` do not exist for `newey_west` and are removed.
Likewise `newey_p.ado:20` offers only `xb index stdp residuals` — the influence
diagnostics require `vce(ols)` (`regress_postestimation.sthlp:152-153`).
`index` is a **synonym for `xb`** (`newey_p.ado:54`), so it maps rather than
refuses.

The rendered header is `newey_west`'s own (`newey_west.ado:245-258`): `Maximum lag` in the
left column, `F`/`Prob > F` on the right, and **no R-squared, Adj R-squared or
Root MSE**.

**Two self-inflicted regressions caught by the checks:**

1. Renaming `model_name` to `"newey_west"` broke *every* `predict` type — the dispatch
   table is keyed by `model_name`, so all four raised
   `no prediction types registered`. Registering `"newey_west"` fixed it.
2. `__str__` first delegated to `StataResults.summary()`, which is the
   **statsmodels** layout and printed `R-squared: .` / `Adj R-squared: .` — the
   exact rows Stata never shows for `newey_west`. It now calls
   `render_summary(..., style="stata")`.

Also the 4th failed direction-of-effect assumption in this session: "a larger lag
widens every variance" is false (intercept variance 0.00503 → 0.01695 while the
slope variance 0.00539 → 0.00454), because the lag-j term is a signed
cross-product. The test now asserts that the result *moves*.

**Tests: 2007 → 2055 passing.**

### Added — `r(mineig)` and `r(mineigcv)`: the weak-instrument diagnostics

Round 49 recorded both as unimplementable for want of a Stata reference. Round 50
found a reference that does not need Stata at all.

**`mineig` — the Cragg-Donald minimum eigenvalue.** With ONE endogenous regressor
the canonical-correlation matrix is 1x1, so its only eigenvalue *is* the first
stage's partial R-squared; and the partial-F identity ties that to the printed F:

```
partial_r2 = F / (F + N - k)
```

Three independently computed quantities must therefore agree, and they do:
`mineig = partial_r2 = F/(F+N-k) = 0.2111030772778157` to 1e-16.

**That identity caught a real bug.** The first implementation returned
`mineig = 0.21434` against `partial_r2 = 0.21110` — a 1.5% gap. Cause: when a model
has no included exogenous regressors, `included_matrix` is empty and `_ols`
short-circuits to a zero fit, so `_residualise` never demeaned. Uncentred columns
shifted the eigenvalue. 0.21434 is an entirely plausible number on its own; only
the identity exposed it.

**Round 51 checked that the fix moved the numbers to the right place.** The same
helper feeds `partial_r2` and `f`, so the fix changed values that already existed.
Recomputing via the restriction form `1 - RSS_full/RSS_restricted` — a path that
never touches `_residualise` — agrees to 1e-10 across four model shapes, for both
`partial_r2` and `f`. A fix that merely changes a number is not a fix.

**`mineigcv` — the Stock-Yogo critical values.** `Calcmineigcv`
(`ivregress_estat.ado:2483-2668`) stacks three hard-coded tables into a 3x4
matrix: relative bias (5/10/20/30%), TSLS worst-case size and LIML worst-case size
(10/15/20/25%). All three tables are transcribed verbatim — they are Stock and
Yogo's published simulation values, and any closed form would be an approximation
of an approximation. Row/column selection follows the ado exactly, including the
cases where a whole row is missing.

**A substantive finding, not a defect:** on the fixture data `mineig = 0.203`
against a weakest threshold of `7.25`, so the model is flagged as a weak-instrument
case. My first test asserted the instruments were strong enough to clear the
threshold and failed — that was an assumption about the data, not about the code.

**Tests: 1965 → 1995 passing.**

### Fixed — `estat endogenous` mis-dispatched for LIML and GMM

Both estimators returned 2SLS tests. `ivregress_estat.ado:1002-1019` dispatches
only two:

```stata
if "`e(estimator)'" == "2sls"        Endog2sls
else if "`e(estimator)'" == "gmm"    Endoggmm
else  di as error "not available after ... estimator" ; exit 321
```

**LIML falls into that final `else`** — it has no endogeneity test at all, under
any VCE. **GMM uses `Endoggmm`**, which reports the GMM C statistic
(`C = e(J) - J'` from a constrained refit), never a Durbin-Wu pair or the
Wooldridge score.

| estimator | before | now |
|---|---|---|
| `2sls` | Durbin-Wu / robwool / acwool | unchanged |
| `liml` | reported 2SLS tests | `NotImplementedError` |
| `gmm` | reported 2SLS tests | `NotImplementedError` (C statistic unimplemented) |

**Why the GMM C statistic is not implemented — checked, not assumed.** The
constrained refit needs a reduced-dimension weight matrix:
`S = W^-1`, drop the challenged moment's row/column, invert back. linearmodels
rejects it —

```
ValueError: initial_weight must be a 3 by 3 array
```

— and Stata performs the step inside the Mata builtin `_iv_gmm_cstat`, which ships
no ado source to transcribe. **Two independent blockers.** A test asserts that
exact error, so a future linearmodels release that accepts a reduced weight matrix
will fail it and prompt a revisit.

**`estat firststage` was checked and is correct.** All three estimators return the
same first-stage statistics (`partial_r2 = 0.23428551`), because `FirstStage`
(`ado:468-500`) depends only on the `e(instd)`/`e(insts)`/`e(exogr)` split and has
no estimator check — first-stage regressions are method-independent.

One gap found and deliberately left open: `FirstStage` also returns
`r(mineig)`/`r(mineigcv)` (the Cragg-Donald minimum eigenvalue and its Stock-Yogo
critical values), which this package does not expose. `mineig` comes from the Mata
builtin `_iv_craggdonald_wrk` with no ado source and no reference value to compare
against; adding a number nobody can check is the practice round 17 already
rejected for the weighted standard deviation. Recorded rather than guessed.

**Tests: 1957 → 1965 passing.**

### Added — HAC for `IVLIML` and `IVGMM`, and the correct overid dispatch per estimator

Rounds 44–46 extended HAC to the k-class and GMM estimators and fixed two
behaviours found while checking them.

**No implementation was needed.** I had recorded that LIML/GMM HAC "needs the
two-step weight matrix rewritten". That was wrong: linearmodels ships
`KernelCovariance`, a Bartlett Newey-West sandwich that accepts `kappa`, so both
estimators already support it. Forwarding the bandwidth is enough.

**A comment of mine was also wrong.** `iv.py` said "for LIML `kappa > 1` makes the
k-class bread indefinite". Measured: eigenvalues `[113.84, 312.19]`, all positive,
condition number 2.74. `kappa` is 1.00057 — nowhere near enough to lose
definiteness. That comment was the reason HAC was skipped in the first place.

**The small-sample factor had to be unified.** After wiring it, `liml`/`gmm` HAC
at lag 0 agreed *exactly* with HC0 while `2sls` did not. `newey_west.ado:187`:

```stata
mat `v' = (`xtxi'*`xtx'*`xtxi')*(`nobs'/`tdf')
```

`newey_west` applies `nobs/tdf` **unconditionally** — it has no `small` option — but
the IV default is `SSC(adj=False)`, so HAC fell through the `else` branch and lost
the factor. With a dedicated branch the three estimators agree exactly:
`HAC(lag=0)/HC0 = sqrt(400/398)`.

**`estat overid` dispatched wrongly for LIML.** It returned the Wooldridge score,
but `ivregress_estat.ado:354-357` says "tests not available after LIML estimation
with robust VCE" — LIML has no robust/HAC test at all, unlike 2SLS. Reporting the
score there applies a 2SLS bread (`Xhat'Xhat`) to a k-class fit whose bread is
`(1-kappa)X'X + kappa X'P_Z X`. LIML now refuses; GMM still returns Hansen's J
unconditionally, matching `OverIDgmm` (`ado:408-436`).

| estimator | nonrobust | HC0/HC1 | HAC | cluster |
|---|---|---|---|---|
| `2sls` | Sargan | Wooldridge score | Wooldridge score | refused |
| `liml` | Sargan | **refused** | **refused** | refused |
| `gmm` | Hansen J | Hansen J | Hansen J | Hansen J |

**Tests: 1943 → 1957 passing** across the three rounds.

### Fixed — `IV2SLS` reported coefficients in the reverse block order

`iv_liml.json`'s own metadata settles this: its cmdline is
`ivregress liml y x2 (x = z1 z2)` and its names are `['x', 'x2', '_cons']` —
the **endogenous** regressor precedes the included exogenous one. This package
builds the design as `exog + endog`, so the orders differ whenever both blocks
exist.

| formula | `stata_param_names` |
|---|---|
| `y ~ z1 + [x ~ z2]` | `['x', 'z1', '_cons']` |
| `y ~ [x ~ z1 + z2]` | `['x', '_cons']` |

`_formula_rhs_order` excludes the constant so it holds only variable names.

Also confirmed — rather than assumed — that `reghdfe` needs no such record: with
no intercept, patsy leaves numeric columns in written order, so
`y ~ x2 + x1 | firm` keeps `['x2', 'x1']` and `y ~ 1 + x1 + x2 | firm` simply
drops the intercept.

### Added — cross-estimator consistency tests for the Stata surface

Rounds 41–43 changed the coefficient ordering in three places, each verified
locally. `tests/test_stata_surface_family.py` (37 assertions) now pins the
properties that must hold for **all 14 estimators at once**:

1. `stata_param_names` has no duplicates (the round-39 defect was four
   coefficients sharing the label `g`);
2. `stata_params` is a permutation of `params` — a rename, never a refit;
3. `stata_cov_params` is symmetric with the same diagonal multiset;
4. `_cons` precedes any auxiliary parameter (`cut1`.., `lnalpha`);
5. unmappable terms raise `NotImplementedError` rather than inventing a row.

All 14 pass with zero problems. One suspicion of mine was wrong and is worth
recording: I doubted `PanelRegressFE fe` should report `_cons`, but
`xtreg_fe.json`/`xtreg_re.json`/`xtreg_be.json` all have
`names = ['x1', 'x2', '_cons']` — the implementation was right.

### Fixed — auxiliary parameters kept a display slash and sat in the wrong place

Round 40's sweep covered the Regress family but not the ML models. Extending it found
two differences.

**The slash is formatting, not `e(b)`.** Stata prints auxiliary equations with a
leading slash (`/lnalpha`, `/cut1`) but stores them without it. The fixtures are
decisive:

| fixture | names |
|---|---|
| `nbreg.json` | `['x1', '_cons', 'lnalpha']` |
| `ologit.json` | `['x1', 'x2', 'cut1', 'cut2']` |

**And auxiliary parameters come last.** `nbreg.json` puts the dispersion *after*
`_cons`, not among the regressors. My first attempt stripped the slash but left
the position alone, producing `['weight', 'lnalpha', '_cons']` — the reverse of
Stata's layout.

Stata's order is now: regressors (formula order) → `_cons` → auxiliary
parameters. Verified:

| model | `stata_param_names` |
|---|---|
| `nbreg` | `['weight', '_cons', 'lnalpha']` |
| `ologit` | `['weight', 'cut1', 'cut2', 'cut3', 'cut4']` |
| `logit` | `['weight', 'mpg', '_cons']` (no auxiliary parameters) |
| `Regress` | unchanged, still matches `regress_auto.json` |

One test of mine was itself wrong — `assert "/lnalpha" in ordered` treated the
result object as iterable and raised `TypeError`; it now inspects `param_names`.

**Tests: 1896 → 1943 passing** across rounds 41–43 together. (Round 41's own
count was an estimate — the full suite was interrupted mid-run by a request to
batch those runs, so the number here is the measured total once all three rounds
landed.)

### Fixed — interaction terms kept patsy's `:` instead of Stata's `#`

Rounds 37–39 each exposed a boundary defect in `stata_param_names`, so this round
stopped adding surface and probed instead: 17 model shapes (plain, reversed, no
intercept, intercept-only, binary, three-valued numeric, log term, interaction,
IV, IV-HAC, one- and two-way FE, logit, poisson, panel FE/RE) against every public
accessor.

All 17 returned finite values or refused cleanly — **zero silent wrongness** by
the criteria the probe could check (duplicate names, non-finite coefficients).
But the probe cannot detect "the name differs from Stata's", and manual inspection
found one:

```
patsy: x1:x2
Stata: x1#x2
```

`stata_param_names` promises Stata's spelling, so this was a real omission. It is
now renamed. The rename is safe rather than a guess because the **position is
already correct** — only the separator differs:

| formula | `stata_param_names` |
|---|---|
| `y ~ x1 * x2` | `['x1', 'x2', 'x1#x2', '_cons']` |
| `y ~ x2 * x1` | `['x2', 'x1', 'x2#x1', '_cons']` |

One behaviour was confirmed correct while probing: a numeric column with three
distinct values (`rep78`, 1–5) is a **continuous** regressor in Stata and must not
be factor-expanded. westata agrees. The same column passed as a *string* would be
factor-coded by patsy and would then be refused — which is the right split.

**Tests: 1892 → 1896 passing.**

### Fixed — a multi-level bare factor collapsed four coefficients onto one name

Round 38's rule keyed on the `C(...)` prefix. Checking `reghdfe` with a factor
found it missing a real error:

```
y ~ x1 + g | firm        # g is a five-level STRING column, written bare
param_names: ['x1', 'g[T.b]', 'g[T.c]', 'g[T.d]', 'g[T.e]']
stata names: ['x1', 'g', 'g', 'g', 'g']      # four coefficients, one label
```

That is not an error message — it is a **wrong table**, which is worse. Four
distinct coefficients silently shared the name `g`.

The rule now refuses a term when **either** holds:

1. it expands into **more than one** level column — which a bare column can do;
2. the caller wrote an explicit **`C(...)`** — needed because a binary factor
   produces only one surviving level column (the base joins the intercept), so
   condition 1 alone would let it through. `regress_auto_factor.json` shows why
   that matters: `i.foreign` has **four** `e(b)` rows including a zero
   `0b.foreign`.

| form | level columns | verdict |
|---|---|---|
| `mpg ~ weight + foreign` (bare binary) | 1 | aligns; matches the fixture |
| `mpg ~ weight + C(foreign)` (explicit) | 1 | refused — Stata adds a zero base row |
| `y ~ x1 + g \| firm` (bare, 5 levels) | 4 | refused — would duplicate a name |

`reghdfe` with numeric regressors is unaffected: patsy leaves purely numeric
columns in written order, so it needs no `_formula_rhs_order` record.

**Tests: 1887 → 1892 passing.**

### Fixed — `stata_param_names` invented a row for factor terms

Round 37 added the Stata-ordered accessors and verified them on plain regressions.
Checking the factor boundary found the implementation producing a **misleading
name** rather than a useful one.

`regress_auto_factor.json` has four coefficients:

```
names = ['weight', '0b.foreign', '1.foreign', '_cons']
b     = [-0.00659, 0.0, -1.65003, 41.6797]      <- the base level is 0
```

This result has three columns, because patsy absorbs the base level into the
intercept. Round 37 mapped `C(foreign)[T.Foreign]` to `C(foreign)` — a name that
**does not exist in Stata's `e(b)`**. A caller would read it as a valid row.

The accessors now refuse instead:

```python
result.stata_factor_terms   # ['foreign']
result.stata_param_names    # NotImplementedError, naming the term
result.stata_cov_params     # same refusal
```

Inventing a plausible-looking row that corresponds to nothing is worse than an
error, so the message names the offending term and points at `params`/`bse`.

**The distinction that matters is syntactic, not data-driven.** A bare
``mpg ~ weight + foreign`` must still work: ``auto.dta``'s ``foreign`` column
holds strings, so patsy factor-codes it, yet Stata reports a single ``foreign``
row and ``regress_auto.json`` indeed has three names. Only an explicit ``C(...)``
is a level expansion. My first attempt keyed on "is this column a 0/1 numeric
dummy", which wrongly refused the bare case; the check is now on what the caller
wrote.

| case | `stata_param_names` | `b` agreement |
|---|---|---|
| bare `foreign` | `['weight', 'foreign', '_cons']`, matches the fixture | 1.6e-12 |
| explicit `C(foreign)` | `NotImplementedError` naming `foreign` | — |

**Tests: 1882 → 1887 passing.**

### Added — Stata-ordered coefficient accessors

Comparing the three reproducible fixtures scalar by scalar found **13/13 agreeing**
— and then a `b`/`V` comparison that looked catastrophic:

```
regress_auto.json:  max|b - ours| = 41.6797     max relative V diff = 1.16e+07
```

The fits were never wrong. The **order** was: Stata reports `e(b)` as
`weight foreign _cons` — the order the formula wrote them, constant last — while
patsy alphabetises and puts the intercept first, yielding
`[Intercept, foreign[T.Foreign], weight]`. Reordered, `b` agrees to 1.6e-12 and
`V` to 1.6e-15.

That is a genuine usability defect: a caller comparing `result.params` against
Stata's `e(b)` sees a 41.7 difference in the first element and reasonably
concludes the model is estimated wrongly. New accessors remove the trap:

```python
result.stata_param_names   # ['weight', 'foreign', '_cons']
result.stata_params        # e(b) order
result.stata_cov_params    # e(V) order
```

**The order has to come from the formula.** patsy destroys the written order, so
`Regress.from_formula` records `_formula_rhs_order` and hands it to the result. Two
tests pin that: `mpg ~ weight + foreign` and `mpg ~ foreign + weight` produce
*different* `stata_param_names`, which could not happen if the order were
alphabetical or data-driven.

One test deliberately asserts the trap still exists in `params`, so if a future
refactor made `params` Stata-ordered it would fail — the right moment to
reconsider the accessors.

Also removed a block of dead code in `linear.py` left after a `return`.

**Tests: 1871 → 1882 passing.**

### Documented — the real verification boundary of the conformance fixtures

An audit prompted by round 35's self-referential test found something more
important than the defect itself.

**Only 3 of the 21 fixtures can be compared numerically.** `regress_auto`,
`regress_auto_factor` and `regress_auto_robust` are fitted on `auto.dta`, which
ships in the tree. The other 18 describe synthetic datasets that are **not
shipped**; each carries a `cmdline` and usually a `datasignature`
(`180:4:580615418:931814339`), which proves the data existed but cannot
reconstruct it.

**Consequently the fixture-driven tests compare key sets, not values.** That is a
legitimate check — the key exists, under the right name — but it does not prove
the number. What *does* validate numbers is identity testing: `test_nbreg_comparison_block`
checks `2*(ll - ll_c) == chi2_c` and `test_reghdfe_within` checks
`1 - rss/tss_within == r2_within`, using the fixture's own recorded values to
validate a relation. Those are sound and worth keeping.

So the `e()` surface has three verification strengths, and previous rounds'
"100% fixture coverage" claims referred to the weakest one:

| strength | scope |
|---|---|
| numeric comparison against Stata | 3 `regress_auto*` fixtures |
| identity check over recorded values | a handful (nbreg, reghdfe, var) |
| key-name coverage | all 21 fixtures |

That distinction had not been written down and was easy to misread.
`tests/test_fixture_verification_scope.py` now pins all three: the reproducible
set, that no test compares a result field directly to an unreproducible fixture's
number, that the `auto` fixtures really are value-checked, and that this section
exists.

**A flaw in my own audit.** The first scan matched values with `f"{value:.6f}"`
and flagged short integers such as `3`, `500` and `2.0`, which appear everywhere.
It briefly produced the wrong conclusion that *no* test checked any value. The
false positives of an audit tool look exactly like defects in the thing audited.

**Tests: 1866 → 1871 passing.**

### Added — `reghdfe`'s absorbed bookkeeping: all 13 estimators now cover their fixtures

Round 23 recorded eight `reghdfe` keys as unfakeable because they "count singleton
drops inside reghdfe's iterative solver". That was wrong: the fixtures give enough
identities to derive every one of them.

```
N_full          = N           (nothing dropped)
N_hdfe          = 1 or 2      (absorbed dimensions: one per effect in _k_fe)
num_singletons  = 0
drop_singletons = 1           (an option flag, not a count)
df_a_initial    = 30 / 36     (sum of the effect level counts)
df_a_redundant  = 0 / 1       (one shared-constant partition per extra dimension)
df_a            = df_a_initial - (df_a_nested + df_a_redundant)
```

All five `reghdfe_*` fixtures now reach 100%, along with every other estimator:
**13 of 13**.

**A real semantic difference between two commands.** `areg` and `reghdfe` define
`df_a` differently, and each fixture proves its own side: `areg.json` reports 29
for 30 groups (`k_absorb - 1`, intercept reported separately) while
`reghdfe_firm.json` reports 30 (`= df_a_initial`, intercept absorbed). `RegressHighDimFixedEffects`
announces itself as `reghdfe`, so it follows that convention; a class flag records
the choice.

**A connected bug.** `F_absorb` recomputed `df_a = absorbed_levels - 1` locally,
bypassing the corrected `e(df_a)`. Under two-way absorption the two disagreed, so
`F_absorb` contradicted the `df_a` printed beside it. It now reuses `e(df_a)`.

**A test defect I have to own.** The `test_areg_*` tests added in round 22 used the
`auto` data while asserting `areg` formulas — but `areg.json`'s `cmdline` is
`areg y x1 x2, absorb(firm)`, a 180-row panel, not `auto`. Those tests were
self-referential from the start: they compared the implementation against a formula
recomputed from the same implementation's output. They now verify `RegressHighDimFixedEffects`'s internal
consistency on `auto` (which is `reghdfe` semantics) and say so.

**Tests: 1866 (the deferred-gap test was replaced rather than added).**

### Added — `e()` for `ManovaResult` and `JohansenResult`

Neither exposed its stored results.

**`manova`** (`manova.sthlp:216-225`) has eight scalars: `N`, `k`, `k_eq`,
`df_m`, `df_r`, `df#`, `rank`. `df_m` is the term's hypothesis df (`g-1`),
`df_r` is `N-g`, and `df#` carries **no extra underscore** (`df1`, not `df_1`) —
the same convention as `var`'s `df_m1`. `ManovaResult` gained an `n_equations`
field so `k` and `k_eq` are read rather than guessed; the first version did guess
it from `statistics` and was corrected.

**`vec_rank`** (`vec_rank.sthlp:179-210`) has ten scalars plus eight vector-valued
entries (`max`, `trace`, `ll`, `lambda`, `k_rank`, `aic`, `sbic`, `hqic`) — 18
keys total. The log likelihood at rank `r` is

```
ll(r) = -T/2 * (neqs*(1 + ln 2pi) + ln|S00| + sum_{i<=r} ln(1 - lambda_i))
```

**The decisive check** is that the `trace` statistic rebuilds exactly from the
same eigenvalues, `trace(r) = -N * sum_{i>r} ln(1 - lambda_i)`, at `k_ar_diff` =
0, 1 and 2 — verified to 1e-10. That proves `ll` and `trace` read *one* fit at
*one* `N`; a mismatch in either would break the identity, which a formula
transcription alone would not catch.

**Two numbers I got wrong.** `e(n_lags)` reported 0 because `resolved` is
`k_ar_diff = lags - 1` while Stata's `n_lags` is the VAR lag order, so it is
`k_ar_diff + 1`. Separately I briefly suspected `e(N)` was wrong — it was not;
my hand-written expectation had subtracted the lag twice. The implementation was
right and the assertion was wrong, the same shape as the round-13 `r2_c` and
round-17 weighted-sd mistakes.

**Tests: 1851 → 1866 passing.**

### Added — `regF`, the augmented-regression endogeneity test

Round 32's only remaining gap. Transcribed from `ivregress_estat.ado:1285-1325`
and the `RobReg` helper:

```
x2hat_i  = fit of endog_i on (exog + addlinst)
augmented: y ~ exog + endog + x2hat
test x2hat  ->  joint F
```

**A mistake that produced F = 0.** My first version estimated the augmented model
as a genuine 2SLS. The result was **F = 0.0, p = 1.0** — and the diagnosis was
unambiguous: `rank(augmented) = 3` but `rank(projected) = 2`, with
`cond(P'P) = 1.7e16`. `endhat` is by construction a linear combination of the
instrument set, so instrumenting it leaves its coefficient unidentified.

The cause is in the ado: `RobReg` runs

```stata
ivregress 2sls `dep' `indep' ..., `vceopt' small
```

with `indep = exog test x2hat` and **no `(endog = instr)` block**. Without that
block there is nothing to instrument, so `ivregress 2sls` reduces to ordinary
least squares. Treated as Regress the statistic is **F = 70.636, p = 4.6e-11**,
matching a hand-built Wald form to 1e-10.

**This unlocks the clustered case.** `ado:1128-1145` reports *only* `regF` after
`vce(cluster)`, which is why round 32 refused it; it now works, with
`df_denom = G-1 = 49`.

**One documented asymmetry:** Stata reports `regF` *and* `robwool` under a robust
VCE, while `estat_endogenous()` returns a single object. It returns the score
test; `regF` remains reachable through `endog_regF_test`. A test confirms they are
different numbers, so the choice is not cosmetic.

**Tests: 1847 → 1851 passing.**

### Added — the endogeneity score tests (`robwool` / `acwool`)

Round 12 made `estat endogenous` raise under a robust VCE. It now reports the
Wooldridge endogeneity score test, transcribed from
`ivregress_estat.ado:1187-1263`:

```
uhat     = Regress residual of y on (exog + endog)
endhat_i = fitted from regressing endog_i on (exog + addlinst)
rhat_i   = residual of endhat_i on (exog + endog), times uhat
robwool  = N - rss of (ones on rhat)
acwool   = the same after prewhitening rhat with its own lags
```

The VCE picks the test (`ivregress_estat.ado:1128-1145`): unadjusted → Durbin-Wu,
robust → `robwool`, HAC → `acwool`, cluster → **only `regF`**. A clustered VCE is
therefore still refused, but now for a precise reason — `regF` needs the
augmented regression and is not implemented — instead of a generic refusal.

**Two structural checks carry the weight.** The robust score must differ from
Durbin-Wu (59.9913 vs **53.1399**), otherwise the routing would be cosmetic; and
the HAC score must differ from the un-prewhitened one (**39.7984** vs 53.1399),
otherwise the prewhitening branch is dead code — the same failure mode round 28
had to fix in the overidentification test. Both are asserted, with the values
matching an independent step-by-step transcription to 1e-10.

`lags()` is HAC-only and defaults to 1, per `ivregress_estat.ado:1055-1063`.

**Tests: 1832 → 1847 passing.**

### Fixed — LIML/GMM raised a bare `KeyError` for HAC

Round 30 added `HAC` to the IV covariance types, but only 2SLS has a code path for
it. `IVLIML` and `IVGMM` reached `_LM_COV_TYPES[canonical]` and raised
`KeyError: 'HAC'` — a dict lookup failure shown to the user instead of a diagnosis.

They now raise `UnsupportedError` explaining that the HAC sandwich is built
against the 2SLS bread `Xhat'Xhat`, while LIML/GMM take theirs from the k-class
form via linearmodels. A test asserts neither ever raises a bare `KeyError`.

### Documented — `estat summarize`'s aweight standard deviation is not scale-invariant

Round 17 recorded "no evidence that the aweight sd matches Stata" and left it
there. Investigating it produced a sharper statement.

**The formula is right**: `s2_a = sum(w (x-mean)^2)/(sum(w)-1)`, and aweight and
fweight share that denominator.

**But the implementation has a real limitation**: scaling every weight by a
constant leaves the mean unchanged (correct) and *changes the standard
deviation* — 1.7851545623 at `w` versus 1.7577445527 at `7w` — whereas analytic
weights are meant to be scale-invariant. The cause is that `sum(w)-1` moves with
the scale; renormalising `sum(w)` to `N` would fix the denominator at `N-1`.

**The implementation was deliberately not changed.** Which normalisation Stata
applies to the descriptive table is still unverified, and swapping one unverified
number for another is not progress. Instead the behaviour is documented in the
docstring, one test pins the non-invariance so nobody assumes it by accident, and
another confirms the fweight path really does equal the expanded-data `ddof=1`
standard deviation (which *is* checkable).

Knowing a defect exists without pretending it is fixed is the more useful
outcome here.

**Tests: 1827 → 1832 passing.**

### Added — HAC wired into `IV2SLS`

Round 29 built the Newey-West covariance and left it unconnected to the IV
estimators. It is now connected.

2SLS is a k-class estimator with `kappa == 1`, so its bread is `Xhat'Xhat` and
`compute_cov` already expresses the whole sandwich — wiring HAC in only required
forwarding the bandwidth, not re-deriving the algebra. `estat_overidentification` now reaches
its prewhitening branch end to end, which reverses the round-28 note that the
branch was unreachable; that test now asserts the opposite.

**A ratio of exactly 0.995.** The first check compared the covariance against a
hand-built sandwich and found a clean `398/400` factor. It looked like a kernel
error; it was a missing `N/(N-K)`. `newey_west.sthlp:113-114` says `lag(0)` reproduces
`vce(robust)`, and Stata's `vce(robust)` carries that factor **unconditionally**,
but the IV path only rebuilt the small-sample settings when `ssc.adj` was off.
HAC now gets its own branch that always enables the factor; the hand-built
comparison then agrees to 0.0.

`ssc(adj=False)` does **not** disable the factor for HAC — `newey_west` has no such
option, so neither does westata. My first test asserted that it did and failed;
the tests now verify the factor by dividing it out of a raw `cov_hac` sandwich
instead.

**Direction is data-dependent — for the third time this session.** I asserted
"HAC inflates the variance" and it failed again: in this sample the lag-1 score
autocovariance for the regressor is −53.5, so the HAC variance *shrinks*
(0.00716 → 0.00525). The test now checks the mechanism (the sign of the score
autocovariance) rather than a direction.

**Tests: 1815 → 1827 passing.**

### Added — Newey-West HAC covariance (`westata.vce.hac`)

Round 28 confirmed that `SUPPORTED_COV_TYPES` had no HAC entry, which is why the
Wooldridge score's prewhitening branch was unreachable. The covariance itself is
now implemented, transcribed from `newey_west.ado:133-183`:

```
g_t     = x_t * e_t
cross_j = sum_t g_t g_{t-j}'
meat    = cross_0 + sum_{j>=1} w_j (cross_j + cross_j'),   w_j = 1 - j/(1+lag)
V       = bread * meat * bread * N/(N-K)
```

Matches a step-by-step transcription of the ado across lags 0–4 with zero error.

**One comparison had to be chosen carefully.** `newey_west.sthlp:113-114` says
`lag(0)` reproduces `vce(robust)`. Stata's `vce(robust)` carries the `N/(N-K)`
factor, so the match is against **HC1**, not HC0. The first check compared
against HC0, saw a ratio of exactly `N/(N-K) = 1.0204`, and looked like a kernel
bug — it was a scaling convention. Against HC1 the agreement is 3.5e-18.

**Direction is tested both ways.** I first asserted "larger lag → larger
variance" and it failed, because a HAC variance only grows when the score
autocovariances are positive. The tests now construct both cases: positively
autocorrelated scores (variance grows with the lag) and negatively
autocorrelated scores (it shrinks). A one-directional test would pass even with
the kernel weight's sign inverted.

**`IV2SLS` still rejects HAC**, now with a precise reason: the IV covariance
comes from linearmodels, which has no Newey-West option here, and westata will
not relabel an HC0 number as HAC. Wiring it in means rewriting the IV VCE path.
The round-28 note that the prewhitening branch is unreachable therefore still
stands.

**Tests: 1796 → 1815 passing.**

### Fixed — the HAC prewhitening step of the Wooldridge score test

Round 27 added the HAC prewhitening branch and never tested it. Doing so found
that it handled the sample wrongly.

`ivregress_estat.ado:255-259` fits `mvreg khat = L(1/lags).khat, nocons`, which
**drops the first `lags` rows** — they have no lagged values. The step-3
regression therefore runs on `N - lags` observations. The round-27 code instead
padded those rows with zeros and kept all N. That is structurally wrong: a zero
row is not a zero residual, it is a row where no regression happened.

**The bug is invisible at one overidentifying restriction.** At `Q = 1` the step-3
fit is `(sum x)^2 / sum x^2`, and zero rows cancel from numerator and denominator
alike — the two routes agree bit for bit (measured 3.2848405774 both ways). At
`Q >= 2` they diverge (4.0% at Q=2, 6.9% at Q=5). Since `Q = 1` is the common
case, the first comparison I ran showed agreement and nearly settled on "padding
is harmless". `test_padding_is_neutral_only_at_one_restriction` now pins both
sides of that boundary.

**The branch is also unreachable end to end.** `vce/dispatch.py`'s
`SUPPORTED_COV_TYPES` has no HAC entry, so no IV result can carry a HAC VCE and
`estat_overidentification` never prewhitens through the public API. The branch is kept because
it is part of the ado, and its arithmetic is tested at the function level — but
**no comparison against Stata's HAC output has been performed**, and a test
asserts that no HAC VCE can be fitted so nobody reads it as verified.

`lags` gained its ado semantics: HAC defaults to 1 (`ado:87-95`), and supplying
`lags` without a HAC VCE raises (`ado:80-83`).

**Tests: 1787 → 1796 passing.**

### Added — `estat overid`'s Wooldridge score test (robust/HAC VCE)

Round 12 made `estat overid` **raise** under a robust VCE, because the score test
was not implemented. It is now reported instead, transcribed from
`ivregress_estat.ado:184-261`:

```
endoghat_i = fitted from regressing each endogenous regressor on ALL instruments
khat_j     = residual of (excluded instrument j on endoghat + included exog)
             times the IV residual
score      = N - rss of (ones on khat, NO constant)
```

HAC with `lags > 0` prewhitens `khat` first; every other case uses step 3
directly.

**The decisive check is that the two routes must disagree under
heteroskedasticity.** The ado says so itself (line 181-182): with homoskedastic
errors the score test *is* Sargan's, otherwise it is not. Measured:

| data | Sargan | score | difference |
|---|---|---|---|
| homoskedastic | 0.0006254 | 0.0006162 | 9e-6 |
| heteroskedastic | 0.1411847 | 0.0784173 | 6.3e-2 |

If both routes always agreed, the robust branch would not be weighting anything —
and a homoskedastic-only test would never reveal it. Both datasets also match an
independent step-by-step transcription to 1e-10.

`vce(cluster)` is still refused: `ivregress_estat.ado:290-296` does not offer an
overidentification test there.

**Tests: 1774 → 1787 passing.**

### Added — `estat hettest, mtest()` multiple-testing adjustment

```python
result.estat_heteroskedasticity_test(mtest="holm")        # also: bonferroni, sidak, noadjust
result.estat_heteroskedasticity_test(mtest="holm").to_matrix()   # r(mtest), nvar x 4
```

Transcribed from `hettest.ado:160-190` and `_mtest.ado:189-296`. With `mtest()`
the command runs **one auxiliary regression per regressor** — the statistic is
that single variable's `e(mss)/2`, not the full model's — and then adjusts the
family:

```
bonferroni: adjp[i] = min(1, m * p[i])
sidak:      adjp[i] = 1 - (1 - p[i])^m
holm:       step-down with multipliers m, m-1, ..., 1 in ascending p order,
            floored at the PREVIOUS ADJUSTED value
```

**The Holm floor is the step that hides.** With `p = [0.01, 0.013, 0.02]` and
`m = 3`, a naive step-down gives `[0.03, 0.026, 0.02]` — a *decreasing* sequence,
which is not a valid adjusted family. `_mtest_holm` floors each value at the
previous adjusted one, giving `[0.03, 0.03, 0.03]`. On well-separated p-values
the two agree, so a test using only ordinary data would never expose it; one
test constructs the binding case deliberately.

Everything else was checked numerically: bonferroni and sidak against their
formulas, the per-variable statistics against a hand `e(mss)/2`, the p-values
against `chi2.sf`, order preservation, and the `r(mtest)` matrix shape (nvar x 3,
gaining a column when adjusted).

`iid` and `fstat` are refused together with `mtest()`, as
`hettest.ado:49-61` requires.

**Tests: 1755 → 1774 passing.**

### Added — `nbreg`'s comparison block, and a fix for negative chi-squares

`e(ll_c)`, `e(chi2_c)` and `e(rank0)` complete `nbreg`'s fixture coverage at
**23/23**. Round 18 deferred them saying they needed "an extra constant-only
fit" — the third deferred reason in a row that turned out to be wrong.

`nbreg.ado:215-228` shows the comparison model is not constant-only at all: it
fits `poisson y xvars` and stores that log-likelihood as `llp`, which
`nbreg.ado:377` assigns to `e(ll_c)`. Poisson is the `alpha = 0` special case, so
`chi2_c` tests whether the dispersion is needed. The fixture's arithmetic
confirms it — `2*(ll - ll_c)` equals its `e(chi2_c)` to 1e-12.

**A pre-existing bug surfaced during the check.** On the `auto` data
`e(ll) = -302.36` is *below* `e(ll_0) = -231.07`, so the raw LR statistic is
**-142.59** — an impossible chi-square, printed as-is. Stata clamps this
(`nbreg.ado:378-384` reports 0 when `e(ll) < e(ll_c)`), and `_model_test` now
does too. A negative LR statistic cannot mean anything except that the numerical
optimum is not the maximum, so passing it through was strictly wrong.

**Root cause checked rather than assumed.** On data simulated *from* an NB2
(alpha 0.4, n=800) westata recovers alpha = 0.4552, beats Poisson, and satisfies
every invariant — so the `auto` case is statsmodels' NB2 landing in a local
optimum on 74 observations, not a defect here. That is recorded in the docstring
so the next reader does not chase it.

**Tests: 1744 → 1755 passing.**

### Added — `logit`/`probit`'s `N_cds` / `N_cdf`, and full fixture coverage

Round 18 listed these as "stratification counts whose semantics need defining
first". The semantics are in the help file (`logit.sthlp:243-244`):

```
e(N_cds)   number of completely determined successes
e(N_cdf)   number of completely determined failures
```

with `frac_154.ado:679` using `e(N) == e(N_cds) + e(N_cdf)` to detect perfect
prediction. So: a covariate pattern whose outcomes are all successes contributes
to `N_cds`, all failures to `N_cdf`, and a pattern containing variation to
neither.

**Both fixtures report 0.0 — which a hardcoded zero would also match.** The
verification therefore uses three datasets with deliberately different shapes:

| data | patterns | `N_cds` | `N_cdf` | sum / N |
|---|---|---|---|---|
| auto (`dom ~ weight + mpg`) | 74 = rows | 22 | 52 | 74/74 (trivial) |
| mixed rare/common x | 7 | **37** | 0 | **37/400** |
| perfectly predicted | 2 | 25 | 25 | 50/50 |

The second row is the decisive one: 37 is neither 0 nor N, so the counts are
genuinely computed rather than defaulted. The first row sums to N only because
every `(weight, mpg)` pair in `auto` occurs once, making every pattern a
singleton — it proves nothing on its own, which is why it is not the only case
tested.

All three match an independent dict-based grouping. `logit` and `probit` now
both reach **20/20** on their fixtures.

**Tests: 1736 → 1744 passing.**

### Added — `reghdfe`'s within-decomposition block

`tss_within`, `r2_within` and `r2_a_within` were left blank in round 1 on the
grounds that they needed an FE-demeaned response. They need one extra backend
fit, not a structural change.

`tss_within` is the sum of squares of `y` after removing **only** the fixed
effects — equivalently the residual sum of squares of `y ~ 1 | absorb`. The
fixture proves it with its own arithmetic:

```
1 - 131.2293504838976/418.6969854497428 = 0.6865767964798271
```

which is exactly `reghdfe_firm.json`'s `e(r2_within)`.

Three totals look interchangeable and are not: `tss` is the *centred* total
(gives `r2`), `tss_within` is y with only the fixed effects removed (gives
`r2_within`), and `rss` is the residual sum of squares of the demeaned
*regression*. Substituting `tss` for `tss_within` yields the ordinary R-squared —
a perfectly plausible number that is simply the wrong key.

Multi-way absorption is handled by refitting `feols("y ~ 1 | <absorb>")` rather
than one groupby demeaning pass, which is only exact for a single effect.

Also added `sumweights`, `converged`, `ic` and `report_constant`; coverage goes
17/29 → 21/29.

**Eight keys remain deliberately absent:** `N_hdfe`, `N_hdfe_extended`,
`N_full`, `df_a_initial`, `df_a_nested`, `df_a_redundant`, `drop_singletons` and
`num_singletons` count singleton drops and nested-absorption steps *inside
reghdfe's iterative solver*. westata forms the projection in closed form, so
those counters could only be invented. A test asserts they are absent.

**Tests: 1724 → 1736 passing.**

### Added — `areg`'s `F_absorb` / `p_absorb` / `r2_c`, closing a deferred gap

Round 18 recorded these three as unimplementable on the grounds that they "need
the pooled Regress R-squared, which PyFixest cannot supply". That was wrong twice
over: round 13 had already implemented the identical computation for `xtreg, fe`
(where it is called `F_f`/`p_f`), and the fixtures prove it is the same quantity —

| fixture | statistic | `r2_c` |
|---|---|---|
| `areg.json` | 28.085188842551904 | 0.6955194140102255 |
| `xtreg_fe.json` | **28.085188842551904** | **0.6955194140102255** |

bit for bit. `areg` is now 22/22 on its fixture.

**A value that looked right and was not.** The first implementation used
PyFixest's `model._X` as the design and produced `r2_c = 0.9187`. The actual
pooled Regress R-squared is **0.7174**: `_X` has the fixed effects already projected
out, so regressing on it yields the *within* R-squared. 0.9187 sits temptingly
close to `e(r2) = 0.9497`, which is what made it convincing. Recomputing from the
original estimation frame gives 0.7173575810880002 against an independent
0.7173575810880001.

The test that asserted these three keys were *absent* has been replaced by one
asserting their presence and formula — which is exactly what that earlier test was
for: it fails when the gap closes, and forces the documentation to follow.

**Tests: 1722 → 1725 passing.**

### Added — `r()` mappings for the test-type results

`dfuller`/`pperron`/`kpss`/`xtunitroot` are **r-class** commands in Stata: they
are tests, not estimations, so their output lives in `r()` rather than `e()`.
The result objects carried the numbers but had no `r` mapping.

`UnitRootResult.r` follows `dfuller.ado:134-166` / `pperron.ado:136-155`:

| key | adf | pp | kpss |
|---|---|---|---|
| `Zt` | yes | yes | — |
| `stat` | — | — | yes |
| `p` / `pval` | `p` | both | — |
| `N`, `lags` | yes | yes | yes |
| `cv_1`/`cv_5`/`cv_10` | yes | yes | yes |

`kpss` has no p-value because its null is *stationarity* — the opposite of the
others — and Stata stores only `r(stat)`. `pperron` spells it `r(pval)`; both
spellings are provided since ported code may use either.

`PanelUnitRootResult.r` follows `xtunitroot.sthlp:755-870`, and the two tests do
not share a statistic key: `ips` uses `r(Zt)`/`r(p)`, `llc` uses
`r(tds)`/`r(p_tds)`. A shared key would make a combined table ambiguous, so a test
asserts they are mutually exclusive.

**An API trap this round exposed:** `PanelUnitroot`'s `test=` is a *constructor*
argument, not a `fit()` one. Writing `fit(method="llc")` is silently accepted by
`**kwargs` and returns the **ips** result, because that is the default. Only
asserting on `r["test"]` catches it, which the tests now do.

**Tests: 1712 → 1722 passing.**

### Added — the `teffects` header block and `.e`

`TreatmentEffectResult` is a frozen dataclass rather than a `StataResults`, so it
had neither an `e` mapping nor the four header lines Stata prints above the table
(`p11_outputs.txt:8-11`):

```
Treatment-effects estimation    Number of obs     =      1,200
Estimator      : regression adjustment
Outcome model  : linear
Treatment model: none
```

The labels are per estimator:

| | `estimator` | `outcome_model` | `treatment_model` |
|---|---|---|---|
| `ra` | regression adjustment | linear | **none** |
| `ipw` | inverse probability weighting | **none** | logit |
| `aipw` | augmented inverse probability weighting | linear | logit |
| `nnmatch` | nearest-neighbor matching | **none** | logit |

`ra` and `ipw` are complementary: one models the outcome but not treatment, the
other the reverse. Both "none"s are Stata's own wording, not placeholders.

`.e` keys the headline effect by its estimand (`ate`/`se_ate`/`z_ate`/`p_ate`, or
`atet`/...), so a mixed report cannot confuse the two, and carries both
potential-outcome means with their standard errors.

Because the dataclass is frozen the header is attached with
`dataclasses.replace` via `with_header` rather than threaded through four
constructors. `nobs` comes from the influence function's row count where one
exists; `nnmatch` reports a precomputed standard error instead, so it supplies
the sample size explicitly.

**Tests: 1702 → 1712 passing.**

### Added — `var`'s `e()` block (36/36 of the fixture)

`VARResults` is a wrapper rather than a `StataResults`, so it had **no `.e` at
all** — every one of the 36 scalars in `var.json` raised `AttributeError`.
All 36 are now present.

**Two numbers I had backwards.**

AIC/BIC are **divided by N**, not multiplied out:

```
fixture: N=399, ll=-1144.5503147111253, k=6
(-2ll+2k)/N = 5.76716949729887   == the fixture's e(aic)
-2ll+2k     = 2301.10062942225   (399x larger)
```

More importantly, **statsmodels' `.aic` is not Stata's**. statsmodels computes
`log|Sigma| + 2k/N`, dropping the `(1 + log 2pi)*neqs` constant, so on the same
fit it reports 0.003442 where Stata reports 5.679196 — two plausible-looking
numbers separated by a constant. The implementation therefore rebuilds the
criteria from Stata's own log-likelihood:

```
e(ll)   = -N/2 * (neqs*(1+log 2pi) + log|Sigma_ml|)   # matches the fixture to 1e-13
e(aic)  = (-2ll + 2k)/N
e(sbic) = (-2ll + k ln N)/N
e(hqic) = (-2ll + 2k ln ln N)/N
e(fpe)  = |Sigma| ((N+k)/N)^neqs
```

One naming trap: `df_m1`/`df_m2` carry **no** extra underscore (the prefix already
ends in `_m`), while every other per-equation key uses `_1`/`_2`. Writing
`df_m_1` left exactly two keys missing, which the coverage audit caught at once.

**Tests: 1690 → 1702 passing.**

### Added — the shared ML parameter-count block, and `areg` extras

Every ML estimator was missing the same five `e()` keys, which Stata records
universally: `consonly`, `k_autoCns`, `k_eq_model`, `noconstant`, `rc`.

Coverage against the captured fixtures:

| estimator | before | after |
|---|---|---|
| `poisson` | 12/18 | **18/18** |
| `ologit` | 15/22 | **22/22** |
| `oprobit` | 15/22 | **22/22** |
| `logit` / `probit` | 12/20 | 18/20 |
| `nbreg` | 13/23 | 20/23 |
| `areg`/`reghdfe` | 13/22 | 19/22 |

Also added `e(alpha)` and `k_aux` for `nbreg`, `N_cd`/`version` for the ordered
models, and `ar2`, `k_absorb`, `df_a`, `sum_w`, `rc`, `p` for `areg`.

Three keys are deliberately **not** implemented, with the reason verified rather
than guessed: `F_absorb`/`p_absorb`/`r2_c` need the pooled-Regress R-squared, which
PyFixest cannot supply because it does not return the absorbed effects; the
logit `N_cdf`/`N_cds` counts need a definition before a value; and `nbreg`'s
`ll_c`/`chi2_c`/`rank0` need an extra constant-only fit. A test asserts the first
three are absent so a future reader does not treat the gap as an oversight.

One self-inflicted bug caught by the audit: I inserted `return scalars` *above*
the new `k_aux` block, making it dead code. The coverage table showed `k_aux`
still missing — which is why re-running the audit after each change matters more
than reading the diff.

**Tests: 1679 → 1690 passing.**

### Added — `estat summarize` (estimation-sample summary)

```python
result.estat_summarize()                     # response + regressors
result.estat_summarize(variables=["weight"])  # explicit selection
result.estat_summarize(weights=w, weight_type="fweight")
result.estat_summarize(cluster=groups, cluster_name="firm")
```

Columns per `estat_summ.ado:706-710`: `Variable | Obs Mean Std. dev. Min Max`,
with the response first (Stata starts from `e(depvar)`).

**Weight rules from `estat_summ.ado:222-233`:** only `fweight` changes `Obs`
("a, i, and p weights do not change N"); `pweight` is treated as `aweight`.

**A wrong assertion of mine, corrected.** I first asserted that a constant
weight leaves the standard deviation unchanged. It does not. The correct
relationship is

```
Var_weighted / Var_unweighted = c(N-1)/(cN-1)     for a constant weight c
```

which holds to 1e-16 here (0.9909502262443438 vs 0.9909502262443439). So the
replication variance `sum(w(x-mean)^2)/(sum(w)-1)` is right and the assertion was
wrong. The test now asserts the identity rather than an equality that does not
exist.

**No evidence level is claimed for `aweight`/`pweight` standard deviations.** The
weighted convention for *descriptives* was not part of the 386-point sweep
against live Stata, so the code documents its formula and the docstring says to
compare in Stata before quoting one — rather than implying it has been checked.

**Tests: 1665 → 1679 passing.**

### Added — `estat imtest` (Cameron & Trivedi IM-test)

```python
result.estat_information_matrix_test()             # the three-component decomposition
result.estat_information_matrix_test(white=True)   # also White's original test
```

Transcribed from `imtest.ado` v2.1.5:

```
s2     = e(rss)/e(N)                    # ML residual variance
rhs2   = centred x_i*x_j, j <= i
white  : N * R2 of (res^2 ~ rhs + rhs2)
hetero : N*(1 - rss/uss), y = res^2 - s2,           y ~ rhs + rhs2
skew   : N*(1 - rss/uss), y = res^3 - 3*s2*res,     y ~ rhs
kurt   : N*(1 - rss/uss), y = res^4 - 6*s2*res^2 + 3*s2^2,  y ~ const
```

Three details the transcription had to respect: `s2` is the **ML** residual
variance, the statistic uses the **uncentred** sum of squares (`1 - rss/uss`),
and the cross-product terms entering `rhs2` are centred first.

The tests also assert a structural identity that does not depend on my reading of
the ado: **White's statistic must equal the heteroskedasticity component** — the
same test written two ways. Measured difference 7.1e-15. If either auxiliary
regression were mis-specified (a missing cross term, a stray constant) the two
would separate immediately.

Behaviour was checked in both directions: variance proportional to `x` gives
p = 1.1e-20, homoskedastic noise gives p = 0.8794.

Refuses non-`regress` models and weighted/clustered fits, as `imtest.ado:13-24`
does.

**Tests: 1652 → 1665 passing.**

### Added — `estat classification` (binary-outcome classification table)

```python
result.estat_classification()             # cutoff 0.5
result.estat_classification(cutoff=0.3)   # Stata's cutoff()
result.estat_classification().to_frame()  # the 2x2 table
```

Transcribed from `lstat.ado` v3.2.0, which `logit_estat` forwards
`classification` to: a 2x2 table of observed against predicted at the cutoff,
plus Stata's nine percentages (`r(P_corr)`, `r(P_p1)`, `r(P_n0)`, `r(P_p0)`,
`r(P_n1)`, `r(P_1p)`, `r(P_0n)`, `r(P_0p)`, `r(P_1n)`).

Two details that are easy to get wrong: `P_p0` (false positive given true ~D) and
`P_0p` (false positive given classified +) have **different denominators** —
`b+d` versus `a+b` — despite near-identical names; and the positive class is
"`y != 0`", not "`y == 1`".

Besides comparing against a hand transcription, the tests assert four
complementary identities that must hold on any data:

```
sensitivity           + false - rate given D  == 100
specificity           + false + rate given ~D == 100
pos. predictive value + false + given +       == 100
neg. predictive value + false - given -       == 100
```

Those cover all eight rates. A reversed numerator or denominator breaks a pair
immediately, and the check does not depend on my reading of the ado — which is
what makes it worth more than a second transcription.

`cutoff=0` classifying everything positive (sensitivity 100, specificity 0)
additionally pins the direction of the `>=` comparison.

**Tests: 1640 → 1652 passing.**

### Added — the remaining four `predict` influence diagnostics

`regress` now offers all fifteen prediction types. New:

```python
result.predict(kind="stdr")      # standard error of the residual
result.predict(kind="dfits")     # DFITS
result.predict(kind="welsch")    # Welsch distance
result.predict(kind="covratio")  # COVRATIO
```

Formulas from `regres_p.ado:158-191`:

```
dfits    = rstudent * sqrt(h/(1-h))
welsch   = dfits * sqrt((N-1)/(1-h))
covratio = (((N - df_m - t^2 - 1)/(N - df_m - 2))^(df_m+1)) / (1-h)
stdr     = rmse * sqrt(1-h)
```

All four match a hand transcription to between 4e-15 and 1e-13.

**`welsch` is verified two ways on purpose.** Its direct formula reuses the
`rstudent` and `hat` intermediates that `dfits` also uses, so an error in either
would cancel in a direct comparison. A second test checks the ratio
`welsch/dfits == sqrt((N-1)/(1-h))`, which does not pass through `rstudent` and
therefore catches mistakes in it.

COVRATIO is also sanity-checked for magnitude: it is a ratio of covariance
determinants and must centre on 1 (measured mean 1.045, range [0.510, 1.157]).

**Tests: 1631 → 1641 passing.**

### Added — full `xtreg` `e()` coverage

The three `xtreg` estimators now store **every** scalar their Stata fixtures
contain:

| estimator | coverage |
|---|---|
| `xtreg, fe` | 37 / 37 |
| `xtreg, re` | 20 / 20 |
| `xtreg, be` | 23 / 23 |

New this round: `theta`, `chi2`, `chi2type` and `p` for `re`; `k_absorb`, `df_a`,
`r2_c`, `F_f` and `p_f` for `fe`; `ll_0` for `fe`/`be`; and `sum_w`, `rc`, `p`
for all.

**A conclusion I had written down backwards.** The earlier comment said
`e(F_f)`/`e(p_f)` were unimplementable because they "need the entity effects,
which linearmodels does not return". Reading `xtreg_fe.ado:505-524` shows all
three absorbed-block quantities come from one plain Regress:

```stata
ereturn scalar r2_c = e(r2)                                  // pooled Regress R2
ereturn scalar F_f = ((`r2'-`r2c')/e(df_a))/((1-`r2')/e(df_r))
```

so `F_f` compares the within R-squared against the pooled R-squared and needs no
entity effects at all. The "structural limitation" was a guess dressed as a
constraint — the same failure mode as recording a fixable `ddof` error as an
irreducible convention.

`theta` is verified against `xtreg_re.ado:265-266` *and* numerically against the
fixture (0.8106881439929379 digit for digit).

**Tests: 1615 → 1631 passing**, including one that asserts full fixture coverage
for all three estimators so a future regression that drops a key fails loudly.

### Added — `estat endogenous` (Durbin-Wu endogeneity test)

```python
result.estat_endogenous()      # Durbin chi-square and Wu-Hausman F
result.estat_endogenous().to_dict()
```

Formulas from `ivregress_estat.ado`'s `Endog2sls`:

```
uc    = 2SLS residuals (consistent model)
ue    = Regress residuals on exog + endog (efficient model)
USSR  = sum(ue^2)
uePue = mss of (ue ~ exog + endog + addlinst, noconstant)
ucPuc = mss of (uc ~ exog + addlinst, noconstant)
Durbin = (uePue - ucPuc) / (USSR/N)
Wu     = ((uePue-ucPuc)/df) / ((USSR-(uePue-ucPuc))/dfFdenom)
```

Three details the transcription had to respect: `nocons` is explicit (exog
already carries the constant), `USSR` is the *efficient* model's residual sum of
squares, and `dfFdenom = N - k - df` with `k` counting the structural
coefficients including the constant.

Verified two ways: Durbin 0.8296078797 and Wu F(1,70) 0.7936618884 against a
hand transcription (1e-10), and by behaviour — a regressor correlated with the
structural error gives p = 1.3e-147, while an exogenous one gives p = 0.5636.

Under a robust or clustered VCE Stata switches to a *regression-based* variant
that is a different statistic; that path is refused rather than reported under
the Durbin-Wu name.

**Tests: 1604 → 1615 passing.**

### Added — `estat overid` (overidentification restrictions)

```python
result.estat_overidentification()          # Sargan + Basmann (2SLS/LIML), or Hansen's J (GMM)
result.estat_overidentification().to_dict()
```

Formulas from `ivregress_estat.ado`'s `OverID2sls`:

```
sargan  = N*(1 - rss_aux/rss_main)      aux: residuals ~ ALL instruments
basmann = sargan*(N-k)/(N - sargan)
GMM     -> Hansen's J = e(J)
```

**The auxiliary design decides the number.** `allinst = e(insts)` means included
exogenous regressors **plus** excluded instruments, not the excluded instruments
alone. The first implementation used the latter and produced Sargan = 0.1783
where the correct construction gives 0.4353 — both plausible-looking chi-square
values, a factor of 2.4 apart. It was caught by trying all three candidate
designs against a hand computation.

The ado's `N*(1 - rss_aux/rss_main)` looks unlike the textbook `N*R2`, but the
two coincide here because `rss_main` is the residual series' centred total sum of
squares; a test asserts the identity explicitly.

GMM reports **Hansen's J** (which the estimator already stores as `e(J)`), not
Sargan: Sargan assumes homoskedasticity whereas J does not, so substituting one
for the other would be a different test under the same name.

Exactly identified models raise, and so does a robust/clustered VCE — in the
latter case `OverID2sls` leaves both statistics missing.

**Tests: 1590 → 1604 passing.**

### Added — `estat firststage` (IV first-stage diagnostics)

```python
result.estat_first_stage()              # one row per endogenous regressor
result.estat_first_stage().to_frame()   # DataFrame with Stata's columns
```

Columns follow `ivregress_estat.ado`'s `FirstStage` program: the endogenous
regressor's R-squared on all exogenous variables, its adjusted R-squared, the
partial R-squared (residualised endogenous on residualised excluded
instruments), and the joint F of the excluded instruments.

With more than one endogenous regressor it also reports **Shea's partial
R-squared**, which nets out the other endogenous regressors before measuring
instrument strength.

**Writing that test properly took a second attempt.** The first fixture used
independent endogenous regressors, where Shea and the plain partial R-squared
agree to 1e-4 — so the assertion was vacuous. With `corr(x1,x2) = 0.56` the two
diverge by 0.20 (partial 0.409 vs Shea 0.583), which is the effect Shea exists to
measure. The test now first asserts the fixture's endogenous regressors *are*
correlated, then asserts the difference.

`IV2SLS` also had to start retaining its design split (`iv_structure`: included
exogenous, endogenous, excluded instruments, each with names) because only the
combined regressor matrix reached the result.

**Tests: 1576 → 1590 passing.**

### Added — `estat ic` (AIC, BIC, AICc, CAIC)

```python
result.estat_ic()              # the four criteria, Stata layout
result.estat_ic(df=2, n=100)   # Stata's df(#) / n(#) overrides
result.estat_ic().to_frame()   # DataFrame with Stata's column names
```

Formulas transcribed from `estimates.ado:985-1002`:

```
AIC  = -2*ll + 2*df
BIC  = -2*ll + log(N)*df
AICc = -2*ll + 2*df*(N/(N-df-1))       # equals AIC + 2df(df+1)/(N-df-1)
CAIC = -2*ll + df*(log(N)+1)
```

`df` defaults to `rank(V)`, the rank of the coefficient covariance matrix
(`estimates.ado:977-978`), with precedence `df(#)` > `e(df_ic)` > `rank(V)`.

**The round also cleared up an inconsistency in the existing code.** `e(aic)`,
which `linear.py` stored as an addition, is *not* the same number as `estat ic`'s
AIC — and should not be:

| | formula | value on the auto data |
|---|---|---|
| `e(aic)` | `N log(rss/N) + 2k` | 184.6506 |
| `estat ic` AIC | `-2 e(ll) + 2 df` | 394.6535 |

The gap is exactly `N(1 + log 2pi)` = 210.00, the constant the first form drops
from `e(ll)`. `estimates.ado:953-954` reads only `e(ll)`/`e(ll_0)`/`e(N)` and
never `e(aic)`, and Stata's `regress` fixtures contain no `aic`/`bic` key at all.
The comment in `linear.py` claiming otherwise was corrected, and a test records
the difference rather than asserting equality.

**Tests: 1560 → 1576 passing.**

### Added — `predict` influence diagnostics

`regress` now offers Stata's six influence diagnostics in addition to the
prediction types it already had:

```python
result.predict(kind="hat")        # diagonal of the projection matrix
result.predict(kind="leverage")   # alias of hat
result.predict(kind="rstandard")  # internally studentised residual
result.predict(kind="rstudent")   # externally studentised (jackknifed) residual
result.predict(kind="cooksd")     # Cook's D
result.predict(kind="dfbeta")     # (n, k) scaled coefficient changes
```

Each was checked against an explicit **leave-one-out refit** rather than against
another closed form, so the tests cannot pass by sharing a misconception with the
implementation:

| quantity | agreement with the refit |
|---|---|
| `hat` | 1.6e-14 (Sherman-Morrison) |
| `rstandard` | exact |
| `rstudent` | 9.6e-16 |
| `cooksd` | 2.8e-8 |
| `dfbeta` | 7.0e-13 |

**`rstudent` is the sixth "plausible but wrong" formula in this series.** The
obvious form — `e_j / (s_(j) sqrt(1-h_j))`, i.e. `rstandard` with the leave-out
variance — is wrong: it keeps the `sqrt(1-h_j)` scaling but drops the
`1/(1-h_j)` inflation of the leave-one-out residual, and is off by 9% on the auto
data. The correct form is `e_j^(j) = e_j/(1-h_j)` divided by `s_(j)`. A test
asserts the two forms disagree, because a 9% error passes any magnitude check.

These diagnostics are refused under a robust or clustered VCE, matching
`regress_postestimation.sthlp:152-153`.

**Tests: 1548 → 1560 passing.**

### Added — `estat ovtest` (Ramsey RESET test)

```python
result.estat_omitted_variables_test()          # powers of the fitted values (Stata's default)
result.estat_omitted_variables_test(rhs=True)  # powers of the right-hand-side variables
```

Transcribed from `ovtest.ado` v2.7.0: the response is regressed on the original
regressors plus the 2nd, 3rd and 4th powers of the **rescaled** fitted values, and
the three added terms are tested jointly.

**The `[0,1]` rescaling is load-bearing.** On the auto data the rescaled
statistic is 1.8374159; without the rescale it is 16672.55 — a factor of 9000,
and both look like ordinary numbers. The unrescaled version rejects at any
sensible level and would report "model misspecified" for a model that is fine.
A test asserts the two computations disagree, so dropping the rescale fails
loudly rather than quietly returning the wrong verdict.

`, rhs` follows the ado's other branch: each continuous regressor is rescaled and
contributes `x^2, x^3, x^4`, while indicator variables contribute only
themselves; when no continuous regressor remains the command raises with Stata's
"powers of all explanatory variables collinear" wording.

**Tests: 1537 → 1548 passing.**

### Added — `estat hettest` (Breusch-Pagan / Cook-Weisberg)

```python
result.estat_heteroskedasticity_test()                 # normal (default): chi2 = e(mss)/2
result.estat_heteroskedasticity_test(method="iid")     # chi2 = e(N)*e(r2)
result.estat_heteroskedasticity_test(method="fstat")   # F from the auxiliary regression
result.estat_heteroskedasticity_test(variables=[])     # regress on fitted values
```

Transcribed from `hettest.ado` v3.4.4: the auxiliary regression is of the
**standardised** squared residual, `ui = resid^2 / (e(rss)/e(N))`, on the
regressors (or on the fitted values when no varlist is given).

Two details decide correctness:

* The default statistic is `e(mss)/2`, **not** `N*R2`. The two coincide only when
  the auxiliary regression is uncentred; on the auto data they differ by a factor
  of 2.4 (22.53 vs 9.54). Swapping them produces a plausible wrong number with no
  error, so a test asserts they are unequal.
* Standardising uses the ML residual variance `e(rss)/e(N)`, not `rss/(N-K)`.

All four forms (`normal`, `iid`, `fstat`, fitted-values) match an independent
transcription to 1e-10.

Refusals mirror the ado: a robust or clustered VCE, pweighted data, and
`normal` combined with `iid`/`fstat`.

**Tests: 1521 → 1537 passing.**

### Added — `estat vif` (variance inflation factors)

```python
result.estat_vif()                          # VIF and 1/VIF, sorted descending
result.estat_vif(uncentered=True)           # Stata's , uncentered
result.estat_vif(nosort=True)               # keep model order
result.estat_vif().to_frame()               # DataFrame with both columns
```

Each regressor is regressed on the others and `VIF = 1/(1-R2)`, transcribed from
`vif.ado` v1.5.4 (`gsort -vvv nms` ordering, `_cons` row appended under
`uncentered`, arithmetic mean for `Mean VIF`).

Three details worth recording:

* The auxiliary regression needs its own intercept. The stored design carries a
  constant column, but that column survives the "delete the target" step and
  would make every auxiliary R-squared exactly 1, so it is removed from the
  regressor set and an explicit intercept is added.
* `uncentered=True` produces **larger** VIFs, not smaller: its R-squared divides
  by the uncentered total sum of squares. The inequality is easy to invert, and
  was inverted in the first version of the verification script.
* A near-collinear pair yields a finite ~4.5e15 VIF rather than `inf`, so
  `Mean VIF` stays computable instead of becoming `nan`.

Two refusals mirror `vif.ado`: a model without a constant raises unless
`uncentered=True` (`"not appropriate after regress, nocons"`), and a non-linear
model raises `NotImplementedError` because the auxiliary regressions are Regress by
construction.

**Tests: 1506 → 1521 passing.**

### Added — `estat gof` (Poisson goodness of fit)

```python
result.estat_gof()                 # both tests, printed like Stata
result.estat_gof().to_dict()       # {"chi2_d", "chi2_p", "df", "p_d", "p_p"}
ws.estat_gof(result)               # same, function form
```

Formulas transcribed from `poisgof.ado` v1.3.3:

```
Pearson   chi2_p = sum (y - yhat)^2 / yhat
Deviance  chi2_d = -2*(e(ll) - ll_perf)
          ll_perf = sum[y ln y - y] - sum lngamma(1+y)
          df      = e(N) - e(df_m) - 1
```

**The `sum lngamma(1+y)` term is the one that is easy to omit.** Dropping it
takes the deviance from 533.51 to 1551.62 — a plausible-looking number with no
error, which flips the p-value from 0.125 to 0.0000 and would lead a reader to
conclude the model fits badly. It was caught by hand-transcribing the ado and
recomputing, then confirmed a second way via the deviance-residual identity
`sum 2*[y ln(y/mu) - (y - mu)]`.

`estat gof` is Poisson-only because `poisson.ado:255` records
`estat_cmd = "poisson_estat"` while `nbreg` records none. A non-Poisson result
raises `NotImplementedError` with that explanation rather than returning a
statistic Stata does not produce.

**Tests: 1496 → 1506 passing.**

### Fixed — `e(ic)` held the iteration count instead of Stata's penalty term

Stata stores the AIC/BIC penalty term in `e(ic)` (parameters + 1), and the
fixtures confirm the scale: `logit_sim.json` 4.0, `probit_sim.json` 3.0,
`poisson_sim.json` 1.0, `nbreg.json` 4.0, `ologit.json` 4.0.

The panel family stored the **optimiser iteration count** in that slot instead —
`xtlogit, fe` reported 7, `xtlogit, re` 116/156, `xttobit` 162. Anyone porting
Stata's `estat ic` (`-2*ll + 2*e(ic)`) got a plausible-looking, meaningless
number with no error.

`e(ic)` is now `k + 1`; the iteration count moved to `e(iterations)`.

### Added — the ML `k*` block and information criteria

| model | added |
|---|---|
| `logit`/`probit`/`poisson`/`nbreg`/`zip`/`zinb`/`ztp`/`tnbreg` | `ic`, `k`, `k_dv`, `k_eq` |
| `zip`/`zinb` with `inflate()` | `k_eq = 2` (two linear predictors) |
| `ologit`/`oprobit` | `aic`, `bic`, `ic`, `converged`, `k`, `k_dv`, `k_eq`, `k_cat` |
| `heckman, method(ml)` / `etregress, method(ml)` | `aic`, `bic`, `ic`, `k`, `k_dv`, `k_eq` |
| `heckman` two-step / `etregress` control function | `k`, `k_dv`, `k_eq` only |

`ologit`/`oprobit` were the only ML family with **no** information criterion
under any name, even though `ll`, `rank` and `N` were all in hand.

The two-step and control-function estimators deliberately get **no** AIC/BIC:
they are not joint maximum-likelihood fits, so there is no single `e(ll)` to
build one from. Fabricating a criterion for a likelihood that does not exist is
worse than leaving the key out.

**Tests: 1484 → 1496 passing.**

### Added — the `xtreg` variance-component block

`xtreg` returned the *same* twelve `e()` keys for all four estimators, while
`xtreg_fe.json` stores 37. Coverage is now:

| estimator | before | after | Stata fixture |
|---|---|---|---|
| `xtreg, fe` | 12 | **28** | 37 |
| `xtreg, re` | 12 | **18** | 20 |
| `xtreg, be` | 12 | **20** | 23 |

New keys: `Tbar`, `Tcon`, `g_min`, `g_avg`, `g_max`, `r2_w`, `r2_b`, `r2_o`,
`sigma_u`, `sigma_e`, `sigma`, `rho`, `corr`, `ui`, plus `tss`/`tss_within`/
`tss_between`/`r2_within` (fe only) and `mss` (fe/be).

The implementation follows `xtreg_fe.ado:358-430`, not a formula inferred from
output. Two subtle traps are worth recording:

* `sigma_u` is the **standard deviation of the panel means of the level
  residual** `y - Xb`. The within residual's panel means are identically zero,
  so using it makes `sigma_u` and `rho` collapse to 0 — a plausible-looking
  wrong answer that no coefficient check would catch.
* `Xb` must be `design @ params`, **not** `fittedvalues`: for the within
  estimator `fittedvalues` is `y - within_resid` (the demeaned fit), whose panel
  means are also zero.

A regression test reconstructs the ado recipe independently and fails loudly if
`sigma_u` comes out as 0.

`e(tss)` is *not* added uniformly: `xtreg_fe.json` has it, `xtreg_be.json` has
`mss` but no `tss`, and `xtreg_re.json` has neither.

**Tests: 1480 → 1484 passing.**

### Added — `estat vce` / `estat vce, correlation`

Stata's coefficient covariance matrix had no way to be printed: `cov_params()`
returned the matrix, but nothing rendered it.

```python
result.estat_vce()                       # covariance matrix
result.estat_vce(correlation=True)       # estat vce, correlation
ws.estat_vce(result)                     # same, function form
result.estat_vce().to_frame()            # machine-readable DataFrame
```

Pure rendering — nothing is recomputed. Parameter names use Stata's spelling
(`_cons` rather than `Intercept`, bare `cut1` rather than `/cut1`), the lower
triangle is printed the way Stata prints it, and the correlation form zeroes the
diagonal (a variable is not correlated with itself in Stata's output).

### Added — auxiliary `e()` scalars Stata records

Numbers that were already computed internally but never stored:

| command | new keys |
|---|---|
| `reghdfe` | `tss`, `mss`, `ll_0` |
| `xtreg, fe` | `N_g`, `r2_w` |
| `xtreg, re/be/fd` | `N_g` |
| `xtpcse` | `tss` |
| `xtivreg` | `tss`, `tss_within`, `tss_between`, `mss` |
| `svy: regress` | `rss`, `tss`, `mss` |

`e(tss)` is deliberately **not** added to `regress`: Stata's `regress` does not
store it either (all three `regress_auto*.json` fixtures have `rss`+`mss` and no
`tss`), so adding it would be storing a number Stata does not have.

`e(r2_w)` is added **only** for `xtreg, fe`. The fixtures disagree per estimator
— `xtreg_be.json` has `e(r2) = 0.28158005317996504` but
`e(r2_w) = 0.7540434430300107`, and `xtreg_re.json` has no `e(r2)` at all — so a
blanket alias would report a wrong number under Stata's name for `re`/`be`,
which is worse than a missing key.

### Fixed — summary header block is now per-estimator

`summary(style="stata")` inferred "is this a likelihood model?" from whether
`e(r2_p)` existed. `qreg` stores its check-function pseudo-R² under that same
key, so it was rendered as an ML model and printed an empty
`Log likelihood = .` line that Stata never prints.

The block is now chosen from the estimator (`_HEADER_BLOCK`), with unregistered
commands falling back to the previous honest test.

| command | before | after |
|---|---|---|
| `qreg` | empty `F = .` / `Log likelihood = .` | Stata's `Raw sum of deviations … (about q_v)`, `Min sum of deviations`, `Pseudo R2` |
| `svy: mean/total/proportion` | `F(0,40)=.`, `R-squared=.`, **`Root MSE=4.6094`** | `Number of strata`, `Number of PSUs`, `Population size`, `Design df` |
| `arima` / `arch` / `xtgls` | `R-squared = .` noise | no goodness-of-fit block (Stata prints none) |

The `svy` `Root MSE` was the worst of the three: the fallback computed
`sqrt(rss/df_resid)` where `df_resid` is the *design* df, producing a number
that is neither an RMSE nor a standard deviation (`svy: total` printed
`0.0000`). Printing `.` is the correct answer there.

**Tests: 1458 → 1480 passing** (22 new, covering the new keys, the header
blocks, and `estat vce`).

## [0.0.2] — 修正 PyPI 页面上的安装说明

**这一版没有功能变更。** 唯一的差别是项目描述里的安装说明。

0.0.1 上传之后，四份文档（英文/中文 README、英文/中文指南）仍写着「尚未发布到 PyPI，请从仓库
安装」。而 PyPI 把项目描述**冻结在上传的元数据里**，改文档不会更新已发布页面，所以 0.0.1 的
PyPI 页面上一直是那句错误的话——它会让读者去克隆仓库，而其实 `pip install westata` 就能装。

0.0.2 的内容与 0.0.1 完全一致，只把安装说明改成实际状态，并把「想改库本身」单独列为开发路径。
两条命令在上传前都实测过：

```
pip install westata            -> 0.0.1
pip install "westata[arch]"    -> arch 8.0.0 + westata 0.0.1
```

同时补了一个防回归测试 `tests/test_release_state.py`：它**直接问 PyPI**，而不是比对字符串——
如果包已发布，任何文档都不得声称未发布，且必须给出 `pip install`；pyproject 的版本号可以领先于
已发布版本，但不得落后。这样以后发新版本时测试自动跟着变。

---

## [0.0.1] — first release

> **发布事实。** 这一版确实上传到了 PyPI 正式渠道，但**并非按计划发布**：执行者本意是发
> TestPyPI 做流程验证，而手上的 token 属于 pypi.org 而非 test.pypi.org，认证通过后 twine 直接
> 传到了正式渠道。更关键的是，首次收到 403 之后改用正式端点做"认证试探"——twine 没有 dry-run，
> 任何调用都是真实上传。
>
> **影响。** `0.0.1` 这个版本号被永久占用（PyPI 不允许删除或覆盖）。**内容本身没有问题**：
> README 顶部就是实测偏差表，许可证、依赖声明、测试与 CI 均完整。因此保留 `0.0.1`，后续修复走
> `0.0.2`。
>
> **为什么记在这里。** 发布记录应当说明"这一版是怎么出去的"。让后来看到 `0.0.1` 的人自己猜，
> 不如直接写明。同时这也是一条流程备忘：**在确认渠道之前，不要用真实 token 调用 twine。**



The first tagged version. Everything below is the initial state of the library,
not a diff against an earlier release.

### What this library is

`westata` reimplements a set of Stata estimation commands with a
statsmodels-style API, and checks each one against a real Stata installation.
The point is not "similar numbers" — it is a measured, reproducible claim about
which commands agree and how closely.

Verification: **StataNow 19.5 (MP)** via `pystata`. Captures are committed, so
the comparisons replay without a licence.

### Coverage

| | |
|---|---|
| Registry entries | 87 |
| Tests | 1434 |
| Independent comparison points | 386 (against live Stata) |
| Evidence level E3 (machine precision) | 52 |
| Evidence level E2 (bounded, measured) | 26 |
| Evidence level E1 (deviates or uncovered) | 9 |

Domains: linear regression and IV, discrete choice and count models, panel
data, limited-dependent and quantile models, time series, systems of equations
and causal inference, and post-estimation.

### Known limitations — READ THIS BEFORE RELYING ON A NUMBER

Nine registry entries measurably deviate on at least one invocation. Each is
listed with its worst measured relative difference and the reason, because a
number without a reason is not actionable.

| Command | Worst measured rel. diff. | Reason |
|---|---|---|
| `xtgls` | 3.4e+00 | **Only when the cross-equation Sigma is rank-deficient** (more equations than periods). No unique generalised inverse exists; Stata warns here too. Well-posed systems are at machine precision. |
| `teffects nnmatch` | 7.1e-02 | **Standard error only** — the point estimate is exact (3.6e-15). Relies on compiled Mata internally. |
| `frontier` | 4.3e-02 | `distribution(exponential)` only, where `sigma_u` is nearly unidentified on the test data. The likelihood at Stata's estimates matches exactly. |
| `bsqreg` | 3.0e-02 | Bootstrap VCE. Coefficients are exact (3.4e-16); a resampling estimator has not converged at any finite replicate count. |
| `permute` | 1.2e-02 | Stata's shuffle order is not reproducible from its output. |
| `arima` | 5.5e-03 | Optimiser stopping point; our likelihood is *higher* than Stata's. |
| `rreg` | 1.0e-03 | Final biweight case weights. |
| `xtlogit, pa` | 1.1e-03 | GEE working-correlation handling. |
| `heckman` | 1.9e-05 | Two-step standard errors. The ML path is a separate and exact estimate. |

**One capability is absent rather than approximate:** `teffects nnmatch,
biasadj()` raises `UnsupportedError`.

Some of these gaps are provably irreducible rather than unfinished:

- `xtgls` with a rank-deficient Sigma has no unique answer to converge to.
- `teffects nnmatch` and parts of `qreg` call compiled Stata bytecode with no
  readable source.
- `arima`, the count family and `frontier` stop where Stata stops; matching
  Stata's stopping point would mean reporting a *worse* optimum than the one
  found.
- A bootstrap VCE cannot match pointwise at any finite replicate count.

### Dependencies

- Required: `numpy`, `pandas`, `scipy`, `statsmodels`, `patsy`, `pyfixest`
  (HDFE), `linearmodels` (IV and panel), `pyyaml`.
  The last three are **not optional** — the package does not import without
  them. An earlier build declared them nowhere and installed cleanly while
  raising `ModuleNotFoundError` on import.
- Optional: `arch` for GARCH and the Phillips–Perron test. Install with
  `pip install "westata[arch]"`. Without it those commands raise
  `UnsupportedError` naming the install command, and their tests skip rather
  than fail.

Python 3.10 or newer.

### Notes on this release

- Version `0.0.1` is a placeholder in the SemVer sense: the API may change
  without notice. It exists so the packaging pipeline can be exercised
  end to end.
- The evidence levels are the project's central artefact. They are stored in
  `tests/conformance/registry.yml`, graded by an independent sweep in `retest/`,
  and a registry level that the measurement does not support causes the sweep to
  fail. A false claim is treated as a defect.
- `retest/` requires a Stata licence and does not run in CI. CI runs the test
  suite, which replays committed captures and needs no licence.
