# Comparison entries with recorded difference > 1e-11

Source: `retest/aggregate.json` (post-fix comparison; 386 comparison points across 7 domains).

Threshold applied strictly: **max(param_rel, se_rel, any scalar rel) > 1e-11**. A scalar is listed only when its own recorded rel > 1e-11. Numbers are the **exact recorded values** (Python repr, no rounding).

Tier columns are `param_tier`/`se_tier` as recorded (`NA` = not applicable/not compared). Tier bands per `retest/BRIEF.md` §2.3 / `retest/README.md`: A ≤1e-9, B ≤1e-6, C ≤1e-3, D ≤1e-2, E >1e-2. This extraction includes A-tier rows whose diff sits between 1e-11 and 1e-9.

Diagnostic flag: per `retest/lib/tiering.py`, PROBE = name matches `diagnos|internal|root cause|[correct|after removing|scale offset|no longer inherits|westata unsupported`; ALTERNATIVE = name matches `vs westata|vs FEOLS|文档映射`. These are excluded from command-level grading but are included here, flagged.


## Summary

- **Qualifying entries (diff > 1e-11): 152**
- **Diagnostic rows (PROBE / ALTERNATIVE): 18**
- Non-diagnostic (genuine current differences): 134
- By domain: discrete=48, limited_quantile=18, linear_iv=5, panel=8, postest=27, systems_causal=15, tseries=31

## Domain: `discrete` (48 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| poisson cov_type='HC1' == 'HC0' | `poisson y_c x1 x2, vce(robust)` | 0.0025094142341710543 | — | — | 0.0025094142341710543 | D/NA | pass | no |
| oprobit cut-point covariance [correct Jacobian reference] | `oprobit ycat x1 x2` | 7.357040622275607e-06 | 3.3305937547876272e-09 | — | 7.357040622275607e-06 | C/B | pass | **YES** |
| zinb, inflate(x1 x2) | `zinb y_zinb x1 x2, inflate(x1 x2)` | 5.920331184243938e-06 | 3.7340996171523396e-07 | — | 5.920331184243938e-06 | C/B | fail | no |
| tnbreg full e(V) | `tnbreg y_nb x1 x2` | 2.767833308501491e-06 | — | — | 2.767833308501491e-06 | C/NA | fail | no |
| zinb full e(V) | `zinb y_zinb x1 x2, inflate(x1 x2)` | 2.6475504826727915e-06 | — | — | 2.6475504826727915e-06 | C/NA | fail | no |
| zinb e() scalars | `zinb y_zinb x1 x2, inflate(x1 x2)` | 1.0523711431173102e-06 | — | ll_0: 2.0706436485698963e-09; chi2: 8.698230420861365e-08; p: 1.0523711431173102e-06 | 1.0523711431173102e-06 | C/NA | fail | no |
| ologit cut-point covariance [correct Jacobian reference] | `ologit ycat x1 x2` | 1.0058261925926799e-06 | 2.279825207978713e-10 | — | 1.0058261925926799e-06 | C/A | pass | **YES** |
| zinb tight-tolerance refit (attribution) | `zinb y_zinb x1 x2, inflate(x1 x2)` | 9.959450362256985e-07 | — | — | 9.959450362256985e-07 | B/NA | pass | no |
| zip full e(V) | `zip y_zi x1 x2, inflate(x1 x2)` | 9.04552697403975e-07 | — | — | 9.04552697403975e-07 | B/NA | fail | no |
| tnbreg (truncated NB2) | `tnbreg y_nb x1 x2` | 8.980830333363245e-07 | 2.153191628376676e-07 | — | 8.980830333363245e-07 | B/B | fail | no |
| tnbreg e() scalars | `tnbreg y_nb x1 x2` | 7.543398420477172e-07 | — | ll_0: 7.941857853561873e-10; chi2: 1.1315436780735148e-08; r2_p: 1.0521251540586917e-08; alpha: 7.543398420477172e-07 | 7.543398420477172e-07 | B/NA | fail | no |
| nbreg dispersion(constant) [independent NB1 reference] | `nbreg y_nb x1 x2, dispersion(constant)` | 2.202502080549414e-08 | 5.379060585326624e-07 | — | 5.379060585326624e-07 | B/B | fail | no |
| nbreg (default = nb2) | `nbreg y_nb x1 x2` | 2.687600031834131e-07 | 1.822822604646551e-08 | — | 2.687600031834131e-07 | B/B | fail | no |
| nbreg vce(robust) [Stata ML robust] | `nbreg y_nb x1 x2, vce(robust)` | 2.687600031834131e-07 | 3.725560375599035e-08 | — | 2.687600031834131e-07 | B/B | fail | no |
| nbreg vce(cluster g) | `nbreg y_nb x1 x2, vce(cluster g)` | 2.687600031834131e-07 | 8.001367431053723e-08 | — | 2.687600031834131e-07 | B/B | fail | no |
| zip vce(robust) [Stata ML robust] | `zip y_zi x1 x2, inflate(x1 x2) vce(robust)` | 2.456636982346205e-08 | 1.1577432746680495e-07 | — | 1.1577432746680495e-07 | B/B | fail | no |
| logit with i.grpf factor | `logit yb x1 i.grpf` | 1.0178643789850139e-07 | 2.0635389771506335e-08 | — | 1.0178643789850139e-07 | B/B | fail | no |
| ologit fittedvalues (expected category) | `ologit ycat x1 x2` | 6.061426435936997e-08 | — | — | 6.061426435936997e-08 | B/NA | fail | no |
| zip, inflate(x1 x2) | `zip y_zi x1 x2, inflate(x1 x2)` | 2.456636982346205e-08 | 5.776027223519115e-08 | — | 5.776027223519115e-08 | B/B | fail | no |
| ztp predict, n (Stata semantics) | `ztp y_nb x1 x2` | 4.7303288157330476e-08 | — | — | 4.7303288157330476e-08 | B/NA | fail | no |
| ztp (zero-truncated Poisson) | `ztp y_nb x1 x2` | 3.601383762698406e-08 | 1.59508038325381e-08 | — | 3.601383762698406e-08 | B/B | fail | no |
| ztp vce(robust) [Stata ML robust] | `ztp y_nb x1 x2, vce(robust)` | 3.601383762698406e-08 | 3.166978915482798e-08 | — | 3.601383762698406e-08 | B/B | fail | no |
| poisson (default) | `poisson y_c x1 x2` | 2.908420092415673e-08 | 5.259343426552272e-09 | — | 2.908420092415673e-08 | B/B | fail | no |
| poisson vce(robust) [Stata ML robust] | `poisson y_c x1 x2, vce(robust)` | 2.908420092415673e-08 | 1.0586937708131727e-08 | — | 2.908420092415673e-08 | B/B | fail | no |
| poisson vce(cluster g) | `poisson y_c x1 x2, vce(cluster g)` | 2.908420092415673e-08 | 8.857430466926261e-09 | — | 2.908420092415673e-08 | B/B | fail | no |
| nbreg /lnalpha + alpha (value and SE) | `nbreg y_nb x1 x2` | 2.6869980139363696e-08 | 1.1944087761477478e-08 | — | 2.6869980139363696e-08 | B/B | fail | no |
| poisson predict, n | `poisson y_c x1 x2` | 2.4112225664884484e-08 | — | — | 2.4112225664884484e-08 | B/NA | fail | no |
| oprobit full e(V) | `oprobit ycat x1 x2` | 1.7858133901376655e-08 | — | — | 1.7858133901376655e-08 | B/NA | fail | no |
| zip e(p) degrees-of-freedom convention | `zip y_zi x1 x2, inflate(x1 x2)` | 1.6630209098700277e-08 | — | — | 1.6630209098700277e-08 | B/NA | pass | no |
| nbreg tight-tolerance refit (attribution) | `nbreg y_nb x1 x2` | 1.498194885094567e-08 | — | — | 1.498194885094567e-08 | B/NA | pass | no |
| oprobit (4 categories) | `oprobit ycat x1 x2` | 4.149742333116962e-09 | 1.2787709727006366e-09 | — | 4.149742333116962e-09 | B/B | fail | no |
| e(chi2) LR -> Wald switch under vce(robust)/vce(cluster) | `logit/poisson/nbreg with vce(robust) and vce(cluster g)` | 3.5872798065383904e-09 | — | — | 3.5872798065383904e-09 | B/NA | pass | no |
| nbreg vce(robust) e() scalars | `nbreg y_nb x1 x2, vce(robust)` | 3.5872797057496137e-09 | — | chi2: 3.5872797057496137e-09; r2_p: 5.511473309201375e-11 | 3.5872797057496137e-09 | B/NA | fail | no |
| nbreg, dispersion(constant) (NB1) | `nbreg y_nb x1 x2, dispersion(constant)` | 2.927813378663956e-09 | 3.399933038790363e-10 | — | 2.927813378663956e-09 | B/A | fail | no |
| probit (default) | `probit yb x1 x2` | 1.7893627582559776e-09 | 3.2455261118284266e-10 | ll_0: 2.9431956479783335e-11; chi2: 2.6720369824143734e-10; r2_p: 2.3777142563726024e-10 | 1.7893627582559776e-09 | B/A | fail | no |
| probit converged b (gradient check) | `probit yb x1 x2` | 1.7893627582559776e-09 | — | — | 1.7893627582559776e-09 | B/NA | pass | no |
| probit vce(cluster g) | `probit yb x1 x2, vce(cluster g)` | 1.7893627582559776e-09 | 1.012542806438377e-09 | — | 1.7893627582559776e-09 | B/B | fail | no |
| zip predict, n (StataResults.predict) | `zip y_zi x1 x2, inflate(x1 x2)` | 1.0863702574556383e-09 | — | — | 1.0863702574556383e-09 | B/NA | fail | no |
| zip fittedvalues (model level) | `zip y_zi x1 x2, inflate(x1 x2)` | 1.0863702574556383e-09 | — | — | 1.0863702574556383e-09 | B/NA | fail | no |
| poisson vce(robust) e() scalars | `poisson y_c x1 x2, vce(robust)` | 6.339709341772197e-10 | — | chi2: 6.339709341772197e-10 | 6.339709341772197e-10 | A/NA | pass | no |
| zip e() scalars | `zip y_zi x1 x2, inflate(x1 x2)` | 6.333140296821604e-10 | — | ll_0: 2.6930417601679286e-11; chi2: 6.333140296821604e-10; p: 1.7860389306709384e-10 | 6.333140296821604e-10 | A/NA | pass | no |
| logit (default) | `logit yb x1 x2` | 1.0918599573955312e-13 | 3.558239466930045e-14 | ll_0: 3.985543382483456e-11; chi2: 3.634755496622558e-10; r2_p: 3.2362054003833366e-10 | 3.634755496622558e-10 | A/A | pass | no |
| logit e() scalars | `logit yb x1 x2` | 3.634755496622558e-10 | — | ll_0: 3.985543382483456e-11; chi2: 3.634755496622558e-10; r2_p: 3.2362054003833366e-10 | 3.634755496622558e-10 | A/NA | pass | no |
| logit vce(cluster g) e() scalars | `logit yb x1 x2, vce(cluster g)` | 3.2362054003833366e-10 | — | ll_0: 3.985543382483456e-11; r2_p: 3.2362054003833366e-10 | 3.2362054003833366e-10 | A/NA | pass | no |
| probit e() scalars | `probit yb x1 x2` | 2.6720369824143734e-10 | — | ll_0: 2.9431956479783335e-11; chi2: 2.6720369824143734e-10; r2_p: 2.3777142563726024e-10 | 2.6720369824143734e-10 | A/NA | pass | no |
| logit subset (if x1 > 0) | `logit yb x1 x2 if x1 > 0` | 1.3152916713423288e-10 | 3.686656750129338e-11 | — | 1.3152916713423288e-10 | A/A | pass | no |
| nbreg e() scalars | `nbreg y_nb x1 x2` | 5.98642366317639e-11 | — | chi2: 5.98642366317639e-11; r2_p: 5.511473309201375e-11 | 5.98642366317639e-11 | A/NA | pass | no |
| ologit full e(V) | `ologit ycat x1 x2` | 5.561714733933439e-11 | — | — | 5.561714733933439e-11 | A/NA | pass | no |

## Domain: `limited_quantile` (18 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| frontier exponential | `frontier y x1 x2, distribution(exponential)` | 0.0015150590823206423 | 0.043179127729471384 | — | 0.043179127729471384 | D/E | fail | no |
| bsqreg median pooled 4x500 | `bsqreg y x1 x2, quantile(.5) reps(500)` | 3.3806849981809426e-16 | 0.029950956364322906 | — | 0.029950956364322906 | A/E | fail | no |
| sqreg q(.25 .5) pooled 4x500 | `sqreg y x1 x2, quantile(.25 .5) reps(500)` | 4.916244905696681e-15 | 0.02080787437303659 | — | 0.02080787437303659 | A/E | fail | no |
| frontier halfnormal | `frontier y x1 x2` | 0.0010661669355540532 | 0.0025315128782276695 | ll: 1.0084240695698839e-10; chi2: 9.369800564502138e-06; sigma_u: 0.0001726507580021616; sigma_v: 2.522215444547232e-05 | 0.0025315128782276695 | D/D | fail | no |
| etregress ml | `etregress y x1, treat(s = z1 z2)` | 1.8160778771590941e-06 | 0.00238613313528113 | — | 0.00238613313528113 | C/D | fail | no |
| rreg final biweight case weights | `rreg y x1 x2, gen(wt)` | 0.0010310457398488798 | — | — | 0.0010310457398488798 | D/NA | fail | no |
| heckman ml | `heckman y_sel x1, select(s = z1 z2)` | 9.672121164854131e-07 | 0.0002219348685277285 | — | 0.0002219348685277285 | B/C | fail | no |
| truncreg ll(0) ul(2) | `truncreg yb x1 x2, ll(0) ul(2)` | 1.6294596071002668e-06 | 8.279660344156306e-05 | chi2: 0.00016101842969360093 | 0.00016101842969360093 | C/C | fail | no |
| heckman twostep | `heckman y_sel x1, select(s = z1 z2) twostep` | 1.335456767496874e-09 | 1.879604741958569e-05 | rho: 9.5715143807984e-10; sigma: 1.8258574067693598e-10; lambda: 1.1397371859892474e-09 | 1.879604741958569e-05 | B/C | fail | no |
| truncreg ll(0) | `truncreg y x1 x2, ll(0)` | 1.050389859181819e-07 | 6.7444680034730514e-06 | chi2: 9.216677361434608e-06 | 9.216677361434608e-06 | B/C | fail | no |
| truncreg ul(2.5) | `truncreg yu x1 x2, ul(2.5)` | 1.9072077415736067e-08 | 1.632241890728837e-06 | chi2: 2.831706751821213e-06 | 2.831706751821213e-06 | B/C | fail | no |
| intreg interval model | `intreg lo hi x1 x2` | 2.8756986788692447e-09 | 2.01359421059846e-06 | sigma: 1.789414537198556e-10 | 2.01359421059846e-06 | B/C | fail | no |
| tobit /sigma SE root cause (diagnostic) | `tobit y x1 x2, ll(0)` | 7.373007667277467e-07 | 6.045594694587164e-11 | — | 7.373007667277467e-07 | B/A | pass | **YES** |
| tobit ll(0) ul(2) | `tobit yb x1 x2, ll(0) ul(2)` | 1.8376762259752143e-08 | 5.0496554465683086e-08 | — | 5.0496554465683086e-08 | B/B | fail | no |
| tobit ul(2.5) | `tobit yu x1 x2, ul(2.5)` | 4.925193387779237e-09 | 6.847302660765614e-10 | — | 4.925193387779237e-09 | B/A | fail | no |
| tobit ll(0) | `tobit y x1 x2, ll(0)` | 2.0226245112706804e-11 | 6.045594694587164e-11 | — | 6.045594694587164e-11 | A/A | pass | no |
| etregress twostep | `etregress y x1, treat(s = z1 z2) twostep` | 3.843095865258807e-11 | 2.1741488450703635e-11 | — | 3.843095865258807e-11 | A/A | pass | no |
| rreg auto | `rreg mpg weight length` | 5.0822171392372755e-14 | 2.70342286178977e-11 | — | 2.70342286178977e-11 | A/A | pass | no |

## Domain: `linear_iv` (5 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| 7c areg absorb(gid) vce(cluster gid) vs FEOLS | `areg y x1 x2, absorb(gid) vce(cluster gid)` | 1.134621301421446e-15 | 0.0486275760507405 | — | 0.0486275760507405 | A/E | fail | **YES** |
| 11f ivregress liml vce(cluster gid) small vs westata cluster | `ivregress liml yiv x1 (e1 = z1 z2), vce(cluster gid) small` | 1.5469797304163085e-15 | 0.04333355416217195 | — | 0.04333355416217195 | A/E | fail | **YES** |
| 10d ivregress 2sls vce(robust) vs westata HC1（文档映射） | `ivregress 2sls yiv x1 (e1 = z1 z2), vce(robust)` | 2.6447913976958807e-15 | 0.010889613270895087 | — | 0.010889613270895087 | A/E | fail | **YES** |
| 12c ivregress gmm vce(robust) vs westata HC1（文档映射） | `ivregress gmm yiv x1 (e1 = z1 z2), vce(robust)` | 2.201365820140374e-16 | 0.010889613270894355 | — | 0.010889613270894355 | A/E | fail | **YES** |
| 11d ivregress liml vce(robust) vs westata HC1（文档映射） | `ivregress liml yiv x1 (e1 = z1 z2), vce(robust)` | 1.5469797304163085e-15 | 0.01088961327089424 | — | 0.01088961327089424 | A/E | fail | **YES** |

## Domain: `panel` (8 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| xtgls, panels(correlated)（30 个体 x 6 期，Sigma 秩亏） | `xtgls y x1 x2, panels(correlated)` | 0.2115256940544834 | 3.3864412104685266 | — | 3.3864412104685266 | E/E | fail | no |
| xtlogit, pa（GEE，exchangeable 工作相关） | `xtlogit yb x1 x2, pa` | 0.0003187839133982965 | 0.0010556371428797479 | — | 0.0010556371428797479 | C/D | fail | no |
| xtlogit, re | `xtlogit yb x1 x2, re` | 1.7666763953917815e-07 | 0.00019087805325313832 | sigma_u: 1.1954347290290439e-08; rho: 1.9724300962440622e-08 | 0.00019087805325313832 | B/C | fail | no |
| xtpoisson, re | `xtpoisson yc x1 x2, re` | 5.2860801406492453e-08 | 0.00017770926871180356 | — | 0.00017770926871180356 | B/C | fail | no |
| xtprobit, re | `xtprobit yb x1 x2, re` | 6.048194834631303e-07 | 0.0001157064120320072 | sigma_u: 9.40278641761039e-09; rho: 1.5014602040819495e-08 | 0.0001157064120320072 | B/C | fail | no |
| xtpoisson, fe | `xtpoisson yc x1 x2, fe` | 4.422740027940395e-08 | 1.3575654529378333e-05 | — | 1.3575654529378333e-05 | B/C | fail | no |
| xttobit（随机效应 Tobit，ll(0)） | `xttobit ytob x1 x2, ll(0)` | 2.521111446605148e-06 | 7.4891771089244185e-06 | sigma_u: 2.401705077620956e-06; sigma_e: 3.9552229930903834e-07; rho: 8.91806808305893e-07 | 7.4891771089244185e-06 | C/C | fail | no |
| xtlogit, fe（条件 logistic） | `xtlogit yb x1 x2, fe` | 3.7048238206961924e-08 | 3.3986787644086034e-06 | — | 3.3986787644086034e-06 | B/C | fail | no |

## Domain: `postest` (27 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| nlcom: ratio _b[weight]/_b[foreign] (z interval after regress) | `nlcom _b[weight]/_b[foreign]` | 1.3358048350376703e-05 | — | — | 1.3358048350376703e-05 | C/NA | fail | no |
| predict poisson: n | `predict double po_n, n` | 2.4426429797515234e-09 | — | — | 2.4426429797515234e-09 | B/NA | fail | no |
| lincom: weight + mpg (logit, z) | `lincom weight + mpg` | 7.812086612457987e-10 | — | — | 7.812086612457987e-10 | A/NA | pass | no |
| tobit: SE of /sigma (delta method on var(e.y)) | `tobit mpg weight foreign, ll(17)` | 6.278285437041414e-10 | — | — | 6.278285437041414e-10 | A/NA | pass | no |
| predict logit: pr | `predict double l_pr, pr` | 4.589857099709827e-10 | — | — | 4.589857099709827e-10 | A/NA | pass | no |
| predict tobit: stdf adds sigma^2 (not rss/N) | `tobit mpg weight foreign, ll(17) + predict, stdf` | 4.1716203392663984e-10 | — | — | 4.1716203392663984e-10 | A/NA | pass | no |
| margins: logit dydx(weight) at(mpg=20) | `margins, dydx(weight) at(mpg=20)` | 2.9860113745747106e-10 | — | — | 2.9860113745747106e-10 | A/NA | pass | no |
| margins: logit AME at(mpg=20), analytic delta method as arbiter | `margins, dydx(weight) at(mpg=20)` | 2.9749384929021153e-10 | — | — | 2.9749384929021153e-10 | A/NA | pass | no |
| predict tobit: stdp | `predict double t_stdp, stdp` | 2.109125535564741e-10 | — | — | 2.109125535564741e-10 | A/NA | pass | no |
| tobit: SEs of the design coefficients | `tobit mpg weight foreign, ll(17)` | 2.089492433746655e-10 | — | — | 2.089492433746655e-10 | A/NA | pass | no |
| predict tobit: stdf | `predict double t_stdf, stdf` | 2.0869401980099712e-10 | — | — | 2.0869401980099712e-10 | A/NA | pass | no |
| tobit: sigma point estimate (var(e.mpg) -> sigma) | `tobit mpg weight foreign, ll(17)` | 2.0858110693546713e-10 | — | — | 2.0858110693546713e-10 | A/NA | pass | no |
| test: single coefficient (logit, Wald chi2) | `test weight` | 1.9138905497559815e-10 | — | — | 1.9138905497559815e-10 | A/NA | pass | no |
| test: constraint weight=0 (logit) | `test weight=0` | 1.9138905497559815e-10 | — | — | 1.9138905497559815e-10 | A/NA | pass | no |
| predict logit: xb | `predict double l_xb, xb` | 1.1125669266533919e-10 | — | — | 1.1125669266533919e-10 | A/NA | pass | no |
| testnl: single nonlinear constraint | `testnl exp(_b[weight])=1` | 8.126040271747004e-11 | — | — | 8.126040271747004e-11 | A/NA | pass | no |
| margins: logit dydx(weight) average marginal effect | `margins, dydx(weight)` | 8.072682763956626e-11 | — | — | 8.072682763956626e-11 | A/NA | pass | no |
| predict logit: stdp | `predict double l_stdp, stdp` | 6.803970977712329e-11 | — | — | 6.803970977712329e-11 | A/NA | pass | no |
| margins: logit AME SE, analytic delta method as arbiter | `margins, dydx(weight)` | 6.357916894831197e-11 | — | — | 6.357916894831197e-11 | A/NA | pass | no |
| nlcom: exp(_b[weight]) (nonlinear, z) | `nlcom exp(_b[weight])` | 5.868362572171889e-11 | — | — | 5.868362572171889e-11 | A/NA | pass | no |
| testnl: parenthesised joint form | `testnl (_b[weight]=1) (_b[foreign]=0)` | 5.856526517460798e-11 | — | — | 5.856526517460798e-11 | A/NA | pass | no |
| test: joint (logit, Wald chi2) | `test weight mpg` | 4.633596455558556e-11 | — | — | 4.633596455558556e-11 | A/NA | pass | no |
| predict tobit: e(17,.) | `predict double t_e_17, e(17,.)` | 3.007101803026677e-11 | — | — | 3.007101803026677e-11 | A/NA | pass | no |
| tobit: design coefficient point estimates | `tobit mpg weight foreign, ll(17)` | 2.533787382928749e-11 | — | — | 2.533787382928749e-11 | A/NA | pass | no |
| predict tobit: xb | `predict double t_xb, xb` | 2.404348345302046e-11 | — | — | 2.404348345302046e-11 | A/NA | pass | no |
| predict tobit: ystar(17,.) | `predict double t_ystar_17, ystar(17,.)` | 1.4633047347170782e-11 | — | — | 1.4633047347170782e-11 | A/NA | pass | no |
| nlcom: exp(_b[weight]) after logit | `nlcom exp(_b[weight])` | 1.1313495600289992e-11 | — | — | 1.1313495600289992e-11 | A/NA | pass | no |

## Domain: `systems_causal` (15 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| teffects nnmatch ATET, nneighbor(1) | `teffects nnmatch (y x1 x2) (t), atet` | 0.0 | 0.07123251491317625 | — | 0.07123251491317625 | A/E | fail | no |
| teffects nnmatch ATE, nneighbor(1) | `teffects nnmatch (y x1 x2) (t)` | 4.504462929372294e-16 | 0.05087531503944678 | — | 0.05087531503944678 | A/E | fail | no |
| teffects nnmatch ATE, nneighbor(3) | `teffects nnmatch (y x1 x2) (t), nneighbor(3)` | 8.856403134509044e-16 | 0.04532391893331018 | — | 0.04532391893331018 | A/E | fail | no |
| permute: Monte Carlo p-value across 6 seeds (weak effect, 400 reps) | `permute x tx = _b[x], reps(400) seed(S): regress y x` | 0.012076059850373966 | — | — | 0.012076059850373966 | E/NA | pass | no |
| permute: Monte Carlo p-value (same seed, not replicate-reproducible) | `permute weight bweight = _b[weight], reps(200) seed(20241024)` | 0.004975124378109453 | — | — | 0.004975124378109453 | D/NA | pass | no |
| jackknife: mean | `jackknife: mean mpg` | 0.0 | 4.58187279692018e-06 | — | 4.58187279692018e-06 | A/C | fail | no |
| jackknife, mse: regress | `jackknife, mse: regress mpg weight` | 1.1548103805394348e-15 | 5.122463810550223e-07 | — | 5.122463810550223e-07 | A/B | fail | no |
| jackknife: regress (pseudovalue VCE) | `jackknife: regress mpg weight` | 1.1548103805394348e-15 | 5.112629186067175e-07 | — | 5.112629186067175e-07 | A/B | fail | no |
| nl exp decay, Stata start values supplied | `nl (price = {b0}*exp({b1}*mpg))` | 1.5693385951900566e-07 | 1.729196149047522e-07 | — | 1.729196149047522e-07 | B/B | fail | no |
| nl default start values (convergence gap) | `nl (price = {b0}*exp({b1}*mpg))` | 1.6685631796800144e-07 | — | — | 1.6685631796800144e-07 | B/NA | fail | no |
| nl power function {b0}*mpg^{b1} | `nl (price = {b0}*mpg^{b1})` | 1.2159976476569263e-07 | 1.217377783907075e-07 | — | 1.217377783907075e-07 | B/B | fail | no |
| bootstrap SE of mean (100 reps, seed 20241024) | `bootstrap, reps(100) seed(20241024) nodots: mean mpg` | 0.0 | 1.1216668926985396e-07 | — | 1.1216668926985396e-07 | A/B | fail | no |
| nl quadratic with additive constant | `nl (mpg = {b0} + {b1}*weight + {b2}*weight^2)` | 6.327967707348355e-08 | 1.8484583124469633e-12 | — | 6.327967707348355e-08 | B/A | fail | no |
| bootstrap: SE over 3 further seeds (200 reps each) | `bootstrap, reps(200) seed(S): regress mpg weight` | 4.129322963672249e-08 | 4.129322963672249e-08 | — | 4.129322963672249e-08 | B/B | pass | no |
| bootstrap SE of regress (100 reps, seed 20241024) | `bootstrap, reps(100) seed(20241024) nodots: regress mpg weight` | 1.1548103805394348e-15 | 8.700151966062607e-09 | — | 8.700151966062607e-09 | A/B | fail | no |

## Domain: `tseries` (31 qualifying entries)

| Entry name | Stata command | param_rel | se_rel | scalar rel(s) >1e-11 (name: value) | Max diff | Tier (param/se) | Status | Diagnostic? |
|---|---|---|---|---|---|---|---|---|
| arch: GARCH(1,1) no longer inherits arch's default robust SE | `arch yg, arch(1) garch(1)` | 0.38534795462124927 | — | — | 0.38534795462124927 | E/NA | pass | **YES** |
| var: Granger causality, VAR(2) internal DOF factor (diagnostic) | `vargranger` | 0.017064846416384897 | — | — | 0.017064846416384897 | E/NA | pass | **YES** |
| var: VAR(2) e(Sigma): internal DOF factor (diagnostic) | `var y1 y2, lags(1/2)` | 0.01677852348993296 | — | — | 0.01677852348993296 | E/NA | pass | **YES** |
| var: Granger causality, VAR(1) internal DOF factor (diagnostic) | `vargranger` | 0.01013513513513398 | — | — | 0.01013513513513398 | E/NA | pass | **YES** |
| var: VAR(1) e(Sigma): internal DOF factor (diagnostic) | `var y1 y2, lags(1)` | 0.010033444816056707 | — | — | 0.010033444816056707 | E/NA | pass | **YES** |
| var: VAR(2) standard errors: internal DOF factor (diagnostic) | `var y1 y2, lags(1/2)` | 0.008424749950833565 | — | — | 0.008424749950833565 | D/NA | pass | **YES** |
| arima: ARIMA(1,0,0) sarima(0,0,1,4) | `arima y_s, arima(1,0,0) sarima(0,0,1,4)` | 0.005461044524630433 | 5.3059123654661124e-05 | ll: 1.4268686256031952e-09; aic: 1.4138375176697196e-09; bic: 1.3903234013255177e-09 | 0.005461044524630433 | D/C | fail | no |
| var: VAR(1) standard errors: internal DOF factor (diagnostic) | `var y1 y2, lags(1)` | 0.005029369687754869 | — | — | 0.005029369687754869 | D/NA | pass | **YES** |
| arima: ARIMA(1,0,0) with constant | `arima y_ar, arima(1,0,0)` | 0.002735324020059039 | 6.678050578344794e-05 | ll: 3.786558869670628e-10; aic: 3.7595691253842115e-10; bic: 3.7105898355384643e-10 | 0.002735324020059039 | D/C | fail | no |
| arima: ARIMA(1,1,1) with drift | `arima y_111, arima(1,1,1)` | 0.0013912554353138426 | 4.1879152872651106e-05 | ll: 1.4496325034104533e-09; aic: 1.4352847449265666e-09; bic: 1.4094736229691901e-09 | 0.0013912554353138426 | D/C | fail | no |
| arima: ARIMA(0,1,1) with drift | `arima y_rw, arima(0,1,1)` | 0.0006349658347605356 | 7.885008151113021e-05 | ll: 5.563330903009349e-10; aic: 5.525679199863619e-10; bic: 5.457342386070944e-10 | 0.0006349658347605356 | C/C | fail | no |
| arch: ARCH(1) only (GARCH term omitted) | `arch yg, arch(1)` | 0.00044328859726496005 | 0.00031654776702439515 | ll: 6.288321749017469e-10; aic: 6.26591743508998e-10; bic: 6.217219269637727e-10 | 0.00044328859726496005 | C/C | fail | no |
| arch: GARCH(1,1) | `arch yg, arch(1) garch(1)` | 0.00017802031554249074 | 0.0001510706149606697 | ll: 4.966854960515631e-10; aic: 4.942871439078973e-10; bic: 4.890950296274974e-10 | 0.00017802031554249074 | C/C | fail | no |
| arima: ARIMA(1,0,0) noconstant | `arima y_ar, arima(1,0,0) noconstant` | 1.9871421717617323e-05 | 5.949132579065025e-05 | ll: 1.489147876159563e-10; aic: 1.4820548397211207e-10; bic: 1.4690961804521978e-10 | 5.949132579065025e-05 | C/C | fail | no |
| vecrank: borderline pair, lags(2), trend(constant), max | `vecrank yb1 yb2, lags(2) trend(constant) max` | 1.0050971120919904e-05 | — | — | 1.0050971120919904e-05 | C/NA | pass | no |
| vecrank: borderline pair, lags(2), trend(constant), max / max-eigenvalue statistic | `vecrank yb1 yb2, lags(2) trend(constant) max` | 1.0050971120919904e-05 | — | — | 1.0050971120919904e-05 | C/NA | pass | no |
| vecrank: yc1/yc2, lags(2), trend(constant), max | `vecrank yc1 yc2, lags(2) trend(constant) max` | 7.79210572574997e-06 | — | — | 7.79210572574997e-06 | C/NA | pass | no |
| vecrank: yc1/yc2, lags(2), trend(constant), max / max-eigenvalue statistic | `vecrank yc1 yc2, lags(2) trend(constant) max` | 7.79210572574997e-06 | — | — | 7.79210572574997e-06 | C/NA | pass | no |
| vecrank: yc1/yc2, lags(1), trend(constant), max | `vecrank yc1 yc2, lags(1) trend(constant) max` | 5.430304835321199e-06 | — | — | 5.430304835321199e-06 | C/NA | pass | no |
| vecrank: yc1/yc2, lags(1), trend(constant), max / max-eigenvalue statistic | `vecrank yc1 yc2, lags(1) trend(constant) max` | 5.430304835321199e-06 | — | — | 5.430304835321199e-06 | C/NA | pass | no |
| var: varsoc lag-order criteria, FPE (scale-free, exact) | `varsoc y1 y2, maxlag(3)` | 2.296684944822417e-06 | — | — | 2.296684944822417e-06 | C/NA | pass | no |
| var: varsoc BIC after removing the scale offset | `varsoc y1 y2, maxlag(3)` | 8.467235872367817e-07 | — | — | 8.467235872367817e-07 | B/NA | pass | **YES** |
| var: varsoc AIC after removing the scale offset | `varsoc y1 y2, maxlag(3)` | 7.580930741716389e-07 | — | — | 7.580930741716389e-07 | B/NA | pass | **YES** |
| var: varsoc HQIC after removing the scale offset | `varsoc y1 y2, maxlag(3)` | 7.412151091387316e-07 | — | — | 7.412151091387316e-07 | B/NA | pass | **YES** |
| kpss: y_rw (H0: trend stationary), maxlag 5 | `kpss y_rw, maxlag(5)` | 8.243928308689937e-09 | — | — | 8.243928308689937e-09 | B/NA | pass | no |
| kpss: y_rw, notrend (H0: level stationary), maxlag 5 | `kpss y_rw, notrend maxlag(5)` | 6.739706505936537e-09 | — | — | 6.739706505936537e-09 | B/NA | pass | no |
| kpss: y_ar, notrend (H0: level stationary), maxlag 5 | `kpss y_ar, notrend maxlag(5)` | 6.096770127348566e-09 | — | — | 6.096770127348566e-09 | B/NA | pass | no |
| kpss: y_ar (H0: trend stationary), maxlag 5 | `kpss y_ar, maxlag(5)` | 4.497067600807757e-09 | — | — | 4.497067600807757e-09 | B/NA | pass | no |
| vec: rank(1) lags(2) trend(constant) [statsmodels 'co'] | `vec yc1 yc2, rank(1) lags(2) trend(constant)` | 3.0472528123056517e-10 | — | ll: 1.7516989609107235e-10 | 3.0472528123056517e-10 | A/NA | pass | no |
| vec: rank(1) lags(2) trend(rconstant) [statsmodels 'ci'] | `vec yc1 yc2, rank(1) lags(2) trend(rconstant)` | 1.4932923901669175e-10 | — | ll: 3.6532080776815066e-11 | 1.4932923901669175e-10 | A/NA | pass | no |
| vec: rank(1) lags(1) trend(constant) | `vec yc1 yc2, rank(1) lags(1) trend(constant)` | 4.210338337604795e-11 | — | ll: 2.754183193053191e-11 | 4.210338337604795e-11 | A/NA | pass | no |