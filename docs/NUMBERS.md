# Every computed number of the paper

Each number printed in the paper, its Supplement, Supplement B and the Treasury application is computed by a script of `replay/` and collected by `replay/numbers_v9.py` in `numbers_v9.tex`. This table is that registry: the key, the value as printed, and the script and quantity it comes from. `python main.py` checks that the scripts still give these values.

| Key | Value | Source |
|---|---|---|
| `crShare` | 72 | crossing13: PC1 share at visit 1 [near] |
| `crOrigShare` | 20 | crossing13: followed loading share at visit 13 [near] |
| `crThird` | 8 | crossing13: rank-3 share, every visit [near] |
| `crAngNew` | 89 | crossing13: 7:1 to 8:1 [near] |
| `crAngOld` | 1 | crossing13: 7:1 to 8:2 [near] |
| `crTurnA` | 12 | crossing13: turn 11:2 to 12:2 [near] |
| `crTurnB` | 14 | crossing13: turn 12:2 to 13:2 [near] |
| `crTurnEarly` | 1 | crossing13: turn per visit, visits 1 to 11 [near] |
| `crShortcut` | 26 | crossing13: turn 11:2 to 13:2 [near] |
| `crB` | 14 | crossing13: B(1:1, 13:2) [near] |
| `crEndTrue` | 36 | crossing13: 1:1 to 13:2 directly [near] |
| `crEndRank` | 54 | crossing13: 1:1 to 13:1 directly [near] |
| `crEligible` | 207 | crossing13: eligible edges, visit cap 2 |
| `crAdmissible` | 67 | crossing13 and datadriven: admissible edges, the same at every limit in [14, 26) |
| `crBypass` | 26 | crossing13: A of 12:2 [near] |
| `crET` | 14.00000000000232 | crossing13 --eigentrail: EigenTrail 0.3.0 point-mode bottleneck to 13:2 |
| `rotPhi` | 8 | crossing13: rotation of visit 11 [near] |
| `rotIn` | 9 | crossing13 rotated: turn 10:2 to 11:2 [near] |
| `rotMid` | 4 | crossing13 rotated: turn 11:2 to 12:2 [near] |
| `rotBypass` | 18 | crossing13 rotated: turn 11:2 to 13:2 = A of 12:2 [near] |
| `rotWinLo` | 6 | crossing13: optional window, lower end (analytic, checked on a grid) [near] |
| `rotWinHi` | 19 | crossing13: optional window, upper end [near] |
| `matchLo` | -33 | crossing13: matching unchanged, lower end (open) [near] |
| `matchHi` | 44 | crossing13: matching unchanged, upper end (open) [near] |
| `tsBlocks` | 13 | term_structure: number of three-year blocks |
| `tsB` | 27.9 | term_structure: B(1952-54:1, 1988-90:1), visit cap 2 [near] |
| `tsDirect` | 18.9 | term_structure: direct turn, first to last block [near] |
| `tsCut` | 24.3 | term_structure: least turn leaving the set reached within 20 deg [down] |
| `tsAfiftyeight` | 40.0 | term_structure: A of 1958-60:1 [near] |
| `tsAsixtyfour` | 37.9 | term_structure: A of 1964-66:1 [near] |
| `tsMsixtyone` | 37.9 | term_structure: M of 1961-63:1 [near] |
| `tsUpper` | 37.89 | term_structure: upper end of the interval with two compulsory blocks and one absent (inward) [down] |
| `tsUpperExact` | 37.8996 | term_structure: A of 1964-66 = M of 1961-63 [near] |
| `tsUpperUp` | 37.90 | term_structure: from this limit on 1964-66 is avoidable (inward lower end) [up] |
| `tsBlo` | 27.86 | term_structure: B as the lower end of a guaranteed range (inward) [up] |
| `tsBtwo` | 27.86 | term_structure: B(f,y), two decimals [near] |
| `tsDirectTwo` | 18.86 | term_structure: direct turn, two decimals [near] |
| `tsJumpIn` | 24.4 | term_structure: adjacent turn 1958-60 to 1961-63 [near] |
| `tsJumpOut` | 46.4 | term_structure: adjacent turn 1961-63 to 1964-66 [near] |
| `tsShareLo` | 62.5 | term_structure: smallest PC1 share [near] |
| `tsShareHi` | 91.1 | term_structure: largest PC1 share [near] |
| `tsOneMonth` | 0.69 | term_structure: 1-month weight, 1961-63 first loading [near] |
| `tsReachFiftyeight` | 8.6 | term_structure: B to 1958-60:1 [near] |
| `tsReachFiftyfive` | 15.3 | term_structure: B to 1955-57:1 [near] |
| `tsGapLo` | 2.8 | term_structure: smallest ratio of the first two eigenvalues [down] |
| `tsLthreeB` | 15.4 | term_structure: B, visit cap 3 [near] |
| `tsLoneB` | 46.4 | term_structure: B, visit cap 1 [near] |
| `tsBillsB` | 16.5 | term_structure: B, bills only [near] |
| `tsTwentyfourB` | 16.9 | term_structure: B, 24-month blocks, visit cap 2 [near] |
| `tsTwentyfourLthreeB` | 14.7 | term_structure: B, 24-month blocks, visit cap 3 [near] |
| `tsTwoDirect` | 23.05 | term_structure: direct turn, 24-month blocks [near] |
| `tsTwoBtwo` | 16.95 | term_structure: B, 24-month blocks, visit cap 2, two decimals [near] |
| `tsET` | 27.856565 | term_structure --eigentrail: EigenTrail 0.3.0 point-mode bottleneck |
| `tdUpper` | 19.135664 | tendate_eigentrail: upper bottleneck to 10:1, lag cap 2, rounded up |
| `tdLower` | 9.714397 | tendate_eigentrail: lower bottleneck, rounded down |
| `tdBound` | 9.568 | half of tdUpper: group bound at log-gap log 2, rho = 0.1 |
| `tdDirLo` | 37.71 | tendate_eigentrail: direct comparison, lower end |
| `tdDirHi` | 46.29 | tendate_eigentrail: direct comparison, upper end |
| `tdPCtwoLo` | 57.71 | tendate_eigentrail: 10:2 line_only lower |
| `tdPCtwoHi` | 66.29 | tendate_eigentrail: 10:2 line_only upper |
| `ttStep` | 18 | two_terminals: turn per date |
| `ttCapThree` | 36 | two_terminals: B(f, 6:2) at visit cap 3 |
| `flLineBefore` | 36 | tailflip13: followed line at visit 13, original [near] |
| `flLineAfter` | 8 | tailflip13: followed line at visit 13, reflected [near] |
| `flLineTwelve` | 22 | tailflip13: followed line at visit 12 [near] |
| `flSkip` | 2 | tailflip13: turn 11:2 to 13:2 after the reflection [near] |
| `flB` | 2 | tailflip13: B(1:1, 13:2) after the reflection [near] |
| `flDirect` | 8 | tailflip13: direct turn 1:1 to 13:2 after the reflection [near] |
| `flBypass` | 2 | tailflip13: A of 12:2 after the reflection [near] |
| `flElevenM` | 2 | tailflip13: M of 11:2 after the reflection [near] |
| `flElevenA` | 14 | tailflip13: A of 11:2 after the reflection [near] |
| `unSep` | 0.0653 | uncertain13: rho_sep, half the least log-gap (bounds a range of rho: inward) [down] |
| `unRhoC` | 0.0249 | uncertain13: certified compulsory at 20 deg for every rho up to this (inward) [down] |
| `unRhoA` | 0.0444 | uncertain13: radius at which the lower bound on A of 12:2 reaches 20 deg (approximate) [near] |
| `unRhoAin` | 0.0443 | uncertain13: the lower bound on A of 12:2 exceeds 20 deg for every rho up to this (inward) [down] |
| `unMlo` | 11.68 | uncertain13: rho 0.02, lower bound on M of 12:2 (enclosure) [down] |
| `unMhi` | 16.32 | uncertain13: rho 0.02, upper bound on M of 12:2 (enclosure) [up] |
| `unAlo` | 23.38 | uncertain13: rho 0.02, lower bound on A of 12:2 (enclosure) [down] |
| `unAhi` | 28.62 | uncertain13: rho 0.02, upper bound on A of 12:2 (enclosure) [up] |
| `unCertLo` | 16.32 | uncertain13: certified compulsory from M+ (inward) [up] |
| `unCertHi` | 23.38 | uncertain13: certified compulsory below A- (inward) [down] |
| `unOptHi` | 16.40 | uncertain13: rho 0.02, certified optional from this limit on (inward) [up] |
| `unSampleN` | 200 | uncertain13: sequences sampled per radius |
| `faTreasuryWidth` | $2\times10^{-5}$ | family_from_eigentrail: widest point-mode enclosure, Treasury (degrees) |
| `faCond` | $3.6\times10^{6}$ | family_from_eigentrail: largest condition number of a Treasury block |
| `faResid` | $10^{-13}$ | family_from_eigentrail: residual bound on the rank-1 eigenvectors, Treasury (bound) |
| `faAgree` | $10^{-11}$ | family_from_eigentrail: largest difference, crossing, reflection, two terminals (bound) |
| `geTsLeast` | 83.88 | geometry: least length of a route of cost at most B, Treasury (a lower bound on every such length) [down] |
| `geTsSteps` | 6 | geometry: its steps |
| `geCrLeast` | 36 | geometry: least length of a history of least cost, crossing (same admissible graph on [14, 26)) [near] |
| `geDH` | 0.131 | geometry: shape distance, visits 7 and 8 [near] |
| `geMarginSeven` | $1.9\times10^{-5}$ | geometry: margin m, ranks 1-2, visits 7 to 8 (lower end of an enclosure) [down] |
| `geGapSeven` | 0.0023 | geometry: least log-gap on the geodesic, visits 7 to 8 (upper end) [up] |
| `geMarginOther` | 0.130 | geometry: least margin at the other steps (a lower bound) [down] |
| `geGapNeeded` | 0.0841 | geometry: gap needed for an 89 deg turn on a shortest path (an upper bound) [up] |
| `geBaseThree` | 6.0 | geometry: base rate, p = 3, 20 deg (percent) [near] |
| `geBaseTen` | $1.7\times10^{-5}$ | geometry: base rate, p = 10, 20 deg |
| `geBaseTsDirect` | $1.0\times10^{-5}$ | geometry: base rate, p = 10, at the Treasury direct turn |
| `unSampleChecks` | 6,600 | uncertain13: certified verdicts checked at rho 0.02 |
| `pcFlipN` | 2,000 | proposition_checks: reflection, random sequences |
| `pcFlipWorst` | $4\times10^{-11}$ | proposition_checks: largest change of an overlap that Proposition 4 keeps (an upper bound) [up] |
| `pcFlipMoved` | 1,190 | proposition_checks: sequences with a spanning turn changed by more than 1 deg |
| `pcFlipMatch` | 1,204 | proposition_checks: sequences for which matching was compared |
| `pcFlipCapOne` | 1,490 | proposition_checks: sequences for which visit-cap-one thresholds were compared |
| `pcBoundsN` | 2,000 | proposition_checks: bounds, random graphs |
| `pcBoundsCert` | 71,612 | proposition_checks: certified verdicts checked |
| `pcBoundsRef` | 235,120 | proposition_checks: refuted verdicts checked |
| `pcLengthN` | 500 | proposition_checks: length, random graphs |
| `pcBetweenN` | 2,000 | proposition_checks: between dates, random pairs |
| `pcBetweenPaths` | 500 | proposition_checks: between dates, random paths |
| `pcBetweenRatio` | 0.98 | proposition_checks: largest turn over the bound of (d) [up] |
| `sgBefore` | 0.8988 | signed13: \|R_11 R_12\| followed entry, crossing (cos 26) [near] |
| `sgAfter` | 0.9994 | signed13: the same after the reflection (cos 2) [near] |
| `brkLthree` | 0.10 | break1985: change of B, visit cap 3 [near] |
| `brkTwo` | 0.16 | break1985: change of B, two-year blocks, visit cap 2 [near] |
| `brkMax` | 0.16 | break1985: largest change of B (an upper bound) [up] |
| `ccGroupN` | 11,064 | carried_checks: lines checked against the group bound |
| `ccGroupRatio` | 0.84 | carried_checks: largest angle over the group bound [up] |
| `ccConeRatio` | 0.997 | carried_checks: largest angle over theta* [up] |
| `ccKS` | 0.013 | carried_checks: two-sample KS statistic, pivot [up] |
| `ccKScrit` | 0.039 | carried_checks: its 0.001 critical value [down] |
| `ccWitness` | 0.0849 | carried_checks: seven dates, largest Thompson distance (bound) [up] |
| `ccLimitFar` | 1.05 | carried_checks: 2/(1+exp(-rho)) at rho = 0.1 [near] |
| `unRhoStar` | 0.02493 | uncertain13: rho_*, upper bound on M of 12:2 reaches 20 deg (approximate) [near] |
| `idSpan` | 24 | crossing13 and tailflip13: A of 12:2, crossing minus reflection (lower bound) [down] |
| `idHalf` | 12 | crossing13 and tailflip13: half of it, the least worst-case error (lower bound) [down] |
| `edElevenOne` | 64 | edges13: turn 11:1 to 13:2 (spans visit 12) [near] |
| `edElevenThree` | 90 | edges13: turn 11:3 to 13:2 (spans visit 12) [near] |
| `edTwelveOther` | 76 | edges13: least turn into 13:2 from another loading of visit 12 (lower bound) [down] |
| `unFiveRows` | 33 | uncertain13: interior loadings of the crossing |
| `unFiveRefuted` | 22 | uncertain13: rho 0.05, loadings whose compulsory and optional classes are refuted at 20 deg |
| `unFiveTwoThree` | 84.94 | uncertain13: rho 0.05, lower bound on the through-threshold of 2:3 (a lower bound) [down] |
| `ddWinHi` | 64 | datadriven: crossing, upper end of the window of the lineage, visit cap 2 [near] |
| `ddWinWidth` | 50 | datadriven: crossing, width of the window of the lineage [near] |
| `ddWinHiOne` | 76 | datadriven: crossing, upper end of the window, visit cap 1 [near] |
| `ddWinHiThree` | 63 | datadriven: crossing, upper end of the window, visit cap 3 [near] |
| `ddMargin` | 12 | datadriven: crossing, A - M of 12:2 [near] |
| `ddSkipEarly` | 2 | datadriven: crossing, turn 9:2 to 11:2 [near] |
| `ddSkipLo` | 2 | crossing13: \|turn 11:2-12:2 minus turn 12:2-13:2\|, lower end of the skip interval [near] |
| `ddRotMargin` | 4 | datadriven: crossing rotated by 8 deg, A - M of 12:2 [near] |
| `fvA` | 13.5 | datadriven: the five-date pair, a (as in the experiment) |
| `ddRhoOrder` | 0.0276 | datadriven_regions: radius at which M+ of 12:2 meets A- (approximate) [near] |
| `ddRhoOrderIn` | 0.0275 | datadriven_regions: M+ < A- for every rho up to this (inward) [down] |
| `ddRhoOrderAngle` | 22.4 | datadriven_regions: the two bounds where they meet [near] |
| `ddMRise` | 8.4 | datadriven_regions: rise of M+ of 12:2 from rho = 0 to rho_order [near] |
| `ddAFall` | 3.6 | datadriven_regions: fall of A- of 12:2 from rho = 0 to rho_order [near] |
| `geGapFirst` | 1.28 | datadriven: exterior log-gap of the followed loading, visit 1 [near] |
| `geGapTie` | 0.13 | datadriven: the same at visits 7 and 8 [near] |
| `geStretchRatio` | 10 | datadriven: ratio of 1/(2 sinh(g/2)) at visits 7-8 and at visit 1 [down] |
| `geBaseCrB` | 3.0 | datadriven: chance benchmark, p = 3, 14 deg (percent) [near] |
| `geBaseCrBTen` | $7.5\times10^{-7}$ | datadriven: chance benchmark, p = 10, 14 deg |
| `ddTsWinHi` | 50.96 | datadriven: Treasury, upper end of the window of the lineage (inward) [down] |
| `ddTsSixtyone` | 24.4 | datadriven: Treasury, least route cost of 1961-63:1 [near] |
| `mcRules` | 22 | experiment_scores: prediction rules, all held |
| `mcReps` | 73,400 | experiment_results: replications in all cells |
| `mcGapFast` | 0.26 | experiment design: closest log-gap of the two patterns, fast exchange [near] |
| `mcGapSlow` | 0.10 | experiment design: closest log-gap of the two patterns, slow exchange [near] |
| `mcRadLo` | 0.014 | radii: smallest calibrated radius of part 1 [down] |
| `mcRadHi` | 0.26 | radii: largest calibrated radius of part 1 [up] |
| `mcCovLo` | 0.939 | experiment: least frequency of the joint event, 36 Gaussian cells [down] |
| `mcCovHi` | 0.960 | experiment: largest frequency of the joint event [up] |
| `mcCertHiMin` | 0.995 | experiment: least share certified at every date, K = 1000 (a lower bound) [down] |
| `mcCwFastLo` | 12.6 | experiment: mean certified window at the last date, lower end [near] |
| `mcCwFastHi` | 74.1 | experiment: mean certified window at the last date, upper end [near] |
| `mcCwSlowLo` | 34.1 | experiment: mean certified window at the last date, lower end [near] |
| `mcCwSlowHi` | 45.0 | experiment: mean certified window at the last date, upper end [near] |
| `mcCertMidThree` | 0.997 | experiment: least share certified at every date, fast, p = 3, K = 100 (a lower bound) [down] |
| `mcCertMidFrac` | 0.255 | experiment: certified at every date, fast, p = 10, T = 10, K = 100 |
| `mcMatchTenLo` | 0.064 | experiment: matching wrong at the last date, slow, K = 10, p = 3 |
| `mcMatchTenHi` | 0.080 | experiment: the same, p = 10 |
| `mcTraceTenLo` | 0.012 | experiment: carried loading wrong at the last date, slow, K = 10, p = 3 |
| `mcTraceTenHi` | 0.015 | experiment: the same, p = 10 |
| `mcEmptyTenLo` | 0.033 | experiment: empty window of the lineage, slow, K = 10, p = 3 |
| `mcEmptyTenHi` | 0.034 | experiment: the same, p = 10 |
| `mcAucTenLo` | 0.987 | experiment: AUC of the last window width, wrong against correct labels, slow, K = 10, p = 3 [near] |
| `mcAucTenHi` | 0.983 | experiment: the same, p = 10 [near] |
| `mcMatchHunLo` | 0.402 | experiment: matching wrong at the last date, slow, K = 10, p = 3 |
| `mcMatchHunHi` | 0.424 | experiment: the same, p = 10 |
| `mcTraceHunLo` | 0.103 | experiment: carried loading wrong at the last date, slow, K = 10, p = 3 |
| `mcTraceHunHi` | 0.093 | experiment: the same, p = 10 |
| `mcEmptyHunLo` | 0.370 | experiment: empty window of the lineage, slow, K = 10, p = 3 |
| `mcEmptyHunHi` | 0.382 | experiment: the same, p = 10 |
| `mcAucHunLo` | 0.860 | experiment: AUC of the last window width, wrong against correct labels, slow, K = 10, p = 3 [near] |
| `mcAucHunHi` | 0.851 | experiment: the same, p = 10 [near] |
| `mcAucHunLoTies` | 0.846 | experiment: the AUC as first computed, ties counted with the correct labels, slow, K = 10, T = 100, p = 3 [near] |
| `mcAucHunHiTies` | 0.832 | experiment: the same, p = 10 [near] |
| `mcTieHunLo` | 0.015 | experiment: no label at the last date (tie of the two least costs), slow, K = 10, T = 100, p = 3 |
| `mcTieHunHi` | 0.020 | experiment: the same, p = 10 |
| `mcCertDatesLowMax` | 0.102 | experiment: largest share of later dates certified with 1280 recordings (slow, p = 3, T = 10: 1831 of 18000) [up] |
| `mcAucDev` | 0.016 | experiment: largest \|AUC - 1/2\| of the five summaries (an upper bound) [up] |
| `mcOracleLo` | 0.757 | experiment: least accuracy of the oracle classifier [down] |
| `mcOracleHi` | 0.771 | experiment: largest accuracy of the oracle classifier [up] |
| `mcOrderTen` | 0.997 | experiment: order of the sample thresholds is the population order, K = 10 (a lower bound) [down] |
| `mcStudentHi` | 0.006 | experiment: largest frequency of the event, Student arm (an upper bound) [up] |
| `gbTies` | 634 | geometry_bridge: paths with a tie inside the block |
| `gbFlowRatio` | 0.99 | geometry_bridge: largest turn over bound, segments and flows (an upper bound) [up] |
| `gbBallRatio` | 0.96 | geometry_bridge: largest ratio, ball form (an upper bound) [up] |
| `gbTwoRatio` | 0.85 | geometry_bridge: largest ratio, two-point form (an upper bound) [up] |
| `mcRulesInformed` | Eleven | experiment: scored rules informed by the first version (seven of the fifteen predictions) |
