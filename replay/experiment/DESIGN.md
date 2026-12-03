# The numerical experiment: design and predictions

This file states the design of the experiment of Section 7 and the predictions that were written before it was
run. `experiment_score.py`, which scores them, was written before the run as well. The predictions on
certification were derived from `margins.py`, which applies the certificates to the population matrices and draws
no sample.

A first version of the experiment, on the same populations and other seeds, compared turns with a fixed limit of
20 degrees. Its results were seen before this design was written. The predictions marked [informed] repeat what
that version showed; on the fresh seeds used here they are replications, not blind predictions.

## 1. What is computed

No turn limit is declared. Every angle is the value of an optimisation over the dated graph, with a visit cap of
two and the two leading ranks of every date.
- The least route cost c_j(k) from the founder to rank k of date j is the least turn limit at which the founder's
  name reaches that loading: the minimum over routes of the largest turn.
- At date j, eps*_j is the smaller of the two costs, attained at the rank k*_j, and eps**_j the larger. The window
  of date j is [eps*_j, eps**_j): at every limit in it the founder reaches k*_j and no other loading of that date.
  The window of the lineage is [max_j eps*_j, min_j eps**_j).
- For an intermediate loading z between a founder and a target, with through-threshold M_z and bypass threshold
  A_z, z is compulsory at exactly the limits in [M_z, A_z). At the least limit z is on every best history when
  M_z < A_z and on none when A_z < M_z.
- With regions, a statement is certified by the order of bounds: rank k is certified at date j when the upper
  bound on c_j(k) is below the lower bound on the other rank's cost, and then every limit between the two bounds
  certifies it; z is certified needed when the upper bound on M_z is below the lower bound on A_z, and certified
  not needed when the upper bound on A_z is below the lower bound on M_z. An edge between two resolved loadings
  (log-gaps above twice the radius) has bounds: sample turn minus and plus the two group bounds, clipped to
  [0, 90]; any other edge has bounds [0, 90].

## 2. Populations, grid, sampling

Part 1. Sigma_j = R(theta_j) diag(a_j, b_j, 1, ..., 1) R(theta_j)', j = 0, ..., T-1, a rotation in the plane of the
first two variables with theta_j = 5 j degrees. Patterns a and b have variances 6 + 2 cos(2 pi (j + 1/2)/P) and
6 - 2 cos(2 pi (j + 1/2)/P): they exchange order every P/2 dates, between dates and never at a date, with P = 8
(fast) or P = 20 (slow). N in (3, 10) variables; T in (10, 100) dates; m = 128 K recordings per date, K in
(10, 100, 1000); 2000 replications per cell. Recordings are centred Gaussian with known mean, independent across
dates; the matrix of a date is the second-moment matrix with divisor m, drawn exactly (Bartlett). Student arm:
recordings with 5 degrees of freedom and the same covariance, fast exchange, T = 10, K in (100, 1000), 500 and 200
replications.

Part 2. The five-date pair: the leading line at angles (0, a, 2a, a, 0) ("out and back") and (0, a, 0, a, 0)
("wobble"), a = 13.5 degrees, variances 8 and 4 over a flat bulk of variance 1; N in (3, 10); K in (10, 100,
1000); 2000 replications per cell.

Radii (`radii.py`, `radii.json`): the 0.95^(1/T) quantile of the Thompson pivot, from 10^6 draws.

## 3. Procedures (founder: the first sample loading of date 0)

1. RANK: rank 1 at every date.
2. END: the rank of date j whose loading is nearest to the founder's.
3. MATCH: adjacent assignment by total absolute overlap.
4. TRACE: the label k*_j, with its window.
5. TRACE-R: the certified label of section 1, with its certified window.
Truth: for 1 to 4, the sample loading nearest to pattern a's population line; for 5, pattern a's population rank.

Scores, part 1: for 1 to 4 the share of dates 1 to T-1 with a correct and with a wrong label, the same at the last
date, and the share of replications with every date correct; for TRACE also the mean of max_j eps*_j and of
min_j eps**_j, the share of replications with a non-empty lineage window, and, where at least 20 last-date labels
are wrong and 20 correct, the AUC of the last date's window width as a detector of the wrong labels; for TRACE-R
the share of dates with a certified label, the share of replications certified at every date, the mean certified
window at the last date, the frequency of the event that every region contains its population matrix, and the
false certificates (a certified label that is not pattern a's population rank) on and off that event.

Part 2: five summaries (the four adjacent turns and the endpoint turn of the leading sample loadings), each with
its AUC between the two populations, and an oracle classifier on their joint value that knows a; from the sample
matrices the least route cost and whether the order of M_z and A_z, for z the leading loading of the second date,
is the population's (M_z < A_z in "out and back", A_z < M_z in "wobble"); from the regions, whether that order is
certified, false certificates, and the mean bounds on the least route cost.

## 4. Predictions

Margin rule. `margins.json` gives, for each cell, the margin of the certificate on the population matrices (part
1: at the worst date). Where the margin exceeds +5 degrees the prediction is "certified at every date (part 2:
order certified) in at least 0.90 of replications"; where it is below -5 degrees, "in at most 0.05"; in between,
no prediction.
- V1. The event's frequency is between 0.93 and 0.97 in each of the 36 Gaussian cells. [informed]
- V2. No false certificate on the event in any cell.
- V3. Part 1 by the margin rule: at least 0.90 in the ten cells fast N = 3 with K = 100 and 1000, fast N = 10
  with K = 1000, and slow with K = 1000; at most 0.05 in the thirteen cells with K = 10, slow with K = 100, and
  fast N = 10, T = 100, K = 100; no prediction for fast N = 10, T = 10, K = 100 (margin +0.6).
- V4. Part 2 by the margin rule: at least 0.90 in the four cells with K = 1000; at most 0.05 in the four with
  K = 10 and the two with N = 10, K = 100; no prediction for N = 3, K = 100 (margin -2.0).
- V5. TRACE is wrong at no more than 0.002 of dates in the twenty cells that are fast or have K >= 100. Slow,
  K = 10: wrong at the last date in 0.003 to 0.03 of replications for T = 10 and 0.05 to 0.16 for T = 100.
  [informed]
- V6. MATCH is wrong at no more than 0.01 of dates in those twenty cells. Slow, K = 10: wrong at the last date in
  at least 0.03 of replications for T = 10 and at least 0.30 for T = 100. [informed]
- V7. In the four slow cells with K = 10, TRACE is wrong at the last date less often than MATCH. [informed]
- V8. Slow, K = 10, T = 100 (both N): the last date's window is narrower for wrong labels than for correct ones,
  AUC at least 0.65.
- V9. END, T = 100, K >= 100: correct at between 0.44 and 0.54 of dates.
- V10. RANK is wrong at the share of dates at which pattern a's population rank is 2, within 0.02, for K >= 100.
- V11. The mean of max_j eps*_j (5 degrees in the population) falls as K grows in each of the eight (arm, N, T),
  and at K = 1000 is below 12 degrees in the fast arm and below 15 in the slow arm.
- W1. Each of the five summaries has an AUC between 0.47 and 0.53 in all six (N, K) cells. [informed]
- W2. The oracle classifier's accuracy is between 0.70 and 0.82 in all six cells, and at K = 1000 within 0.05 of
  its value at K = 10. [informed]
- W3. The order of the sample M_z and A_z is the population's in at least 0.95 of replications at K = 10 and at
  least 0.999 at K = 100 and 1000, for both populations and both N.
- C1. Student arm: the event's frequency is at most 0.80 in each of the four cells. [informed]

## 5. Files

`mc_core.py`, `radii.py` and `radii.json`, `margins.py` and `margins.json`, `experiment_run.py` and its outputs
`experiment_results.json` and `experiment_part2_summaries.npz`, `experiment_score.py` and its outputs
`experiment_scores.json` and `experiment_tables.md`. NumPy only.


## Correction of 3 December 2026 (after the run; the design above is unchanged)

V8 compares the last date's window for wrong labels and for correct ones. The first scoring took as its second
group every replication that was not wrong, which included the replications with no label (a tie of the two least
route costs, window of width zero). `experiment_run.py` now takes the correct labels only and keeps the first value
as `last_window_auc_with_ties`. Two values change, both upwards, in the cells with slow exchange, T = 100 and
K = 10: 0.846 to 0.860 (N = 3) and 0.832 to 0.851 (N = 10). No other stored field changes, and V8 held under both
scorings. An independent audit found the error.
