# Supplement B to "Carrying a principal component forward: eigentrails through dated covariance matrices"

Gabriel L. S. Bontemps

Sections, propositions, figures and tables without a prefix refer to the main text; the prefix S refers to the Supplement, the prefix B to this document and the prefix T to the companion note on Treasury yields. It holds what the Supplement’s proofs do not need: the numerical checks of the results (Section B1), the full tables of the numerical experiment (Section B2), the cross-check with EigenTrail (Section B3), how to run the paper’s scripts (Section B4) and the audit of the numbers (Section B5). This document is kept in the paper’s repository, <https://github.com/TrompetteMarine/trace-paper>, with the scripts it describes.

## B1. Numerical checks

### B1.1. Results of the main text

`replay/proposition_checks.py` tests each statement on random instances with fixed seeds, with code written independently of the paper’s other scripts.

- Proposition 6: $2{,}000$ random sequences ($T$ from 3 to 8, $p$ from 2 to 6, a quarter with a repeated eigenvalue at the reflected date and an arbitrary orthonormal basis of its eigenspace). The largest change of an overlap that the proposition says is unchanged is at most $4\times10^{-11}$; a turn that spans the reflected date changes by more than $1^\circ$ in $1{,}190$ of them; adjacent matching is identical in all $1{,}204$ sequences tested and the thresholds at visit cap one in all $1{,}490$.

- Proposition 7: $2{,}000$ random graphs ($T$ from 3 to 7, one to three labels per date, visit caps one to three) with random bounds, $32$ sequences of turns inside the bounds per graph (the two extreme ones included) and seven turn limits: no threshold outside its bracket, no violation of the Lipschitz property or of the width bound, and no exact class contradicting one of the $71{,}612$ certified or $235{,}120$ refuted verdicts.

- Route length: $500$ random graphs with random lines; every route satisfies the two inequalities, and the forward pass gives the least length found by listing every route, at four limits.

- Proposition S2: $2{,}000$ random pairs ($p$ from 2 to 6) and $500$ random paths made of three to five shortest segments; no violation of (a) to (d), and the turn along a path reaches at most $0.98$ of the bound of (d).

- Chance agreement: the formula agrees with the quadrature of the density to $10^{-10}$, and with $10^6$ Monte Carlo draws for $p=2,3,5$ to within four standard errors.

- Proposition S1: `replay/signed13.py` checks (a) for $200$ random sign choices of every frame of the crossing, and (b) for the reflection of Section 5.3 (Supplement S5).

##### Least costs and thresholds (Supplement S2.1)

`replay/bypass_check.py` draws $400$ random dated graphs with one to three labels per date, visit caps one to three and turns that include ties, and checks by enumerating every route that $M_z$ is the least cost through $z$, that the formula of Proposition 4 equals the least cost after deleting $z$, that $\min(M_z,A_z)=B(f,y)$, the four classes at seven turn limits, and the exclusion cut. All five hold on all $2405$ interior labels.

### B1.2. Regions, the limit at a near tie and the bridge

`replay/carried_checks.py` tests the results of this section on random instances with a fixed seed. Over $11{,}064$ lines of matrices drawn in regions about random $4\times4$ matrices, half of them on the boundary of the region, the largest angle is at most $0.84$ of the group bound. Over $6{,}000$ boundary draws in planar regions the largest leading-line angle is at most $0.997$ of $\theta^{\ast}$, and the extreme point of the proof of Theorem S3 attains $\theta^{\ast}$ to $10^{-13}$ radians. For the pivot, the Thompson distances of $5{,}000$ Gaussian samples of size $40$ in dimension $4$ under two different covariances have a two-sample Kolmogorov–Smirnov statistic of at most $0.013$, below the $0.001$ critical value $0.039$. The seven-date witness is checked as stated, including a simple leading eigenvalue at every date of both sequences, and so are the two lens facts.

##### The bridge (Supplement S3.5)

`replay/geometry_bridge.py` compares the turn of a block’s eigenspace with the bound of the path form on $3000$ paths, for blocks of one to three ranks, with the length of a path measured by the sum of the shape distances over a fine subdivision, which is at most the shape length (Lemma S9), so that the comparison is at least as strict as the theorem: $1500$ concatenations of three to five shortest paths, $1000$ paths $t\mapsto e^{tK}Ae^{tK^{\top}}$ and $500$ rotations in the plane of two eigenvectors, $634$ of them with a tie inside the block. No turn exceeds its bound; the largest ratio of turn to bound is $0.99$ off the rotations and $1$ on them. On $3000$ pairs each, form (a) and form (b) hold with largest ratios $0.96$ and $0.85$. The script also checks the sharpness example, the conversion of operator-norm radii, the inequalities among the three distances, the Fisher information against simulation, and Lemma S10.

## B2. Tables of the numerical experiment

The design of the experiment and its predictions with their outcomes are in Supplement S7. The three tables below give the results cell by cell.

**Table B1.** Part 1, the labels: share of dates $1$ to $T-1$ with a wrong label and, in brackets, share of replications with a wrong label at the last date. The last four rows are the Student arm.

| exchange      | $p$ | $T$ | $n$     | RANK          | END           | MATCH         | TRACE         |
|:--------------|:----|:----|:--------|:--------------|:--------------|:--------------|:--------------|
| fast          | 3   | 10  | 1,280   | 0.444 (0.000) | 0.066 (0.503) | 0.001 (0.001) | 0.000 (0.000) |
| fast          | 3   | 10  | 12,800  | 0.444 (0.000) | 0.056 (0.502) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 3   | 10  | 128,000 | 0.444 (0.000) | 0.055 (0.492) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 3   | 100 | 1,280   | 0.505 (1.000) | 0.535 (0.495) | 0.001 (0.001) | 0.000 (0.000) |
| fast          | 3   | 100 | 12,800  | 0.505 (1.000) | 0.545 (0.504) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 3   | 100 | 128,000 | 0.505 (1.000) | 0.546 (0.493) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 10  | 10  | 1,280   | 0.444 (0.000) | 0.066 (0.496) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 10  | 10  | 12,800  | 0.444 (0.000) | 0.055 (0.494) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 10  | 10  | 128,000 | 0.444 (0.000) | 0.057 (0.510) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 10  | 100 | 1,280   | 0.505 (1.000) | 0.536 (0.500) | 0.001 (0.001) | 0.000 (0.000) |
| fast          | 10  | 100 | 12,800  | 0.505 (1.000) | 0.545 (0.505) | 0.000 (0.000) | 0.000 (0.000) |
| fast          | 10  | 100 | 128,000 | 0.505 (1.000) | 0.545 (0.518) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 3   | 10  | 1,280   | 0.555 (1.000) | 0.082 (0.494) | 0.035 (0.064) | 0.010 (0.012) |
| slow          | 3   | 10  | 12,800  | 0.556 (1.000) | 0.055 (0.491) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 3   | 10  | 128,000 | 0.556 (1.000) | 0.058 (0.520) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 3   | 100 | 1,280   | 0.505 (0.000) | 0.543 (0.524) | 0.251 (0.402) | 0.060 (0.103) |
| slow          | 3   | 100 | 12,800  | 0.505 (0.000) | 0.549 (0.492) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 3   | 100 | 128,000 | 0.505 (0.000) | 0.545 (0.492) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 10  | 10  | 1,280   | 0.556 (1.000) | 0.086 (0.499) | 0.045 (0.080) | 0.011 (0.015) |
| slow          | 10  | 10  | 12,800  | 0.556 (1.000) | 0.056 (0.501) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 10  | 10  | 128,000 | 0.556 (1.000) | 0.055 (0.492) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 10  | 100 | 1,280   | 0.505 (0.000) | 0.543 (0.506) | 0.253 (0.424) | 0.055 (0.093) |
| slow          | 10  | 100 | 12,800  | 0.505 (0.000) | 0.549 (0.512) | 0.000 (0.000) | 0.000 (0.000) |
| slow          | 10  | 100 | 128,000 | 0.505 (0.000) | 0.546 (0.527) | 0.000 (0.000) | 0.000 (0.000) |
| fast, Student | 3   | 10  | 12,800  | 0.444 (0.000) | 0.055 (0.490) | 0.000 (0.000) | 0.000 (0.000) |
| fast, Student | 3   | 10  | 128,000 | 0.444 (0.000) | 0.058 (0.520) | 0.000 (0.000) | 0.000 (0.000) |
| fast, Student | 10  | 10  | 12,800  | 0.444 (0.000) | 0.058 (0.514) | 0.000 (0.000) | 0.000 (0.000) |
| fast, Student | 10  | 10  | 128,000 | 0.444 (0.000) | 0.056 (0.505) | 0.000 (0.000) | 0.000 (0.000) |

**Table B2.** Part 1, the regions: frequency of the event that every region contains its population matrix; share of dates with a certified label; share of replications certified at every date; mean certified window at the last date, in degrees; and the margin of the certificate on the population matrices, in degrees, from which the prediction was made. No certificate was false in any cell.

| exchange      | $p$ | $T$ | $n$     | event | dates | every date | window, last date | margin |
|:--------------|:----|:----|:--------|:------|:------|:-----------|:------------------|:-------|
| fast          | 3   | 10  | 1,280   | 0.947 | 0.000 | 0.000      | –                 | -90.0  |
| fast          | 3   | 10  | 12,800  | 0.948 | 1.000 | 1.000      | $[27.6,\,56.6)$   | 31.5   |
| fast          | 3   | 10  | 128,000 | 0.944 | 1.000 | 1.000      | $[12.6,\,74.1)$   | 63.1   |
| fast          | 3   | 100 | 1,280   | 0.955 | 0.000 | 0.000      | –                 | -90.0  |
| fast          | 3   | 100 | 12,800  | 0.952 | 1.000 | 0.998      | $[33.7,\,46.4)$   | 22.7   |
| fast          | 3   | 100 | 128,000 | 0.952 | 1.000 | 1.000      | $[15.0,\,72.6)$   | 61.0   |
| fast          | 10  | 10  | 1,280   | 0.950 | 0.000 | 0.000      | –                 | -90.0  |
| fast          | 10  | 10  | 12,800  | 0.947 | 0.528 | 0.255      | $[38.1,\,41.1)$   | 0.6    |
| fast          | 10  | 10  | 128,000 | 0.954 | 1.000 | 1.000      | $[16.4,\,71.5)$   | 56.6   |
| fast          | 10  | 100 | 1,280   | 0.950 | 0.000 | 0.000      | –                 | -90.0  |
| fast          | 10  | 100 | 12,800  | 0.948 | 0.013 | 0.000      | –                 | -9.9   |
| fast          | 10  | 100 | 128,000 | 0.946 | 1.000 | 1.000      | $[18.7,\,70.0)$   | 54.7   |
| slow          | 3   | 10  | 1,280   | 0.952 | 0.102 | 0.000      | –                 | -90.0  |
| slow          | 3   | 10  | 12,800  | 0.950 | 0.336 | 0.000      | –                 | -75.9  |
| slow          | 3   | 10  | 128,000 | 0.950 | 1.000 | 1.000      | $[21.7,\,65.0)$   | 43.3   |
| slow          | 3   | 100 | 1,280   | 0.952 | 0.002 | 0.000      | –                 | -90.0  |
| slow          | 3   | 100 | 12,800  | 0.953 | 0.030 | 0.000      | –                 | -90.0  |
| slow          | 3   | 100 | 128,000 | 0.949 | 1.000 | 1.000      | $[26.1,\,58.3)$   | 37.2   |
| slow          | 10  | 10  | 1,280   | 0.952 | 0.000 | 0.000      | –                 | -90.0  |
| slow          | 10  | 10  | 12,800  | 0.953 | 0.333 | 0.000      | –                 | -90.0  |
| slow          | 10  | 10  | 128,000 | 0.946 | 1.000 | 1.000      | $[29.4,\,53.2)$   | 23.1   |
| slow          | 10  | 100 | 1,280   | 0.960 | 0.000 | 0.000      | –                 | -90.0  |
| slow          | 10  | 100 | 12,800  | 0.960 | 0.030 | 0.000      | –                 | -90.0  |
| slow          | 10  | 100 | 128,000 | 0.942 | 0.999 | 0.995      | $[34.1,\,45.0)$   | 16.8   |
| fast, Student | 3   | 10  | 12,800  | 0.006 | 1.000 | 0.998      | $[28.5,\,54.0)$   |        |
| fast, Student | 3   | 10  | 128,000 | 0.005 | 1.000 | 1.000      | $[13.0,\,73.5)$   |        |
| fast, Student | 10  | 10  | 12,800  | 0.000 | 0.448 | 0.166      | $[37.9,\,41.7)$   |        |
| fast, Student | 10  | 10  | 128,000 | 0.000 | 1.000 | 1.000      | $[16.7,\,70.8)$   |        |

**Table B3.** Part 2, the five-date pair at $a=13.5^\circ$: means of the sample least route cost with its bounds, of the through- and of the bypass threshold of the second date’s loading, in degrees; share of replications in which the order of the two sample thresholds is the population’s, and in which it is certified; frequency of the event.

| population   | $p$ | $n$     | $B$   | bounds          | $M$   | $A$   | order | certified | event |
|:-------------|:----|:--------|:------|:----------------|:------|:------|:------|:----------|:------|
| out and back | 3   | 1,280   | 15.33 | $[0.0,\,45.3]$  | 15.33 | 26.94 | 0.997 | 0.000     | 0.944 |
| out and back | 3   | 12,800  | 14.07 | $[6.3,\,21.8]$  | 14.07 | 27.03 | 1.000 | 0.011     | 0.953 |
| out and back | 3   | 128,000 | 13.68 | $[11.3,\,16.0]$ | 13.68 | 27.00 | 1.000 | 1.000     | 0.959 |
| out and back | 10  | 1,280   | 15.52 | $[0.0,\,73.4]$  | 15.52 | 27.12 | 0.999 | 0.000     | 0.947 |
| out and back | 10  | 12,800  | 14.11 | $[1.7,\,26.6]$  | 14.11 | 26.99 | 1.000 | 0.000     | 0.956 |
| out and back | 10  | 128,000 | 13.69 | $[10.1,\,17.3]$ | 13.69 | 27.01 | 1.000 | 1.000     | 0.942 |
| wobble       | 3   | 1,280   | 3.66  | $[0.0,\,33.6]$  | 14.04 | 3.66  | 0.999 | 0.000     | 0.943 |
| wobble       | 3   | 12,800  | 1.15  | $[0.0,\,8.9]$   | 13.69 | 1.15  | 1.000 | 0.000     | 0.940 |
| wobble       | 3   | 128,000 | 0.37  | $[0.0,\,2.7]$   | 13.56 | 0.37  | 1.000 | 1.000     | 0.951 |
| wobble       | 10  | 1,280   | 4.52  | $[0.0,\,62.3]$  | 14.35 | 4.53  | 0.999 | 0.000     | 0.956 |
| wobble       | 10  | 12,800  | 1.43  | $[0.0,\,13.9]$  | 13.73 | 1.43  | 1.000 | 0.000     | 0.950 |
| wobble       | 10  | 128,000 | 0.45  | $[0.0,\,4.1]$   | 13.57 | 0.45  | 1.000 | 1.000     | 0.951 |

## B3. EigenTrail

### B3.1. The ten-date example

The ten covariances of the cross-check of Section 8 are $$\widehat{\Sigma}_t=R(\phi_t)\mathop{\mathrm{diag}}\bigl(\sqrt{10}\,e^{\widehat{h}_t/2},\ \sqrt{10}\,e^{-\widehat{h}_t/2}\bigr)R(\phi_t)^{\top},$$ with $R(\phi)$ the rotation of the plane by $\phi$, so that $\phi_t$ is the angle of the rank-1 line and $\widehat{h}_t$ the log-gap (Table B4). Over dates 1 to 4 the leading line turns by $14^\circ$ per date, with log-gap $\log10$; at date 5 the gap narrows to $\log2$, and between dates 5 and 6 the two eigenvalues exchange ranks while both lines stay where they are, at $42^\circ$ and $132^\circ$; at date 7 the log-gap is $0.15$, below $2\rho=0.2$; from date 8 on the line at $42^\circ$ leads again and the gap widens back to $\log10$. Every region is a Thompson region of radius $\rho=0.1$, stipulated. By Theorem S1 the group bound is $\arcsin\bigl(\sinh(0.05)/\sinh((\widehat{h}_t-0.1)/2)\bigr)$, about $2.14^\circ$ at log-gap $\log10$ and $9.568^\circ$ at $\log2$; at date 7 the two ranks form one block, the whole plane, and by Theorem S3 the region identifies the plane and no line in it.

**Table B4.** The ten-date example: the angle $\phi_t$ of the rank-1 line (degrees) and the log-gap $\widehat{h}_t$. Built by `replay/tendate_eigentrail.py`.

| $t$             | 1        | 2        | 3        | 4        | 5       | 6       | 7      | 8       | 9       | 10       |
|:----------------|:---------|:---------|:---------|:---------|:--------|:--------|:-------|:--------|:--------|:---------|
| $\phi_t$        | 0        | 14       | 28       | 42       | 42      | 132     | 42     | 42      | 42      | 42       |
| $\widehat{h}_t$ | $\log10$ | $\log10$ | $\log10$ | $\log10$ | $\log2$ | $\log2$ | $0.15$ | $\log2$ | $\log5$ | $\log10$ |

The script `replay/tendate_eigentrail.py` runs the example through EigenTrail 0.3.0 in conditional mode, with lag caps one and two and its tolerance set to $20^\circ$; its output is `replay/tendate_out.txt`. Table B5 lists the readings for date 10, with bounds rounded outward. The upper bottleneck $19.135664^\circ$ is twice the group bound at log-gap $\log2$, $2\arcsin\bigl(\sinh(0.05)/\sinh((\log2-0.1)/2)\bigr)$, and the lower bottleneck $9.714397^\circ$ is $14^\circ$ less twice the group bound at log-gap $\log10$. With lag cap one every route must pass through the block at date 7: routes through resolved lines only (`line_only`) then have no route to date 10 and report the reach as unavailable, while routes that may pass through typed blocks (`typed_block_graph`) and the relaxed outer reading leave it open. With lag cap two the second component of date 10 is excluded by `line_only`, with bottlenecks $57.71^\circ$ and $66.29^\circ$, and open under the other two policies. The witness path of `line_only` to $(10{:}1)$ at lag cap two is $(1{:}1),(2{:}1),(3{:}1),(4{:}1),(6{:}2),(8{:}1),(10{:}1)$, for both bounds.

**Table B5.** EigenTrail 0.3.0 on the ten-date example: founder $(1{:}1)$, $\rho=0.1$, tolerance $20^\circ$, at which the readings are worded; the bounds, in degrees, do not depend on it.

| target, lag cap | `line_only`               | `typed_block_graph`      | direct comparison          |
|:----------------|:--------------------------|:-------------------------|:---------------------------|
| $(10{:}1)$, two | agreed $[9.714, 19.136]$  | agreed $[9.714, 19.136]$ | exclusion $[37.71, 46.29]$ |
| $(10{:}2)$, two | excluded $[57.71, 66.29]$ | open $[9.714, 66.29]$    | exclusion $[43.71, 52.29]$ |
| $(10{:}1)$, one | unavailable               | open $[9.714, 90]$       | exclusion $[37.71, 46.29]$ |

The complete request for this cross-check, with EigenTrail 0.3.0, follows. The script `replay/tendate_eigentrail.py` builds `S` and prints the quoted results.

    import numpy as np, eigentrail as et
    S = ...   # float64 array of shape (10, 2, 2): the ten dated covariances
    res = et.track_rolling(S, list(range(1, 11)), tolerance=20.0,
            mode='conditional', lag_cap=2, lenses=('covariance',),
            founders=[{'date': 0, 'lens': 'covariance', 'ranks': [1]}],
            features=['x1', 'x2'], units=['unit', 'unit'], frame='identity',
            rho=0.1, joint_event='stipulated joint event',
            radius_provider='stipulated rho = 0.1')
    assert et.check_rolling_lineage_json(res.request_json, res.report_json)
    for r in res.records('founders'): ...   # direct comparison and reach
    for p in res.records('paths'): ...      # witness paths and bottlenecks

### B3.2. Thresholds from EigenTrail

`replay/family_from_eigentrail.py` sends one request with a founder query at every vertex of every date but the last, reads the least route costs of the `line_only` family (lower and upper values) and the bounds of every edge between lines, and forms $M_z$ and $A_z$ by Propositions 2 and 4, once from the lower and once from the upper values. It stops unless three checks pass: (i) every least route cost of EigenTrail equals the forward recursion over EigenTrail’s own edge records, lower and upper; (ii) in point mode, every threshold of the paper’s own implementation of TRACE (Algorithm 1) lies inside EigenTrail’s enclosure and every class agrees; (iii) in conditional mode, the brackets equal the paper’s own recursions run on EigenTrail’s bounds, with $A_z$ computed by deleting $z$. That implementation computes each bypass threshold twice, by Proposition 4 and by deleting the vertex, and stops if the two differ. On the crossing, its reflection and the example of Supplement S4 the enclosures are at most $10^{-11}$ degrees wide. On the Treasury blocks, whose condition numbers reach about $3.6\times10^{6}$, EigenTrail charges a numerical radius for the whole matrix and its enclosures reach $2\times10^{-5}$ degrees; the eigenvectors of rank 1 themselves are accurate to better than $10^{-13}$ degrees by their residuals, and every value of the paper’s own implementation lies inside its enclosure.

### B3.3. Vocabulary and cautions

Table B6 maps the readings of EigenTrail 0.3.0 to the terms of the paper.

**Table B6.** Readings of EigenTrail 0.3.0 and the terms of the paper, at the turn limit $\varepsilon$.

| EigenTrail 0.3.0                      | The paper                                                                                              |
|:--------------------------------------|:-------------------------------------------------------------------------------------------------------|
| reach `agreed`                        | reach certified: the upper bound on $B(f,y)$ is at most $\varepsilon$ (a route of the inner graph)     |
| reach `possible`                      | reach open: the lower bound is at most $\varepsilon$, the upper bound is not                           |
| reach `excluded`                      | reach refuted: the lower bound on $B(f,y)$ exceeds $\varepsilon$ (an exclusion cut of the outer graph) |
| edge `agreement`, `exclusion`, `open` | an edge of the inner graph; an edge outside the outer graph; neither                                   |
| family `line_only`                    | routes through resolved lines only                                                                     |
| family `typed_block_graph`            | routes that may pass through rank blocks, with containment turns                                       |
| family `relaxed_internal_lines`       | the relaxed outer reading of a route through a block                                                   |
| point mode                            | exact matrices, with outward-rounded enclosures                                                        |
| conditional mode                      | matrices known up to a declared region (the set $\mathcal{C}$)                                         |

By default `track_rolling` follows all four lenses and allows routes between every pair of them; a request for the paper’s questions names one lens, as the requests here do. A founder whose lens is not among the selected lenses is accepted, and every target is then reported as `unavailable` rather than refused; a request should list the founder’s lens. EigenTrail does not report the through- and bypass thresholds; Section B3.2 describes how they are assembled from its records.

## B4. The paper’s scripts

The paper’s scripts are in the paper’s repository, <https://github.com/TrompetteMarine/trace-paper>. It takes EigenTrail as a dependency and holds the scripts of `replay/` with their outputs, the data file `data/raw/Irates_Rdatasets.csv`, the generated tables of `data/` and the figures of the paper as SVG files, with a list of SHA-256 checksums; the scripts that draw the figures are with the paper’s source and not in the repository. One virtual environment runs everything: CPython 3.14 with `eigentrail==0.3.0` (the manylinux wheel has SHA-256 `69304db0…5827`, as listed on the package index), `numpy==2.5.5` and `scipy==1.18.1`, the file `requirements.txt`. From the top folder, `python main.py` runs the following list, each script in its checking mode:

    python3 replay/bypass_check.py             # S2.1; any Python 3, no packages
    python3 replay/two_terminals.py --eigentrail    # S4
    python3 replay/crossing13.py --eigentrail       # Sections 1, 2, 4, 5; S5
    python3 replay/term_structure.py --eigentrail   # T1
    python3 replay/ts_tables.py                 # Table T1
    python3 replay/ts_tables_v9.py              # Tables T2 and T3
    python3 replay/break1985.py                 # T1 (Table T4)
    python3 replay/tailflip13.py                # Section 5.3, S5
    python3 replay/signed13.py                  # Section 5.3, S2.3, S5
    python3 replay/geometry.py                  # Sections 4 and 9; S2.2, S2.5, S2.6
    python3 replay/geometry_bridge.py           # Section 3, S3.5 (SciPy; two minutes)
    python3 replay/proposition_checks.py        # B1.1 (SciPy; a few minutes)
    python3 replay/carried_checks.py            # B1.2
    python3 replay/edge_cases.py --eigentrail      # B4: ties, one line, no route
    python3 replay/tendate_eigentrail.py        # Section 8, B3.1
    python3 replay/family_from_eigentrail.py    # Section 8, B3.2
    python3 replay/uncertain13.py               # Section 6.2, S6
    python3 replay/datadriven.py                # Sections 2, 4, 5, 9; S2.3, S5, T1
    python3 replay/datadriven_regions.py        # Section 6.2, S6
    python3 replay/pc1_control.py               # T1
    python3 replay/edges13.py                   # Figure 3, S5
    python3 replay/experiment/radii.py --check  # Section 7, S7, B2
    python3 replay/experiment/margins.py        # S7, B2
    python3 replay/experiment/experiment_run.py --check     # Section 7, S7, B2
    python3 replay/experiment/experiment_score.py           # S7, B2
    python3 replay/numbers_v9.py                # every number; Tables 1, S5, B1-B3

Most scripts that write a file accept `--check`, which regenerates the output in memory, writes nothing and requires it to equal the file on disk; three scripts have no such mode and rewrite their outputs, which `main.py` compares with the stored files (`proposition_checks.py`, and `margins.py` and `experiment_score.py` of the experiment); the four scripts run with `--eigentrail` compare everything but EigenTrail’s part when the flag is omitted. `replay/trailcore.py` holds the computations of Section 4 that the crossing and Treasury scripts share, and `replay/cases.py` builds the matrices of the later scripts; the first of its checks requires its crossing to equal the specification of Supplement S5. The experiment’s folder, `replay/experiment/`, needs NumPy only; its `DESIGN.md` states the design and the predictions, and its run takes a few minutes; its checking mode compares counts and labels exactly, sums within a relative $10^{-9}$, and the arrays of the five-date pair. Scripts that use a linear algebra library reproduce their stored outputs to the last digits that library gives: `radii.py` compares to within $10^{-12}$, and the counts and verdicts of `geometry_bridge.py` are the same while some of its last digits can differ between machines. `trailcore.py` and `datadriven.py` are written for the examples of the paper and are not a general entry point: they require every eigenvalue of every matrix to be simple, with an absolute tolerance of $10^{-9}$. Where two least costs tie, the window routine reports the date as tied, with the ranks that tie and no carried rank, as the experiment’s code gives no label; a date with one line has an infinite second cost; and for a target that no route reaches the adapter returns an infinite cost. `edge_cases.py` asserts these answers, and those of the examples of Supplement S2.1 and S7.

## B5. Audit of the numbers

Every number of the main text that comes from a computation is held in one file, `numbers_v9.tex`, written by `replay/numbers_v9.py` from the outputs of the paper’s scripts, with its source and its rounding direction beside it. A number enters the text only through that file, and the build refuses to compile if a number is not marked as recomputed. A point value is rounded to the nearest unit shown. A bound is rounded away from the value it bounds, so an enclosure is rounded outward; the ends of a range of turn limits over which a statement is guaranteed are rounded into the range, its lower end up and its upper end down. The tables of the experiment, of the Treasury application and of the crossing’s margins, and the data of the figures, are written by scripts in the same way (those of the figures are with the paper’s source), and each has a check mode.
