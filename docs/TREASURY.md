# US Treasury yield changes, 1952–1990: an eigentrail analysis

Gabriel L. S. Bontemps

This note applies the method of the paper “Carrying a principal component forward: eigentrails through dated covariance matrices” to covariance matrices of US Treasury yield changes. It uses the paper’s definitions and notation without restating them: an eigentrail and its rules (Section 2), least route costs, windows and thresholds (Section 4), and bounds under regions (Section 6). Sections, propositions, figures and tables without a prefix refer to that paper, the prefix S to its Supplement, and the prefix T to this note. The note is kept, with Supplement B and the scripts that compute its numbers, in the paper’s repository, <https://github.com/TrompetteMarine/trace-paper>.

## T1. An application: US Treasury yield changes, 1952–1990

A yield-curve analyst calls the first principal component of yield changes the level factor and reads its loadings as weights of one sign across maturities (see Litterman and Scheinkman 1991). Dynamic Nelson–Siegel models fix the shape of the level loading in advance (Diebold and Li 2006); here the loadings are estimated block by block, and over four decades the weights change. Over three decades of yield changes, Pérignon and Villa (2006) find time-varying volatility of the common factors and link the variation of their loadings to the changes of monetary policy that came with new Federal Reserve chairmen, Kao, Trapani, and Urga (2018) test the stability of the principal components of US interest rates, and Crump and Gospodinov (2022) show that the polynomial shapes of term-structure loadings reflect local correlations of smooth curves across maturities. Whether the component of the late 1980s is still the component that was named in the 1950s is the question of Section 1, asked of estimated matrices. Every statement below describes those matrices; none is an inference about the population that generated them, and none is a confidence statement.

##### Data

The yields are those of McCulloch and Kwon (1993): month-end zero-coupon yields of US Treasury securities, in percent per year, at maturities of 1, 2, 3, 5, 6, 11, 12, 36, 60 and 120 months, from December 1946 to February 1991, 531 months. Each month’s curve represents the afternoon of the last business day of the month. We use the copy distributed as the data set `Irates` of the R package Ecdat (Croissant and Graves 2025), read from the Rdatasets mirror as `data/raw/Irates_Rdatasets.csv`; its SHA-256 is `ab78614d…01a1bb`, and every script checks it before use.

##### Construction and design

A monthly change is dated by the month in which it ends. Block $i$ collects the 36 changes from January of its first year to December of its third, and $\Sigma_i$ is their sample covariance with divisor $35$, for the $13$ blocks 1952–54, 1955–57, …, 1988–90. The blocks start after the Treasury–Federal Reserve Accord of March 1951, which ended the pegging of government security prices (Hetzel and Leach 2001). The design was fixed before any threshold was computed: a visit cap of two, so that blocks starting at most six years apart are compared; every rank; the first loading of 1952–54 as founder and that of 1988–90 as target. That design also declared a turn limit of $20^\circ$; the angles below do not use it, and the check of Table T4 uses it as one of two test limits. The first component explains between about $62.5\%$ and $91.1\%$ of the variance in each block, and its eigenvalue is at least $2.8$ times the second, so every first loading is a well separated line. Table T1 lists, for each block, the share of its first component, the ratio of its first two eigenvalues, the turn of its first loading from the previous block’s, and the direct turn and least route cost from the founder.

**Table T1.** The thirteen blocks. Share and eigenvalue ratio of the first component; turn of the first loading from the previous block’s; direct turn and least route cost (visit cap two) from the first loading of 1952–54. Angles in degrees. Written by `replay/ts_tables.py`.

| block   | share (%) | $\lambda_1/\lambda_2$ | turn from previous | direct | least route cost |
|:--------|:----------|:----------------------|:-------------------|:-------|:-----------------|
| 1952–54 | 77.7      | 5.39                  | –                  | 0.00   | 0.00             |
| 1955–57 | 80.0      | 6.47                  | 15.27              | 15.27  | 15.27            |
| 1958–60 | 84.4      | 8.74                  | 19.98              | 8.56   | 8.56             |
| 1961–63 | 62.5      | 2.87                  | 24.36              | 26.15  | 24.36            |
| 1964–66 | 74.5      | 4.06                  | 46.42              | 22.66  | 27.86            |
| 1967–69 | 77.0      | 7.25                  | 10.48              | 13.71  | 27.86            |
| 1970–72 | 88.7      | 14.79                 | 3.40               | 10.77  | 27.86            |
| 1973–75 | 87.2      | 9.68                  | 18.51              | 10.74  | 27.86            |
| 1976–78 | 80.4      | 6.00                  | 16.31              | 9.64   | 27.86            |
| 1979–81 | 91.1      | 15.24                 | 6.18               | 6.31   | 27.86            |
| 1982–84 | 83.3      | 6.16                  | 6.21               | 2.42   | 27.86            |
| 1985–87 | 79.8      | 5.65                  | 17.64              | 15.68  | 27.86            |
| 1988–90 | 69.0      | 2.84                  | 8.34               | 18.86  | 27.86            |

<figure>
<img src="../figures/treasury_figure1_blocks.svg" alt="Treasury application, Figure T1: the thirteen blocks of US Treasury yield changes" width="100%" />
</figure>

**Figure T1.** Thirteen covariance matrices of monthly changes in US Treasury zero-coupon yields at ten maturities, one per three-year block. (a) The first loadings of four blocks. (b) For each block’s first loading, the least route cost from the first loading of 1952–54 with a visit cap of two (blue), and its direct turn from that loading (grey). The direct turn to 1988–90 is $18.86^\circ$; the least route cost is $27.86^\circ$. Below that limit eigentrails reach only the shaded blocks. (c) The class of each interior first loading at every turn limit, for the target 1988–90. Computation on estimated matrices.

##### The endpoints are closer than any history allows

The first loadings of 1952–54 and 1988–90 are $18.86^\circ$ apart. The least route cost between them is $27.86^\circ$: at every turn limit between those two angles the endpoint tables agree and no eigentrail connects them (Figure T1b). Below $27.86^\circ$, eigentrails from the founder reach only the first loadings of 1955–57, 1958–60 and 1961–63, at least route costs $15.3^\circ$, $8.6^\circ$ and $24.4^\circ$, and every eligible comparison that leaves these four loadings turns by at least $27.86^\circ$: by Proposition 3, the set is an exclusion cut. The obstacle is the early 1960s. The first loading of 1961–63 puts a weight of $0.69$ on the one-month rate and almost none on the long maturities (Figure T1a); it turns by $24.4^\circ$ from the first loading of 1958–60 and by $46.4^\circ$ to that of 1964–66. The cheapest history jumps over it, from 1958–60 to 1964–66, and that single step sets the least route cost (Figure T2). Nor do these histories travel the $18.86^\circ$ between the endpoints in a straight line: among the routes of least cost the least length is $83.88^\circ$ (rounded down), attained by the $6$ steps 1952–54, 1958–60, 1964–66, 1970–72, 1976–78, 1982–84, 1988–90 through the first loadings (`replay/geometry.py`; Supplement S2.2). The continuation that the endpoint tables suggest turns back and forth on the way.

<figure>
<img src="../figures/treasury_figure2_eigentrail.svg" alt="Treasury application, Figure T2: an eigentrail through the Treasury matrices" width="100%" />
</figure>

**Figure T2.** An eigentrail through the Treasury matrices: the attaining route of least cost from the first loading of 1952–54 to that of 1988–90, with a visit cap of two. (a) Each block’s first loading, placed at its angle from the founder’s. The eigentrail joins the eleven first loadings it visits and skips those of 1955–57 and 1961–63 (hollow). Its largest turn, $27.86^\circ$, is the step from 1958–60 to 1964–66 (orange). The target lies $18.86^\circ$ from the founder. (b) The loadings it visits, by maturity, lighter for earlier blocks; a loading is a line, and each sign is chosen to agree with the previous loading on the trail. Computation on estimated matrices.

##### The window, and which loadings a continuation needs

At every block the carried loading is the first, and the window of the lineage is $[27.86^\circ,50.96^\circ)$: over that range the name goes to the first loading of every block and to no other, each by a history of its own: this says nothing about one history through all of them. Table T2 gives the through- and bypass thresholds of every interior first loading. The continuation needs the first loadings of 1958–60 and 1964–66, which are compulsory from $27.86^\circ$ to just below $40.0^\circ$ and $37.90^\circ$, and no history of least cost uses that of 1961–63. The bypass threshold of 1964–66 and the through-threshold of 1961–63 are both $37.8996^\circ$, the turn between the first loadings of 1961–63 and 1967–69, the only eligible comparison that jumps 1964–66 from a first loading: from that limit on a history can use the early 1960s and avoid the mid-1960s. Every interior loading of another rank has a through-threshold of at least $50^\circ$. EigenTrail 0.3.0 in point mode reports the least route cost as $27.856565^\circ$.

**Table T2.** Through- and bypass thresholds of the interior first loadings, main design (three-year blocks, visit cap two, target the first loading of 1988–90), and what their order says at the least limit: needed, with the limit below which the loading is compulsory; not used by a history of least cost, with the limit from which it can be; or optional. Degrees, to two decimals. Written by `replay/ts_tables_v9.py`.

| label     | $M_z$ | $A_z$ | at the least limit |
|:----------|:------|:------|:-------------------|
| 1955–57:1 | 27.86 | 27.86 | optional           |
| 1958–60:1 | 27.86 | 40.03 | needed, to 40.03   |
| 1961–63:1 | 37.90 | 27.86 | not used, to 37.90 |
| 1964–66:1 | 27.86 | 37.90 | needed, to 37.90   |
| 1967–69:1 | 27.86 | 27.86 | optional           |
| 1970–72:1 | 27.86 | 27.86 | optional           |
| 1973–75:1 | 27.86 | 27.86 | optional           |
| 1976–78:1 | 27.86 | 27.86 | optional           |
| 1979–81:1 | 27.86 | 27.86 | optional           |
| 1982–84:1 | 27.86 | 27.86 | optional           |
| 1985–87:1 | 27.86 | 27.86 | optional           |

**Table T3.** The Treasury result under six comparison designs. Least route cost and direct turn from the founder’s first loading to the target’s, in degrees; the interior first loadings that the continuation needs, each with the limit below which it is compulsory; and those that no history of least cost uses. Three-year designs run from 1952–54 to 1988–90; two-year designs from 1952–53 to 1988–89. In every design no loading of another rank lies on a history of least cost. Written by `replay/ts_tables_v9.py`.

| blocks      | maturities  | cap | $B(f,y)$ | direct | needed (compulsory below)                                                                                                                      | not used                                                      |
|:------------|:------------|:----|:---------|:-------|:-----------------------------------------------------------------------------------------------------------------------------------------------|:--------------------------------------------------------------|
| three years | all ten     | 2   | 27.9     | 18.9   | 1958–60 (40.0), 1964–66 (37.9)                                                                                                                 | 1961–63                                                       |
| three years | all ten     | 1   | 46.4     | 18.9   | every interior block (67.7 or more)                                                                                                            | –                                                             |
| three years | all ten     | 3   | 15.4     | 18.9   | 1955–57 (17.8), 1964–66 (17.8), 1976–78 (17.6), 1985–87 (18.9)                                                                                 | 1958–60, 1961–63, 1973–75, 1979–81, 1982–84                   |
| three years | seven bills | 2   | 16.5     | 9.1    | 1958–60 (34.1), 1964–66 (33.9)                                                                                                                 | 1961–63                                                       |
| two years   | all ten     | 2   | 16.9     | 23.0   | 1954–55 (23.9), 1958–59 (23.9), 1960–61 (39.9), 1964–65 (51.8), 1970–71 (17.6), 1972–73 (21.5), 1976–77 (19.2), 1980–81 (17.4), 1984–85 (17.4) | 1956–57, 1962–63, 1974–75, 1982–83, 1986–87                   |
| two years   | all ten     | 3   | 14.7     | 23.0   | 1954–55 (15.9), 1960–61 (15.9), 1964–65 (25.1), 1970–71 (17.6), 1976–77 (15.1), 1978–79 (16.9), 1984–85 (17.4)                                 | 1956–57, 1962–63, 1972–73, 1974–75, 1980–81, 1982–83, 1986–87 |

##### How much of this rests on the design

Table T3 repeats the computation under five other designs, which change one element at a time. With a visit cap of one every history visits every block, and the least route cost rises to $46.4^\circ$. With a visit cap of three a history can skip two blocks and the least route cost is $15.4^\circ$, below the direct turn. Restricting the matrices to the seven bill maturities gives $16.5^\circ$. Two-year blocks give $16.9^\circ$ and $14.7^\circ$ for visit caps two and three, with endpoints $23.05^\circ$ apart: there a history exists whose every turn is smaller than the direct comparison, the opposite of the main design. Two findings do not depend on the design. In all five designs with a visit cap of at least two, no history of least cost uses the first loading of the early 1960s (1961–63, or 1962–63). And in all six the continuation needs the first loading of the mid-1960s (1964–66, or 1964–65).

##### First loadings only

`replay/pc1_control.py` repeats the six designs with the graph restricted to first loadings. In every design the least route cost is the same as with every rank. The through- and bypass thresholds of the first loadings are the same in five designs; with a visit cap of one, where a restricted graph has no route around a loading, the bypass thresholds differ and their order with the through-thresholds does not (`replay/ts_tables_v9.py` checks the order in all six).

##### The August 1985 break

The source fits each month’s zero-coupon curve to coupon bond prices. Before August 1985 callable bonds were used, treated as if non-callable; from August 1985 on they were not used; the source gives August 1985 under both constructions and advises treating that month as a break (McCulloch and Kwon 1993). The copy used here has one curve per month, so the only monthly changes that can mix the two constructions are those from July to August and from August to September 1985, whichever curve it carries for August. Every maturity, the bills included, is read from the fitted curve, so every design is exposed. `replay/break1985.py` omits those two changes, computes the block 1985–87 from 34 changes and the two-year block 1984–85 from 22, keeps every other block, and repeats the six designs (Table T4). The least route cost of the main design, of the bills-only design and of two others is unchanged, those of the remaining two move by at most $0.16^\circ$, and the classes that the script compares, at test limits of $20^\circ$ and $30^\circ$, are the same.

**Table T4.** The six designs with the two monthly changes around August 1985 omitted: least route cost before and after, in degrees, and whether every class at the script’s two test limits is the same. Written by `replay/break1985.py`.

| blocks      | maturities  | cap | $B(f,y)$ | omitted | classes |
|:------------|:------------|:----|:---------|:--------|:--------|
| three years | all ten     | 2   | 27.86    | 27.86   | same    |
| three years | all ten     | 1   | 46.42    | 46.42   | same    |
| three years | all ten     | 3   | 15.37    | 15.27   | same    |
| three years | seven bills | 2   | 16.48    | 16.48   | same    |
| two years   | all ten     | 2   | 16.95    | 16.79   | same    |
| two years   | all ten     | 3   | 14.72    | 14.72   | same    |

##### What the result does not say

Each block has 36 monthly changes of ten yields, so every turn includes sampling error. Section 6 shows how a calibrated set of compatible matrices turns the angles into certified statements. No such calibration was carried out for these matrices, so every statement of this note is about the thirteen estimated matrices and none is about a population. The method says which matrices a continuation needs, not why the curve moved. A claim that the early 1960s were a different regime would need separate evidence.

## References

Croissant, Yves, and Spencer Graves. 2025. *Ecdat: Data Sets for Econometrics*. <https://CRAN.R-project.org/package=Ecdat>.

Crump, Richard K., and Nikolay Gospodinov. 2022. “On the Factor Structure of Bond Returns.” *Econometrica* 90 (1): 295–314. <https://doi.org/10.3982/ECTA17943>.

Diebold, Francis X., and Canlin Li. 2006. “Forecasting the Term Structure of Government Bond Yields.” *Journal of Econometrics* 130 (2): 337–64. <https://doi.org/10.1016/j.jeconom.2005.03.005>.

Hetzel, Robert L., and Ralph F. Leach. 2001. “The Treasury–Fed Accord: A New Narrative Account.” *Economic Quarterly, Federal Reserve Bank of Richmond* 87 (1): 33–55.

Kao, Chihwa, Lorenzo Trapani, and Giovanni Urga. 2018. “Testing for Instability in Covariance Structures.” *Bernoulli* 24 (1): 740–71. <https://doi.org/10.3150/16-BEJ894>.

Litterman, Robert B., and José Scheinkman. 1991. “Common Factors Affecting Bond Returns.” *The Journal of Fixed Income* 1 (1): 54–61. <https://doi.org/10.3905/jfi.1991.692347>.

McCulloch, J. Huston, and Heon-Chul Kwon. 1993. “U.S. Term Structure Data, 1947–1991.” Working Paper 93-6, Ohio State University, Columbus, OH. <https://www.asc.ohio-state.edu/mcculloch.2/ts/mcckwon/mccull.htm>.

Pérignon, Christophe, and Christophe Villa. 2006. “Sources of Time Variation in the Covariance Matrix of Interest Rates.” *The Journal of Business* 79 (3): 1535–49. <https://doi.org/10.1086/500684>.
