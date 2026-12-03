# TRACE: replication package

This repository replicates the computed findings of the paper

> **Carrying a principal component forward: eigentrails through dated covariance matrices**
> Gabriel L. S. Bontemps

TRACE (Temporal Reachability and Association of Covariance Eigenspaces) is the paper's algorithm. Given covariance matrices at successive dates, it asks whether a principal component named at one date is still the same component later. A history of loadings whose steps join nearby dates is an eigentrail. For every later loading TRACE returns the least turn per step with which an eigentrail reaches it; for every date, the turn limits at which the name goes to one loading; and for every intermediate loading, the turn limits at which every history needs it. No angle is chosen in advance.

The repository holds three things:

1. the scripts and data that recompute every computed number and every generated table of the paper, of its Supplement, of Supplement B and of the application to US Treasury yields, with one command that runs them all (`main.py`);
2. Supplement B and the Treasury application, as Markdown, in `docs/`;
3. the figures, as SVG, in `figures/`.

It takes [EigenTrail](https://github.com/TrompetteMarine/EigenTrail) 0.3.0 as its dependency. EigenTrail builds the dated graph: the vertices, the edges with their turns or the bounds on them, reachability from each founder, and least route costs with attaining routes. It does not compute the windows or the through- and bypass thresholds; the scripts of `replay/` compute those from EigenTrail's records. EigenTrail and these scripts together implement TRACE.

## Quick start

One virtual environment holds everything. It must be CPython 3.14, because EigenTrail 0.3.0 is built for that version only.

```
git clone https://github.com/TrompetteMarine/trace-paper.git
cd trace-paper
python3.14 -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python main.py
```

Or in one command, which creates `.venv`, installs `requirements.txt` in it and runs there:

```
python3.14 main.py --venv
```

`main.py` runs the 26 scripts of the paper, each in its checking mode, and prints one line per script: `PASS`, `FAIL` or `SKIP`. It ends with a count and exits with status 0 only if nothing failed. It needs no network once the environment is installed, and it leaves the stored files as they were. [`docs/REPLICATION.md`](docs/REPLICATION.md) says what a `PASS` establishes and shows the output of a complete run.

```
python main.py --list                   # the steps
python main.py --only crossing13        # the steps whose script name contains a word
python main.py --allow-missing          # run without one of the packages; the steps that need it are skipped
```

## Requirements

| Item | Requirement |
|---|---|
| Python | CPython 3.14 |
| Packages | `eigentrail==0.3.0`, `numpy==2.5.5`, `scipy==1.18.1` (`requirements.txt`) |
| Platform | EigenTrail 0.3.0 has wheels on the Python Package Index for Linux x86-64, macOS 14 or later on Apple silicon, and Windows x86-64 (as listed there on 2 December 2026). Elsewhere `pip` has to build it from its source distribution, which has compiled Rust components. |
| Time | The complete run recorded in `docs/REPLICATION.md` took 525 seconds; the time of each step is there. |

Most scripts need no package beyond NumPy. SciPy is needed by `replay/geometry_bridge.py` and `replay/proposition_checks.py`. EigenTrail is needed by the three scripts run with `--eigentrail` and by `tendate_eigentrail.py`, `family_from_eigentrail.py`, `uncertain13.py` and `datadriven_regions.py`. `replay/bypass_check.py` and `replay/numbers_v9.py` need no package.

## What is replicated

Each row is one step of `main.py`. The last column says where the paper uses the result: a bare number is a section of the paper, the prefix S is its Supplement, B is Supplement B and T is the Treasury application.

| Script | Arguments | Where it is used |
|---|---|---|
| `replay/bypass_check.py` |   | S2.1; any Python 3, no packages |
| `replay/two_terminals.py` | `--eigentrail` `--check` | S4 |
| `replay/crossing13.py` | `--eigentrail` `--check` | Sections 1, 2, 4, 5; S5 |
| `replay/term_structure.py` | `--eigentrail` `--check` | T1 |
| `replay/ts_tables.py` | `--check` | Table T1 |
| `replay/ts_tables_v9.py` | `--check` | Tables T2 and T3 |
| `replay/break1985.py` | `--check` | T1 (Table T4) |
| `replay/tailflip13.py` | `--check` | Section 5.3, S5 |
| `replay/signed13.py` | `--check` | Section 5.3, S2.3, S5 |
| `replay/geometry.py` | `--check` | Sections 4 and 9; S2.2, S2.5, S2.6 |
| `replay/geometry_bridge.py` | `--check` | Section 3, S3.5 (SciPy; two minutes) |
| `replay/proposition_checks.py` |   | B1.1 (SciPy; a few minutes) |
| `replay/carried_checks.py` | `--check` | B1.2 |
| `replay/edge_cases.py` | `--eigentrail` `--check` | B4: ties, one line, no route |
| `replay/tendate_eigentrail.py` |   | Section 8, B3.1 |
| `replay/family_from_eigentrail.py` | `--check` | Section 8, B3.2 |
| `replay/uncertain13.py` | `--check` | Section 6.2, S6 |
| `replay/datadriven.py` | `--check` | Sections 2, 4, 5, 9; S2.3, S5, T1 |
| `replay/datadriven_regions.py` | `--check` | Section 6.2, S6 |
| `replay/pc1_control.py` | `--check` | T1 |
| `replay/edges13.py` | `--check` | Figure 3, S5 |
| `replay/experiment/radii.py` | `--check` | Section 7, S7, B2 |
| `replay/experiment/margins.py` |   | S7, B2 |
| `replay/experiment/experiment_run.py` | `--check` | Section 7, S7, B2 |
| `replay/experiment/experiment_score.py` |   | S7, B2 |
| `replay/numbers_v9.py` | `--check` | every number; Tables 1, S5, B1-B3 |

The last step, `replay/numbers_v9.py`, collects every computed number of the paper from the outputs of the other scripts: 199 numbers, listed with their sources in [`docs/NUMBERS.md`](docs/NUMBERS.md).

The proofs are in the paper and its Supplement. Nothing here replaces them; the scripts check them on examples and compute what the paper reports.

## Documents

| File | Content |
|---|---|
| [`docs/SUPPLEMENT_B.md`](docs/SUPPLEMENT_B.md) | Supplement B: numerical checks of the results, the tables of the numerical experiment, the cross-check with EigenTrail, the scripts, the audit of the numbers |
| [`docs/TREASURY.md`](docs/TREASURY.md) | The application to covariance matrices of US Treasury yield changes, 1952 to 1990 |
| [`docs/REPLICATION.md`](docs/REPLICATION.md) | What `main.py` does, what a `PASS` establishes, the output of a complete run |
| [`docs/NUMBERS.md`](docs/NUMBERS.md) | Every computed number of the paper with the script and quantity it comes from |
| [`replay/experiment/DESIGN.md`](replay/experiment/DESIGN.md) | The design of the numerical experiment and the predictions fixed before it was run |
| [`CITATION.md`](CITATION.md) | How to cite the paper, EigenTrail and the data |

## Figures

The figures are converted to SVG from the figures of the paper. `main.py` does not redraw them; the scripts above compute the numbers they show.

| File | Figure |
|---|---|
| `figures/figure1_crossing.svg` | Figure 1 of the paper: the constructed crossing |
| `figures/figure2_bridge.svg` | Figure 2: the two spaces and the bridge between them |
| `figures/figure3_graph.svg` | Figure 3: the graph of the crossing |
| `figures/figure4_five_dates.svg` | Figure 4: two sequences that share every eigenvalue, every unsigned overlap of adjacent dates and the comparison of their endpoints |
| `figures/figure5_bounds.svg` | Figure 5: the crossing when each matrix is known only up to a region |
| `figures/figure6_near_tie.svg` | Figure 6: what a near tie leaves identified |
| `figures/treasury_figure1_blocks.svg` | Treasury application, Figure T1: the thirteen blocks of US Treasury yield changes |
| `figures/treasury_figure2_eigentrail.svg` | Treasury application, Figure T2: an eigentrail through the Treasury matrices |

## Layout

```
main.py             runs every script in its checking mode
requirements.txt    the environment
replay/             the paper's scripts, each with its stored output
replay/experiment/  the numerical experiment: design, scripts, results
data/raw/           the Treasury yields
data/               the table rows the scripts generate for the paper
numbers_v9.tex      the registry of computed numbers that replay/numbers_v9.py writes
figures/            the figures, SVG
docs/               the documents, Markdown
SHA256SUMS          checksums of every file but the dot files; verify with: sha256sum -c SHA256SUMS
CITATION.md         how to cite
```

The files of `data/` other than `data/raw/` and the file `numbers_v9.tex` are fragments that the paper's source reads; they are kept in that form because the scripts' checking modes compare against them byte for byte.

## Data

`data/raw/Irates_Rdatasets.csv` holds monthly zero-coupon yields of US Treasury securities, December 1946 to February 1991, from McCulloch and Kwon (1993), as distributed in the data set `Irates` of the R package Ecdat and mirrored by Rdatasets (`https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/csv/Ecdat/Irates.csv`). Its SHA-256 is `ab78614d96a4690b1ebb3894f0975b76ee571fdd071e861d9d564d601601a1bb`, and every script that reads it checks this first. It is the only outside data. Every other matrix is constructed by the scripts, the random ones from fixed seeds.

## Citation

See [`CITATION.md`](CITATION.md).
