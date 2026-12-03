# Replication: what `main.py` does and what a PASS establishes

`python main.py` runs the scripts of the paper *Carrying a principal component forward: eigentrails through dated covariance matrices* in the order of Supplement B, Section B4 (`SUPPLEMENT_B.md`), in one virtual environment (`../requirements.txt`, CPython 3.14). It first prints the interpreter and the versions of the three packages it finds beside the versions of `requirements.txt`, and compares the files with `../SHA256SUMS`; it stops if a listed file that the steps read (anything under `replay/` or `data/`, `numbers_v9.tex`, `requirements.txt`, `main.py`) is missing or changed, and prints a note and goes on if only a document or a figure is (`--no-verify` skips the comparison). It then runs each script from the top folder and prints one line for it. At the end it puts back the stored content of every file a script rewrote, also after an error or a time limit.

## The three kinds of step

**Scripts with a checking mode.** Most scripts write a file: a JSON output in `replay/`, or rows of a table in `data/`. Run with `--check`, such a script recomputes its output in memory, writes nothing, and requires the result to equal the stored file; it exits with an error otherwise. `main.py` adds `--check` to every script that has it, and the step is a `PASS` when the script exits without error. The comparison is exact, with three exceptions that the scripts state themselves, because the last digits of an eigenvalue or of a long sum depend on the machine and the linear algebra library: `replay/geometry_bridge.py` compares at 12 significant digits; `replay/experiment/radii.py` to within 1e-12; and `replay/experiment/experiment_run.py` compares the structure, every count, label and other integer or string exactly, every sum or other float within a relative 1e-9, and the arrays of the five-date pair within 1e-9 degrees. The three scripts run with `--eigentrail` also call EigenTrail 0.3.0 and require its own check of its report to pass; `replay/crossing13.py` and `replay/term_structure.py` keep EigenTrail's least route cost in their stored output, so the comparison covers it, and `replay/two_terminals.py` prints EigenTrail's reading.

**Scripts without a checking mode.** Five scripts have none, and `main.py` supplies the comparison.

- `replay/bypass_check.py` only asserts: it checks the threshold formulas against brute force on random dated graphs and fails on the first violation. It writes nothing.
- `replay/tendate_eigentrail.py` prints its result. The step passes when the printed text equals `replay/tendate_out.txt`, exactly or with every number within a relative 1e-9; the remark says which.
- `replay/proposition_checks.py`, `replay/experiment/margins.py` and `replay/experiment/experiment_score.py` rewrite their stored outputs. `main.py` compares each rewritten file with the stored one directly. A text or table file must be equal byte for byte. In a JSON file the keys, the lengths, every string, integer and boolean must be equal, and a float may differ by 1e-9, relative to its size and absolute below one; the remark then gives the number of floats that differ, the largest difference and the field it is in. A file that agrees stays in place for the steps that follow, which therefore read what this run computed; a file that does not agree is a `FAIL`, and the stored file is put back at once.

**The registry of numbers.** The last step, `replay/numbers_v9.py --check`, recomputes every computed number of the paper from the outputs then in place (the stored ones, or those of this run where a float differed within the tolerance), with the rounding direction recorded for each, and requires `numbers_v9.tex` to equal the result. A bound printed in the paper is therefore checked against what this run computed. `NUMBERS.md` lists the 199 numbers with their sources.

## What a complete PASS establishes

Each stored output equals what its script computes in this environment, exactly or within the stated tolerance, and every computed number and generated table of the paper equals what the scripts compute from those outputs. On another machine the last digits of a sum can differ; the remark of the step then says so, and the verdict is unchanged as long as the difference is within the tolerance.

It does not establish the theorems. Their proofs are in the paper and its Supplement; the scripts check them on examples (`replay/bypass_check.py`, `replay/proposition_checks.py`, `replay/carried_checks.py`, `replay/geometry_bridge.py`) and compute what the paper reports. It does not redraw the figures; `../figures/` holds them as converted from the paper. The numerical experiment is rerun in full by `replay/experiment/experiment_run.py --check` from its fixed seeds; its design and the predictions fixed before the run are in `../replay/experiment/DESIGN.md`.

## Verdicts and exit status

`PASS`: as above. `FAIL`: the script exited with an error or ran past the time limit, printed something other than its stored output, or rewrote a file that does not agree with the stored one; the remark gives the reason. `SKIP`: only with `--allow-missing`, for a step whose package is not installed. The exit status is 0 when no step failed and at least one passed, 1 otherwise, 2 when a package of `requirements.txt` is missing and `--allow-missing` was not given, and 3 when a file that the steps read is not the one `SHA256SUMS` lists.

## Output of a complete run

The complete run of 3 December 2026, in a fresh clone of a git repository made from these files, started with `python3.14 main.py --venv`, on Linux x86-64 with two processor cores (Intel Xeon, 2.1 GHz). The times are that machine's. On another machine a remark can report floats that differ within the tolerance.

```
creating .venv with python 3.14.6
installing requirements.txt in .venv
Carrying a principal component forward: eigentrails through dated covariance matrices
replication of the computed findings: 26 steps
python 3.14.6 at .venv/bin/python (virtual environment)
  eigentrail  0.3.0      requirements.txt: 0.3.0
  numpy       2.5.5      requirements.txt: 2.5.5
  scipy       1.18.1     requirements.txt: 1.18.1
SHA256SUMS: every listed file verified

 1/26  PASS    0.1 s  replay/bypass_check.py                         S2.1; any Python 3, no packages
         bypass check: 2405 interior labels on 400 random dated graphs; classes {'compulsory': 876, 'optional': 2809, 'absent': 3066, 'unreachable': 10084}; all five claims hold
 2/26  PASS    0.3 s  replay/two_terminals.py --eigentrail --check   S4
         check: two_terminals_table.tex reproduced
 3/26  PASS    6.0 s  replay/crossing13.py --eigentrail --check      Sections 1, 2, 4, 5; S5
         check: crossing13_out.json reproduced
 4/26  PASS   21.1 s  replay/term_structure.py --eigentrail --check  T1
         check: term_structure_out.json reproduced
 5/26  PASS    0.0 s  replay/ts_tables.py --check                    Table T1
         ts_blocks.tex equal
 6/26  PASS    0.0 s  replay/ts_tables_v9.py --check                 Tables T2 and T3
 7/26  PASS   32.6 s  replay/break1985.py --check                    T1 (Table T4)
         break1985_out.json and data/ts_break.tex equal
 8/26  PASS    0.4 s  replay/tailflip13.py --check                   Section 5.3, S5
         check: tailflip13_out.json reproduced
 9/26  PASS    0.4 s  replay/signed13.py --check                     Section 5.3, S2.3, S5
         signed13_out.json equal
10/26  PASS    2.4 s  replay/geometry.py --check                     Sections 4 and 9; S2.2, S2.5, S2.6
         check: geometry_out.json reproduced
11/26  PASS   84.5 s  replay/geometry_bridge.py --check              Section 3, S3.5 (SciPy; two minutes)
         geometry_bridge_out.json reproduced
12/26  PASS  135.6 s  replay/proposition_checks.py                   B1.1 (SciPy; a few minutes)
         replay/proposition_checks_out.json rewritten, equal byte for byte
13/26  PASS    2.0 s  replay/carried_checks.py --check               B1.2
         carried_checks_out.json equal
14/26  PASS    0.3 s  replay/edge_cases.py --eigentrail --check      B4: ties, one line, no route
         edge_cases_out.json reproduced: 6 cases, every asserted answer holds
15/26  PASS    0.4 s  replay/tendate_eigentrail.py                   Section 8, B3.1
         prints what replay/tendate_out.txt holds (equal)
16/26  PASS    9.4 s  replay/family_from_eigentrail.py --check       Section 8, B3.2
         check: family_out.json reproduced
17/26  PASS   47.5 s  replay/uncertain13.py --check                  Section 6.2, S6
         check: uncertain13_out.json reproduced
18/26  PASS    5.0 s  replay/datadriven.py --check                   Sections 2, 4, 5, 9; S2.3, S5, T1
         datadriven_out.json reproduced
19/26  PASS    5.7 s  replay/datadriven_regions.py --check           Section 6.2, S6
         datadriven_regions_out.json reproduced
20/26  PASS   15.8 s  replay/pc1_control.py --check                  T1
         pc1_control_out.json equal
21/26  PASS    0.3 s  replay/edges13.py --check                      Figure 3, S5
         edges13_out.json equal
22/26  PASS   30.6 s  replay/experiment/radii.py --check             Section 7, S7, B2
         radii.json reproduced; largest difference 8.9e-16
23/26  PASS    0.3 s  replay/experiment/margins.py                   S7, B2
         replay/experiment/margins.json rewritten, equal byte for byte
24/26  PASS  123.5 s  replay/experiment/experiment_run.py --check    Section 7, S7, B2
         experiment_results.json reproduced (0 floats differ, by a relative 0.0e+00 at most); 12 arrays of the five-date pair reproduced (largest difference 0.0e+00 degrees)
25/26  PASS    0.3 s  replay/experiment/experiment_score.py          S7, B2
         replay/experiment/experiment_scores.json rewritten, equal byte for byte; replay/experiment/experiment_tables.md rewritten, equal byte for byte
26/26  PASS    0.0 s  replay/numbers_v9.py --check                   every number; Tables 1, S5, B1-B3
         numbers_v9.tex equal

26 steps: 26 PASS, 0 FAIL, 0 SKIP in 525 s
```

## Checksums

`../SHA256SUMS` lists every file of the repository except itself and the two dot files, `.gitignore` and `.gitattributes`, which a copy made without hidden files loses and which no step reads. From the top folder, `sha256sum -c SHA256SUMS` verifies the listed files (on macOS, `shasum -a 256 -c SHA256SUMS`). `.gitattributes` asks git to keep every file byte for byte; without it, a checkout that converts line endings changes the text files, and `main.py` then stops.
