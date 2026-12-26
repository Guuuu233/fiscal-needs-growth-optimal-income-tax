# Reproducing the results

## Requirements

Python 3.12 or later with the packages in `requirements.txt`; VERSIONS.txt names other versions that gave the same results. Only `certify_discrete.py` and
`certify_continuous.py` need python-flint, only `check_full_problem.py` needs clarabel, and only
`audit/independent_smooth.py` needs SymPy. The certificates of Proposition 3(b) and of Sections 3 and 3.1 can be
checked with mpmath alone (`certify_continuous_mpmath.py`, `certify_upward.py`, `certify_linear_tax.py`), that of
Proposition 3(a) for p = 100 without python-flint (`audit/independent_smooth.py`). Rebuilding the paper needs a
TeX distribution with `latexmk`.

## Programs

| Program | What it does | Used in | Status | Time |
|---|---|---|---|---|
| `certify_discrete.py [p ...]` | three-type example, p = 100 and 40 | Prop. 3(a) | part of the proof | 7 s |
| `certify_continuous.py [e ...]` | example with a continuum of types, e = .5 and .3 | Prop. 3(b), Table 1 | part of the proof | 3 s each |
| `certify_linear_tax.py [part ...]` | the 67.5% threshold, negative rates included | Section 3.1 | part of the proof | 6 s |
| `certify_upward.py` | negative wedge of the highest type | Section 3 | part of the proof | 1 s |
| `certify_continuous_mpmath.py [e ...]` | second certificate, no shared code | Prop. 3(b) | independent check | 25 s each |
| `audit/independent_smooth.py` | second certificate by GPT-6.2, p = 100 | Prop. 3(a) | independent check | 12 s |
| `check_continuous.py [e ...]` | productivity +1%, +10%, +30% | Table 1, Figure 1 | floating point | 2 s |
| `check_linear_example.py` | optimal linear and nonlinear rates | Section 3.1 | floating point | 1 s |
| `illustration.py [table, growth, figure]` | calibrated economies | Section 6, Table 2, Figure 2 | floating point | 10 to 30 s each |
| `welfare_cost.py` | cost of leaving marginal rates unchanged | Section 6 | floating point | 20 s |
| `audit/pooled_welfare.py [5 20]` | the same by GPT-6.2, with bunching at the bottom | Section 6 | floating point | 35 s |
| `check_two_types.py [.5, 1, 2, conditions]` | construction of Prop. 4(c); conditions of Theorem 2 | | cross-check | 15 to 25 s each |
| `check_full_problem.py [block ...]` | Theorem 1 on 60,000 random draws in six blocks | Appendix D | cross-check | 20 s each |
| `check_identities.py` | identities in Section 4 and Appendix B in rational arithmetic | | cross-check | 1 s |
| `test_failure_modes.py` | the programs report failure when a claim is made false | | program test | 45 s |
| `make_figures.py DATA_DIR FIGURE_DIR` | Figures 1 and 2 | | | 1 s |
| `compare_output.py` | comparison of outputs for `run_all.sh` | | | |

Every program but the last two runs alone with `python3 -I code/NAME.py` and, without arguments, does everything it can do. A
program ends with exit code 0 only if every claim or check holds. The certificates compare intervals directly;
floating-point numbers serve only as starting values and in printed summaries.

## Full rerun

```sh
[PYTHON=python3] sh run_all.sh <new or empty directory outside this one> [step ...]
```

The script copies the package into the given directory and works only there. It runs the programs one after another,
compares their output with `output/`, redraws the figures and rebuilds the paper. Logs go to `<dir>/logs/`. The
names of the steps are in the list STEPS at the top of the script. No step takes more than about a minute here, and
where running time is limited the steps can be run a few at a time in separate directories.

What counts as a pass does not depend on byte-identical output:

- A certificate (`certify_*`, `gpt62_discrete`) passes if its exit code is 0 and the wording of its output is the stored one.
  The exit code rests on strict inequalities between intervals. Bounds, midpoints and numbers of subintervals that it
  prints may depend on library versions and are not compared.
- Any other program passes if its exit code is 0, the wording is the same and every number agrees up to one unit of its last
  printed digit. For the data of the figures and for `gpt62_welfare`, which prints all digits of floating-point
  numbers, the tolerance is 1e-5 in relative or 1e-7 in absolute terms.
- `check_full_problem.py` prints only verdicts to standard output. Case counts and extreme values, which can depend on
  the platform, go to standard error.
- The paper passes if LaTeX succeeds without warnings. The PDF can differ in its bytes when TeX or fonts differ.

Exit codes: 0 if every requested step passes; 1 if a step fails; 3 if no step fails but some could not be run
because a Python module, `latexmk` or `pdflatex` is missing (listed as NOT RUN); 2 if the target directory is refused
because it is not empty, is not a plain directory or overlaps this package. No existing file is overwritten or deleted.

The programs are started with `python3 -I`, which ignores packages installed with `pip install --user`. If a
module is reported as missing although it is installed, use a virtual environment or set PYTHON.

## Who has run what

All 29 steps have been run by Claude from an empty directory ([logs/exit_codes.txt](logs/exit_codes.txt)). In its own environment
ChatGPT (GPT-6.2) has run the two programs in `audit/`, `certify_continuous_mpmath.py`, `certify_linear_tax.py`,
`certify_upward.py`, `check_continuous.py`, `check_identities.py`, `check_linear_example.py`, `welfare_cost.py`,
`check_two_types.py conditions`, `illustration.py table` and `growth`, the figures and the paper, with the stored results; some of
these in the version before the last minor edits. The remaining steps have been run only by Claude, above all because
python-flint and clarabel were not available there: `certify_discrete.py`, `certify_continuous.py`, `check_full_problem.py`,
`check_two_types.py` for the three values of e, `illustration.py figure` and `test_failure_modes.py`.
