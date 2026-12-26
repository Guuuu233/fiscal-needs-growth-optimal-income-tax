#!/bin/sh
# Reruns all programs, compares their output with output/, redraws the figures and rebuilds the paper.
# Usage: [PYTHON=python3] sh run_all.sh <scratch directory> [step ...]     (default: all steps; names as in the list STEPS below)
#   The scratch directory must not exist yet or must be empty, and must lie outside this package.
#   All files are written there; no existing file is deleted or overwritten.
# A certificate passes if its exit code is 0 and its output has the stored wording; numbers it prints are not compared.  Any other
# program passes if its exit code is 0 and its output equals the stored one up to rounding.  See code/compare_output.py.
# Exit code: 0 if every requested step passes; 1 if a step fails; 2 if the arguments are refused; 3 if no step fails but some
#   could not be run because software is missing (reported as NOT RUN).
set -u
fail() { echo "run_all.sh: $*" >&2; exit 2; }

STEPS="certify_discrete certify_continuous_e5 certify_continuous_e3 certify_continuous_mpmath_e5 certify_continuous_mpmath_e3 certify_linear_tax certify_upward gpt62_discrete check_identities check_continuous check_linear_example check_two_types_e05 check_two_types_e1 check_two_types_e2 check_two_types_conditions check_full_problem_1 check_full_problem_2 check_full_problem_3 check_full_problem_4 check_full_problem_5 check_full_problem_6 illustration_table illustration_growth illustration_figure welfare_cost gpt62_welfare test_failure_modes figures paper"
[ $# -ge 1 ] || fail "usage: sh run_all.sh <scratch directory that does not exist or is empty> [step ...]"
[ -n "$1" ] || fail "empty scratch directory name"
PKG=$(cd "$(dirname "$0")" && pwd -P) || fail "cannot resolve the package directory"

# Resolve and check the target before anything is written.
if [ -e "$1" ] || [ -L "$1" ]; then
  { [ -d "$1" ] && [ ! -L "$1" ]; } || fail "target exists and is not a plain directory: $1"
  W=$(cd "$1" && pwd -P) || fail "cannot enter the target directory: $1"
  NEW=0
else
  base=$(basename "$1")
  case "$base" in .|..) fail "invalid target name: $1" ;; esac
  parent=$(cd "$(dirname "$1")" 2>/dev/null && pwd -P) || fail "parent directory of the target does not exist: $1"
  W="$parent/$base"
  NEW=1
fi
case "$W/" in "$PKG/"*) fail "target overlaps the package directory: $W" ;; esac
case "$PKG/" in "$W/"*) fail "target contains the package directory: $W" ;; esac
if [ "$NEW" -eq 1 ]; then
  mkdir "$W" || fail "cannot create the target directory: $W"
else
  listing=$(ls -A "$W") || fail "cannot read the target directory: $W"
  [ -z "$listing" ] || fail "target directory is not empty: $W"
fi

shift
for w in "$@"; do case " $STEPS " in *" $w "*) ;; *) fail "unknown step: $w (steps: $STEPS)" ;; esac; done
[ $# -gt 0 ] || set -- $STEPS

cp -R "$PKG/code" "$PKG/audit" "$PKG/paper" "$PKG/output" "$W"/ || { echo "run_all.sh: copy into $W failed" >&2; exit 1; }
mkdir "$W/logs" "$W/new" "$W/tmp" || { echo "run_all.sh: cannot create directories in $W" >&2; exit 1; }
cd "$W" || { echo "run_all.sh: cannot change into $W" >&2; exit 1; }
PYTHON=${PYTHON:-python3}; PYTHONDONTWRITEBYTECODE=1
TMPDIR="$W/tmp"; MPLCONFIGDIR="$W/tmp"; OMP_NUM_THREADS=1; OPENBLAS_NUM_THREADS=1; MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE TMPDIR MPLCONFIGDIR OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS

"$PYTHON" -I -c "" > /dev/null 2>&1 || { echo "run_all.sh: cannot run $PYTHON" >&2; exit 3; }

bad=0; missing=0
note() { echo "$1" | tee -a logs/exit_codes.txt; }
lacks() {    # lacks <step> <module ...>: true, with a note, if a module cannot be imported
  l=$1; shift
  for m in "$@"; do "$PYTHON" -I -c "import $m" > /dev/null 2>&1 || { missing=1; note "$l NOT RUN (Python module $m is missing)"; return 0; }; done
  return 1
}
compare() { r=$("$PYTHON" -I code/compare_output.py "$@"); }
step() {     # step <words|exact|close> <name> "<modules>" <program> [arguments]
  k=$1; n=$2; mods=$3; shift 3
  # shellcheck disable=SC2086
  if lacks "$n" $mods; then return; fi
  "$PYTHON" -I -W ignore "$@" > "logs/$n.txt" 2> "logs/$n.err"; c=$?
  compare "$k" "logs/$n.txt" "output/$n.txt"; d=$?
  { [ "$c" -eq 0 ] && [ "$d" -eq 0 ]; } || bad=1
  note "$n exit=$c output: $r"
}
data() { compare close "$1" "$2" || bad=1; note "$1 data: $r"; }
simple() {   # simple <name> <command...>
  n=$1; shift
  "$@" > "logs/$n.txt" 2>&1; c=$?
  [ "$c" -eq 0 ] || bad=1
  note "$n exit=$c"
}

for n in "$@"; do case "$n" in
  certify_discrete) step words "$n" "mpmath flint" code/certify_discrete.py ;;
  certify_linear_tax|certify_upward) step words "$n" mpmath "code/$n.py" ;;
  certify_continuous_e?) step words "$n" flint code/certify_continuous.py ".${n#certify_continuous_e}" ;;
  certify_continuous_mpmath_e?) step words "$n" mpmath code/certify_continuous_mpmath.py ".${n#certify_continuous_mpmath_e}" ;;
  gpt62_discrete) step words "$n" "numpy scipy mpmath sympy" audit/independent_smooth.py ;;
  check_identities) step exact "$n" "" code/check_identities.py ;;
  check_continuous) lacks "$n" numpy scipy || { step exact "$n" "" code/check_continuous.py --save new/fig1_data.txt; data new/fig1_data.txt output/fig1_data.txt; } ;;
  check_linear_example) step exact "$n" mpmath code/check_linear_example.py ;;
  check_two_types_e05) step exact "$n" mpmath code/check_two_types.py .5 ;;
  check_two_types_e?) step exact "$n" mpmath code/check_two_types.py "${n#check_two_types_e}" ;;
  check_two_types_conditions) step exact "$n" mpmath code/check_two_types.py conditions ;;
  check_full_problem_?) step exact "$n" "numpy scipy clarabel" code/check_full_problem.py "${n#check_full_problem_}" ;;
  illustration_figure) lacks "$n" numpy scipy || { step exact "$n" "" code/illustration.py figure --save new/fig2_data.txt; data new/fig2_data.txt output/fig2_data.txt; } ;;
  illustration_*) step exact "$n" "numpy scipy" code/illustration.py "${n#illustration_}" ;;
  welfare_cost) step exact "$n" "numpy scipy" code/welfare_cost.py ;;
  gpt62_welfare) step close "$n" "numpy scipy" audit/pooled_welfare.py 5 20 ;;
  test_failure_modes) step exact "$n" "numpy scipy mpmath flint clarabel" code/test_failure_modes.py ;;
  figures) lacks figures numpy matplotlib || simple figures "$PYTHON" -I -W ignore code/make_figures.py output paper/figures ;;
  paper)
    if command -v latexmk > /dev/null 2>&1 && command -v pdflatex > /dev/null 2>&1; then
      # The copied PDF is moved aside so that the paper has to be rebuilt.
      simple pdf_aside mv paper/main.pdf paper/main.copied.pdf
      (cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex) > logs/latex.txt 2>&1; c=$?
      [ "$c" -eq 0 ] || bad=1
      # infwarerr is a package whose description contains the word "warning".
      if grep -v "^Package: infwarerr" paper/main.log | grep -qi "warning\|undefined\|multiply defined"; then r="warnings in paper/main.log"; bad=1; else r="no warnings"; fi
      note "latex exit=$c $r"
    else missing=1; note "paper NOT RUN (latexmk or pdflatex is missing)"; fi ;;
esac; done

if [ "$bad" -ne 0 ]; then echo "SOME STEP FAILED; see $W/logs" >&2; exit 1; fi
if [ "$missing" -ne 0 ]; then echo "INCOMPLETE: no step failed, but software is missing for some; see $W/logs/exit_codes.txt" >&2; exit 3; fi
echo "ALL REQUESTED STEPS PASS"
