# Use of AI systems

This paper was produced with substantial participation of two AI systems, at the request and under the
direction of the author. Neither is listed as an author.

## Claude (Anthropic)

- Proposed the question after a literature search, derived the results and wrote the proofs.
- Wrote the programs, the interval certificates, the figures and the text, except for the two programs in `audit/`.
- Carried out the literature search and the internal checks.

## ChatGPT (GPT-6.2, OpenAI)

- Reviewed the work at four points, the last time with the complete paper and this package. The present version
  differs from the one it saw last by the small changes it asked for then.
- Certified a version of the example in Proposition 3(a) with piecewise constant relative risk aversion by
  applying a Krawczyk test to the full set of optimality conditions, an idea the certificate in this package
  takes over, and later certified the smooth version with its own program (`audit/independent_smooth.py`).
- Asked for the interval certificate of the linear-tax comparison.
- Solved the example in Proposition 3(b) and 431 random problems with all incentive constraints again with
  numerical programs of its own, with the same results.
- Pointed out that strict changes with a continuum of types need the assumption of no point mass of welfare
  weight at the bottom, that the approximation argument had to show that the approximating allocations stay in
  the domain of utility, that kinks in models with finitely many types arise only where another type is
  indifferent, and that two statements on what the examples show were too strong; asked for explicit
  assumptions in Propositions 1 and 4 and for changes to the programs.
- In the third review, found that the draft wrongly claimed a zero wedge of the highest type in every optimum and
  gave the counterexample now in Section 3 (certified here by `certify_upward.py`); asked that zero multipliers
  be excluded in Theorem 2 and Proposition 4, that negative linear tax rates be excluded, and that the welfare
  loss in Section 6, which had been computed from interpolated schedules, be computed again.
- In the last review, computed this loss with a program of its own that takes account of bunching at the bottom
  (`audit/pooled_welfare.py`), with the same result; asked for more precise wording on multipliers and on the
  computation of the loss, and for comparisons of output that do not depend on the machine.

It could not run all programs; REPRODUCIBILITY.md lists those that only Claude has run.

Since both systems contributed to the paper, their checks are technical checks and not independent review.

## The author

Dawei Liu initiated and directed the project, decided at each stage whether and how to proceed, and takes
responsibility for the content.

## Status

The paper has not been peer reviewed.
