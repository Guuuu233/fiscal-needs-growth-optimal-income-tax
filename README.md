# Fiscal Needs, Growth, and Optimal Nonlinear Income Taxation

Dawei Liu, Shanxi Normal University. Version 1.0.0, December 2026.

The directory contains the paper, its LaTeX source and figures, and the programs behind its computer-assisted
steps, tables and figures.

## Summary

In the Mirrlees model with separable preferences and a constant Frisch elasticity e, let T(c) = -u'(c)/u''(c).

- If T' >= -e on the relevant range of consumption, higher fiscal needs do not lower the optimal wedge (the
  implicit marginal tax rate) of any skill type; if T' <= -e they do not raise it. Skills lie in a bounded
  interval, welfare weights are bounded and nonnegative, bunching is allowed and the change can be of any size.
  The same condition does not settle the direction of the optimal linear tax.
- With subsistence consumption and public spending a constant share of output, growth does not raise the
  wedge of any type. For other preferences with decreasing relative risk aversion the paper gives a sufficient
  condition for finitely many types without bunching and with strictly positive multipliers on the downward
  incentive constraints, and two examples in which growth raises the marginal rates of some types.
- With two types, no bunching and a strictly positive multiplier on the downward constraint, decreasing relative
  risk aversion is enough if the spending share is at most 1/(1+e). The bound cannot be relaxed.

The paper was written with substantial help from AI systems (Claude and ChatGPT) and has not been peer
reviewed; [AI_DISCLOSURE.md](AI_DISCLOSURE.md) describes who did what.

## Contents

| Path | |
|---|---|
| `paper/main.pdf`, `paper/main.tex`, `paper/figures/` | The paper, its source and figures |
| `code/` | Programs; [REPRODUCIBILITY.md](REPRODUCIBILITY.md) says what each one does |
| `audit/independent_smooth.py` | Certificate of Proposition 3(a), p = 100, written by ChatGPT (GPT-6.2); unchanged |
| `audit/pooled_welfare.py` | Second computation of the welfare cost in Section 6, written by ChatGPT (GPT-6.2); unchanged |
| `output/` | Stored output of the programs and the data of the figures |
| `run_all.sh` | Reruns all steps, or the ones named, in a scratch copy |
| `logs/` | Exit codes of the reference rerun |
| `requirements.txt`, `VERSIONS.txt` | Python packages with versions; other software |
| `SHA256SUMS.txt` | Checksums (`sha256sum -c SHA256SUMS.txt`) |

## Quick start

```sh
python3 -m venv /tmp/tax-env && . /tmp/tax-env/bin/activate      # optional
python3 -m pip install -r requirements.txt
sh run_all.sh /tmp/tax-rerun                          # all steps, under ten minutes
sh run_all.sh /tmp/tax-cert certify_discrete certify_continuous_e3 certify_linear_tax   # selected steps
```

A step whose software is missing is reported as NOT RUN and the script then ends with code 3.

## Literature consulted

Some related work was not available in full.

- Weymark (1987) and Simula (2010): abstracts and excerpts.
- Boadway and Jacquet (2008): the section on required revenue in excerpts.
- Brett and Weymark (2013): working-paper version.
- Ihori (1982), a companion of the two papers by Ihori cited here: not obtained, not cited.

## Licence

The paper, figures, stored outputs, logs and documentation are licensed under CC BY 4.0
([LICENSE-CC-BY-4.0.md](LICENSE-CC-BY-4.0.md)); the programs (`code/`, `audit/`, `run_all.sh`) under the MIT License
([LICENSE](LICENSE)). To cite the paper, see [CITATION.cff](CITATION.cff).
