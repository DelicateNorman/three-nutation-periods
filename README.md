# Three stationary nutation periods are the limit

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal solution contributions of 50% each.

[Paper](proof.pdf) · [Text](proof.md) · [Original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/14318)

This supplement claims a complete answer for review. It includes the analytic reduction from the proposal and the new finite exclusion of five positive roots. The sharp bound is three at fixed momenta, on the open energy interval and for positive pole strengths and quadratic coefficient.

## Reproduction

Run from the directory containing this file, with assertions enabled. Tested on Python 3.12.3 with python-flint 0.9.0, SymPy 1.14.0 and NumPy 2.5.5.

~~~sh
sh run.sh > actual.txt
diff -u output.txt actual.txt
~~~

- [verify.py](verify.py) requires only python-flint. It constructs the sextic directly, derives the necessary tests, and applies polynomial substitutions to both branches of every split.
- [independent.py](independent.py) requires SymPy and NumPy. It translates the quartic, computes the sextic by another expression and uses integer matrices on dense arrays. The runner selects Python integer arithmetic for SymPy.
- [controls.py](controls.py) tests sign templates, strictness at the coordinate boundaries, substitutions and rejection paths in the first program.

Each proof program can run separately. They take no input and use no stored certificate. The [expected output](output.txt) is purely for comparison. The two implementations use the same mathematical criteria. The analytical arguments in the paper need human review.

See the [research record](log.md) and [selected code excerpts](actions.jsonl) for development. Exploratory fragments use earlier variable conventions and are superseded by the proof scripts.

To typeset the note using Pandoc and TeX Live, run

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~
