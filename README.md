# Annual and daily modulation of a dark matter speed moment

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Paper](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Check output](output.txt)

The least visible fraction of the first differing speed moment behaves as a constant times the mth power of the ratio of daily to annual speed at fixed order. The paper gives the exact constant and asks whether its high-order exponential rate persists when the ratio also goes to zero. The remaining question concerns a joint limit. The upper bound used for that limit comes from a separate trial polynomial.

## Reproduce the checks

Use Python 3.12 with assertions enabled.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install sympy==1.14.0 mpmath==1.3.0
sh run.sh
~~~

- [clip_bound.py](clip_bound.py) uses only rational arithmetic and the standard library. It certifies the uniform trial by subdividing each boundary type into four intervals and taking the largest Bernstein coefficient.
- [sturm.py](sturm.py) verifies the strict bound independently on slightly longer arcs and chords. It uses rational parametrization and real polynomial root counts.
- [exact.py](exact.py) constructs harmonic polynomials from their planar data. It checks orders one through six, four damaged examples, and feasible upper bounds at a speed ratio of two to the power minus 24. The printed factor multiplies the fixed-order leading expression. Each comparison to 1.001 is done with rationals before display.
- [constants.py](constants.py) evaluates the reference integral using two rational sums and 100-digit numerical quadrature. The columns give m, the leading constant, its mth root, and the ratio to its large-order equivalent.

No finite table proves the proposed joint limit. The analytic results and their quantifiers are in the paper. To rebuild the PDF, run the following with Pandoc, TeX Live including newtx, latexmk and Poppler.

~~~sh
sh rebuild.sh
~~~

The additional [trace check](trace.py) tests the two finite transforms in Section 9. They give a sharp joint lower limit. Convergence still requires a matching upper estimate.
