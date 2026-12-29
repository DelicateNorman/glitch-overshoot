# Pulsar glitch overshoots with two prescribed rate moments

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions.

[Nine-page paper](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Check output](output.txt)

Do three distinct relaxation rates always suffice for the largest possible transient spin excess in the stated linear model? We prove that three rates are necessary and sufficient at sufficiently small positive variance. With only two rates, a positive overshoot is possible exactly below variance 19/40. The question about three rates over the whole interval remains open.

## Reproduction

Use Python 3.12 with assertions enabled.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install sympy==1.14.0 python-flint==0.9.0 mpmath==1.3.0
sh run.sh
~~~

[threshold.py](threshold.py) checks algebra for the two-rate threshold, moments and peak expansions. [certify.py](certify.py) uses exact rationals for all constraints and enclosing balls for a nonnegative Poisson series with explicit tail control. [replay.py](replay.py) evaluates the supplied examples by a separate pole and residue computation. Only the first time-domain computation is used for certified finite lower bounds. Neither is needed for the analytic theorem.

## Input and limitations

[cases.json](cases.json) contains fifteen examples. Each record has rational strings for sigma and time, with a list of triples giving reservoir weight, rate and initial lag as rational strings. The weights sum to one within the reservoir population. The code tests positivity at the time given and reports an enclosure of the excess divided by sigma cubed. It rejects nine modified records in default mode. Use a custom list with

~~~sh
python3 certify.py mycases.json
~~~

Failure to prove strict positivity may reflect insufficient precision. A single positive sample, even one with four rates, cannot by itself refute the proposed equality. A disproof needs a strict upper bound on all three-rate competitors at the same variance.

[design.py](design.py) regenerates the example file and overwrites it. The paper build needs Pandoc, TeX Live including newtx, latexmk and Poppler. Run in a fresh copy.

~~~sh
python3 design.py
sh rebuild.sh
~~~
