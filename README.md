# Two radial folds at the ferrofluid cancellation depth

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions (50% each). 19 December 2026. Full solution for review of [Physics Commons PC-90363](https://github.com/OpenRSI-Foundation/physics-commons/issues/3371).

[16-page proof](proof.pdf) · [Proof source](submission/proof.md) · [Outputs](check_output.txt) · [Work log](log.md) · [47 selected events](trace/actions.jsonl)

For the two signs at permeability 2, we obtain common leading constants

$$
 C=1.890101272778317\ldots,\qquad A=1.614252277481412\ldots
$$

in the depth and height scalings of the problem. The main step computes both pair tangencies of the effective cubic on a thin radial annulus. The scalar reduction retains parameter and height derivatives. A separate frozen-coordinate solve lifts the local graph to the requested physical space, and the fields have exponential tails. No assertion about global branches or dynamical stability.

## Reproduction

This is an analytic proof. No official checker specified. Use Python 3.12.3 with assertions enabled, python-flint 0.9.0 and mpmath 1.3.0. Run at the repository root.

~~~sh
python3 -I -B submission/balls.py
python3 -I -B submission/mixed.py
python3 -I -B submission/circles.py
~~~

[Ball bounds](submission/balls.py) check elementary expressions, the limiting double roots and changed factors. [Mixed input](submission/mixed.py) computes trilinear stresses from the moving-interface conditions with three distinct labels. [Angular test](submission/circles.py) checks two angular endpoints against an elliptic integral. The last two scripts are high-precision diagnostics, not proofs by numerical continuation.

Rebuild with Pandoc and pdfLaTeX including the packages in [style.tex](style.tex):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
~~~

## Sources

- [Our proposal note, §§2–13](https://github.com/DelicateNorman/ferrofluid-spot-fold/blob/c48a09abc4395979c1dd8d48aaf17131ea186ec5/proof.md): outer spots and analytic estimates.
- [Hill, Lloyd and Turner](https://arxiv.org/pdf/2003.12324v4): transmission problem and formal prediction.
- [Bramburger, Hill and Lloyd](https://arxiv.org/pdf/2404.14987v2#page=58): review of the open problem.
- [Groves, Lloyd and Stylianou](https://arxiv.org/pdf/1610.07760v1#page=23): comparison with the one-dimensional calculation.

Tools include OpenAI Codex (gpt-6.3-astra xhigh). The events have UTC timestamps, call summaries and output excerpts. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works retain their own terms.
