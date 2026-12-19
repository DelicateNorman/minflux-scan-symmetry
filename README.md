# When should a localization pupil break scan symmetry?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computational resources. 19 December 2026 UTC.

[16-page proof for review](proof.pdf) · [source](proof.md) · [literature and checks](log.md) · [37 selected research tool events](trace.jsonl)

We ask for the first scan radius at which imposing sixfold pupil symmetry (up to phase) loses worst-direction Fisher information per photon in a seven-exposure MINFLUX model. We bound the threshold between 0.002 and 1.6. At 1.9 a single threefold phase mask outperforms every admissible sixfold pupil by more than 65% of the sixfold optimum. The first threshold to within 0.01 remains open.

![Phase pupil, scan intensities and gradients, and certified bounds](pupils.png)

## Reproduction

Tested with CPython 3.12.3, python-flint 0.9.0 and NumPy 2.5.5.

```sh
python -B verify.py
python -B audit.py
```

- [Interval results](check_output.txt): the projection margin, upper checks on 4096 closed intervals for each inequivalent rotation sector at each radius, phase-only trials with analytic Taylor tails, and gains over a vortex at three small radii. See §§5–12 for the analytic steps.
- [Independent computations](audit_output.txt): disk quadrature, displacement of the normalized probabilities and four-point differences, and projection by angular permutations without Bessel functions. Two invalid masks are rejected. The sampled upper expressions in this check are diagnostics, not rigorous upper bounds.
- Neither program searches all smaller radii. The no-loss interval in §6 and the asymptotic optimum in §8 require proof. §§14–15 explain a finite moment formulation, including a discretization bound.

To rebuild the diagram and PDF use Matplotlib 3.11.2, Pandoc, pdfLaTeX and the packages in [layout.tex](layout.tex):

```sh
python -B figure.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, derivation, code and writing. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Source excerpts retain their original attribution.
