# Cross-Probability Links

**Partial objective chance and epistemic quantum states** · Yusuf Kaan Öğüt · Research preprint, December 2026

[Read the paper](paper/Cross-Probability-Links.pdf) · [LaTeX source](paper/main.tex) · [Check the examples](verification/README.md) · [Companion paper](https://github.com/basketktri-ux/fixed-path-readout-rigidity/tree/v1.0.0)

A detector runs in an empty laboratory. The mechanism fixes one path probability at $3/4$, yet changing the incoming marker changes the interference fringes. In what sense could that one number belong to the apparatus before anyone assigns a quantum state?

## The proposal

Specify the preparation, the time of conditioning, the test and which physical inputs may be replaced. If all those replacements preserve a prediction, the paper proposes treating it as a chance of that arrangement for an individual trial. The additional step from invariance to objective chance is an interpretive postulate. Someone who rejects it can still use every calculation in the paper.

The title acknowledges Emily Adlam and Carlo Rovelli’s [Cross-Perspective Links](https://doi.org/10.31389/pop.8). Their proposal concerns access to preserved records of events. The links studied here compare conditional predictions that can be specified before any outcome has been recorded.

## A test that does not assume the number in advance

Suppose two devices select runs at different rates. On each device, divide the probability of both selection and success by the probability of selection. This gives two conditional predictions.

- If these predictions agree for every common input, **including mixtures**, and the selection probabilities are nonproportional functions of that input, the common prediction must be constant.
- If the two selection probabilities are proportional, the common prediction may vary. Agreement on each of two pure inputs can also fail on a mixture.
- For a three-level input the paper gives a sufficient test using nine projectors and their 36 pairwise midpoints. The resulting 45 settings determine a quadratic residual in the exact model. The number of repeated trials needed for useful statistical precision is a different question.
- To ask whether a single number fits both branches, the nine projectors alone suffice. The [count-based fit](verification/fit.py) estimates the common value and bounds the error. It can run on synthetic examples or a CSV file.

Sections 2–5 give the proposal, the example and the test. Sections 6–7 consider state assignment, the choice of preparation history, QBism and physical records. The appendix asks how well a single finite-dimensional source can realize the states compatible with a path probability.

## One experiment, two questions

The [technical companion](https://github.com/basketktri-ux/fixed-path-readout-rigidity/blob/v1.0.0/paper/Fixed-Path-Readout-Rigidity.pdf) calculates exactly how well a common reader can guess the path from the marker. In one example the path probability is 0.75, a phase-informed reader can score 0.80 and the best common score is about 0.760016. The distinction between the path probability and a later guessing probability is important to the argument here. The interpretation does not depend on accepting the companion’s computer-assisted upper bound.

## Build and cite

With TeX Live including Latin Modern, TikZ, booktabs and natbib, run the following commands. The diagrams are embedded in the source.

```sh
cd paper
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
```

The generated [bibliography](paper/main.bbl) is also included. For the unchanged source, running pdfLaTeX three times with the supplied bibliography is sufficient. The local output is `main.pdf`.

Use the [citation metadata](CITATION.cff) or cite Yusuf Kaan Öğüt, *Cross-Probability Links: Partial objective chance and epistemic quantum states*, research preprint, version 1 (2026). [Versioned files](https://github.com/basketktri-ux/cross-probability-links/tree/v1.0.0).

This manuscript develops an earlier combined draft. It has not undergone independent peer review. The author originated the interpretive question and directed the project. OpenAI Codex contributed substantially to literature searches, formulation, derivations, checks, software and English drafting. The paper reports no experimental observations.

## Türkçe özet

Kimsenin izlemediği bir laboratuvarda, bir yolun olasılığı 3/4 olabilir mi? Bu çalışma, düzeneğin hangi kısımlarını sabit tuttuğumuzu ve neleri değiştirebildiğimizi açıkça belirlemeyi öneriyor. Bazı olasılıkların fiziksel düzeneğe ait olabileceğini, kuantum durumunun geri kalanının ise bilgiye bağlı kalabileceğini savunuyor. Ölçümlerle sınanabilecek değişmezlik koşuluyla ona yüklediğimiz felsefi anlamı ayrı ayrı tartışıyor.
