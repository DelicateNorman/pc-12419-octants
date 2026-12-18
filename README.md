# Finite families of qubit POVMs · PC-12419

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), 50% each.

[Paper](proof.pdf) · [Source](submission/proof.md) · [Log](log.md) · [Selected technical actions](trace/actions.jsonl) · [Results](check_output.txt)

Partial solution. Every family of k finite qubit POVMs is jointly measurable at visibility at least 1/2 + 1/(16(3k²−5k+3)−2). This follows by removing scalar mass locally in Renner's octants and then restoring the missing marginal probabilities. For four settings a conditional moment bound yields 55/(4+18√34). Both constructions return a parent. The optimal visibilities are not determined here.

## Reproducing the checks

From the repository root with Python 3.12.3, SymPy 1.14.0 and NumPy 2.5.5:

```sh
python3 -B submission/check.py
python3 -B submission/cells.py
```

The first uses exact arithmetic, with a slightly smaller rational visibility for the worked example. The second uses double precision to clip spherical octants, integrate cell areas and first moments, and verify three five-setting tetrahedral parents. The proofs are analytical; these examples are not the project's checker.

To rebuild the PDF with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with proofs, literature, writing, calculations and code. The action record contains selected timestamped technical excerpts and abbreviated results, including exploratory drafts, not a complete transcript.

## Sources

1. [Physics Commons PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419), extremal measurement incompatibility under depolarizing noise.
2. S. Designolle, M. Farkas and J. Kaniewski, [Incompatibility robustness of quantum measurements: a unified framework](https://arxiv.org/abs/1906.00448), Eq. (22).
3. M. J. Renner, [Compatibility of Generalized Noisy Qubit Measurements](https://arxiv.org/abs/2309.12290), especially Appendix C, Eqs. (C2)–(C5).
4. Q. Qian, [PC-12419 #2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963), [§5: variance and spherical bounds](https://github.com/QingyunQian/OpenProblemHunter/blob/0bb166bb4312419223c05d2d06c7d1ff554c19b1/problems/PC-012419-incompatibility/proof.md).
5. S. Designolle, [Most incompatible measurements and sum-of-squares optimisation](https://arxiv.org/abs/2509.10381), Eq. (27) and following discussion in the arXiv version.
6. J. Bavaresco et al., [Most incompatible measurements for robust steering tests](https://arxiv.org/abs/1704.02994), Table I.
7. E. Chitambar and Y. Zhang, [Destroying and Preserving Measurement Incompatibility over a Quantum Channel](https://arxiv.org/abs/2610.06642), Corollary 3.
