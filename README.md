# The Astroid Tower

*Lamé's envelope law, harmonic index composition, and the classical architecture of a four-cusped curve*

John Zachary Fitch (zack@internetuniverse.org) · ORCID [0009-0007-7953-1531](https://orcid.org/0009-0007-7953-1531)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25740814.svg)](https://doi.org/10.5281/zenodo.25740814)

**DOI:** [10.5281/zenodo.25740814](https://doi.org/10.5281/zenodo.25740814) (all versions; resolves to the latest). Release `v1.0.0` is archived as [10.5281/zenodo.25740815](https://doi.org/10.5281/zenodo.25740815).

The paper is [`astroid-tower.pdf`](astroid-tower.pdf), 19 pages. This repository also has the LaTeX source and the code.

## Abstract

A ladder of length 1 slides down a wall. The envelope of its positions, together with its mirror images, is the regular astroid |x|<sup>2/3</sup> + |y|<sup>2/3</sup> = 1. The ellipses on the same axes whose two semi-axes add up to 1 have the same envelope. Both facts come from a theorem that Lamé proved in 1818: if the semi-axes of a family of Lamé curves of index m move on a Lamé curve of index n, the envelope is a Lamé curve of index μ with 1/μ = 1/m + 1/n.

We use the theorem again and again, starting with the circle. This gives a sequence of curves, the tower, with the indices p<sub>k</sub> = 2/(2k+1). The astroid is the first curve after the circle, and one formula gives the volumes of the n-dimensional bodies with these indices. We also meet the astroid as a hypocycloid, as the image of the unit circle under a Laurent map, as a curve whose natural equation is that of a conic, and as a projective sextic. Its evolute is an astroid again, twice as large and turned by 45°. Each formal statement is marked as proved in this work or as classical, with its source.

## Files

| Path | What it is |
|---|---|
| `astroid-tower.pdf` | the paper |
| `astroid-tower.tex` | its LaTeX source |
| `astroid_tower.bib` | the bibliography |
| `code/` | the programs, with their stored outputs |

## Running the programs

Run any script in `code/` with `python <name>.py` (numpy, sympy, mpmath). [`code/README.md`](code/README.md) lists them and has two remarks on printed messages; `code/output/` has the stored outputs.

## Lean proofs

Results of this paper are proved in Lean 4 with Mathlib, in [`lean/AstroidTower`](https://github.com/johnzfitch/lean-proofs/tree/main/lean/AstroidTower) of the repository [`lean-proofs`](https://github.com/johnzfitch/lean-proofs). The `README.md` there says which statements are proved, where the formal statement differs from the paper, and what is not formalized.

## The source

The LaTeX source uses Etch & Sketch, my own LaTeX style, which is not public. So the PDF in this repository is the reference copy, and the source is here to be read.

## Use of AI

The paper says in its text what language models did in this work.

## License

The paper, its figures, the stored outputs and the data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the code is under the MIT License. See [`LICENSE`](LICENSE).
