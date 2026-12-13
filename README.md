# A unique aperture switch in Maxwell disk backflow

**Ronak Patel** · Avon Labs · Preprint v1.0.0 · 2026-12-13

[Read the paper (PDF)](maxwell-disk-backflow-aperture-switch.pdf) · [Markdown](MANUSCRIPT.md) · [Summary](SUMMARY.txt) · [Sources](SOURCES.md)

For a disk of radius half a wavelength, the angular order that maximizes reverse power switches from −3 to −2 exactly once as numerical aperture runs from 0.8 to 1. Both orders win at the switch, near **0.9625902853**. They send about **1.5162%** of total axial power backward through the disk. At this aperture, a small change in either direction from the half-wave radius increases the optimal fraction.

The earlier results at [aperture 0.8](https://doi.org/10.5281/zenodo.25143776) and [full aperture](https://doi.org/10.5281/zenodo.25145612) implied at least one tie. This paper proves uniqueness, locates the tie and describes its local dependence on radius. The radius result is local. Priority remains provisional.

## Replay the arithmetic offline

Use Python 3.10 or newer with the standard library. From the repository directory, run the following commands in a shell with `sha256sum` and `cmp`. No downloads, installation of Python packages or earlier certificates are needed.

```sh
sha256sum -c SHA256SUMS.txt
python3 -I -S -O -B replay.py > observed.txt
cmp REPLAY.txt observed.txt
```

A successful comparison prints nothing. [REPLAY.txt](REPLAY.txt) gives the expected output. The manifest covers every distributed file except itself.

- [cover.json](cover.json) supplies 10 wide intervals and 293 pairwise comparisons. Section 3 defines the integer scaling and ordering.
- [verify.py](verify.py) checks symmetric forms in a Bessel feature basis. [crosscheck.py](crosscheck.py) uses power moments and determinant signs. Each independently checks all 303 intervals and six local eigenvalue enclosures.
- [negative_controls.py](negative_controls.py) alters inputs in memory. Each verifier must reject all 12 mutations for the expected reasons.
- [replay.py](replay.py) checks all four scripts for assertions, true division and inexact literals, then runs the verifiers and controls.

These computations certify finite inequalities. The field reduction, spectral arguments and derivative estimates are written proofs in the paper.

## Rebuild the paper

[MANUSCRIPT.typ](MANUSCRIPT.typ) includes the diagram and both tables. The Markdown edition includes the tables and figure caption. The release build used Typst 0.14.2, Libertinus Serif and Liberation Sans. Identical fonts and compiler are needed for a byte comparison.

```sh
typst compile --creation-timestamp 1797138000 MANUSCRIPT.typ rebuilt.pdf
cmp maxwell-disk-backflow-aperture-switch.pdf rebuilt.pdf
```

## Attribution and review

Ronak Patel is the sole author. AI assisted with literature screening, problem selection, derivation, programming, verification, writing and typesetting. A separate AI system independently reviewed the proof and computations. This preprint has not undergone journal peer review.

The manuscript, figure, documentation and data are available under CC BY 4.0. The Python verification code is available under the MIT License. See [LICENSE](LICENSE).
