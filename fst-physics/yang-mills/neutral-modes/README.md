# Neutral modes on Wilson lattices with magnetic center flux

Lukas Geiger · 16 December 2026 · first preprint (0.1)

[English PDF](NeutralModes_en.pdf) · [Deutsche Fassung](NeutralModes_ger.pdf) · [Version DOI](https://doi.org/10.5281/zenodo.25294723) · [All versions](https://doi.org/10.5281/zenodo.25294722)

Consider a spatial magnetic twist across a short circle and a long circle of length M. The time direction keeps the usual isotropic Wilson action. At fixed sufficiently large Wilson coefficient and fixed allowed short circumference, the smallest nonzero energy in the electrically neutral sector is at most C/M² in three Euclidean dimensions and C/M³ in four, along the sizes in Section 1. In four dimensions the other long spatial circumference must be at least M. At least cM distinct momentum sectors then have excitations below C/M.

The argument bounds a one-step quadratic form. A pair of loop traces with growing separation detects low-energy spectral weight. The paper does not establish a local neutral gap for the untwisted vacuum or settle the continuum mass gap. The preprint describes its use of AI and awaits independent scholarly review.

## Reproduction

- [English source](NeutralModes_en.tex) and [German source](NeutralModes_ger.tex) use pdfLaTeX. Run twice for references.
- [Computational supplement](NeutralModes_checks.zip) and [extracted files](Calculations/README.md) contain seven finite checks. Run `python -B Verify.py` from `Calculations` with Python 3.12. The script uses the standard library and checks the output against [the reference text](Calculations/Output.txt).
- [SHA-256 manifest](SHA256.tsv) covers both PDFs, the TeX files, the archive and all twelve extracted files.
- [Package tests](../../../tests/test_ym_neutral_modes.py) check the archive, statements of scope and selected identities. They are separate from the mathematical arguments.

The preprint and its supplement are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
