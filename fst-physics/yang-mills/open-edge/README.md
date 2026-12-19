# Collapse of the static-pair gap at an open edge

Lukas Geiger · 19 December 2026 · preprint 0.1 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

[Read the English paper](Edge_en.pdf) · [Deutsche Fassung](Edge_ger.pdf) · [Download the checks](Edge_checks.zip)

A line of electric flux along an open edge has fewer adjacent plaquettes than a line in the next row. Over a long enough distance the second-order energy gain of moving into that row compensates for two extra links. The paper uses this effect to give a counterexample to the open-box part of Conjecture B′1 in [rStation Yang–Mills Paper 12, Section 7](https://rstation.ai/problems/yang_mills/papers/12).

The result concerns two static fundamental sources on a finite SU(2) lattice. The question for tori and the continuum mass gap lie outside its scope. The preprint describes the use of AI and the limits of the internal checks. Independent scholarly review is pending.

## Reproduce the checks

* [English TeX](Edge_en.tex) and [German TeX](Edge_ger.tex) are self-contained sources. Compile each with pdfLaTeX, repeating until the cross-references settle.
* [Calculations](Calculations/README.md) contains the unpacked supplement with Lean, two Python scripts, reference outputs and a checksum list. Lean checks the scalar crossing implication in Section VI, assuming the bounds on the compressed energies and the two ordered levels.
* Run `python test_edge.py` from this directory to verify [file sizes and hashes](SHA256.tsv), compare the ZIP with the unpacked supplement, check the two languages' displayed equations and recount the detours and flips. This check uses the Python standard library. The numerical Airy example in the supplement also needs NumPy and SciPy.
