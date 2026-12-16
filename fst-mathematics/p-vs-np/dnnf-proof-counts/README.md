# Alternating proof counts in DNNF approximation

[English preprint](ProofTrees_en.pdf) · [Deutsche Fassung](ProofTrees_ger.pdf) · [Computational supplement](ProofTrees_checks.zip) · [Zenodo v0.1](https://doi.org/10.5281/zenodo.25288418) · [All versions](https://doi.org/10.5281/zenodo.25288417)

Lukas Geiger · 16 December 2026 · CC BY 4.0

## What the proof counts

A decomposable negation normal form (DNNF) can accept an input in more than one way. Count its unfolded accepting proof trees. Mark an accepted input according to whether the answer is right or wrong. What order of the two marks can a small circuit produce when inputs are sorted by count?

The paper constructs one explicit Boolean target family with logspace-uniform fan-in-two circuits of linear size and logarithmic depth. It also has separate constant-depth threshold circuits. For every fixed β strictly between zero and one, consider a DNNF of size at most exp(m^β) on m input bits. The bits are independent and their probabilities stay uniformly away from zero and one. The error is the probability of symmetric difference from the target.

| Advantage over random guessing | Required number of ordered intervals | Threshold for proof counts |
|---|---:|---:|
| Fixed positive constant | Ω(log² m) | Ω(log⁴ m) |
| 1/m | Ω(log² m) | Ω(log³ m) |
| exp(−m^β) | Ω(log² m) | Ω(log² m) |

The intervals are disjoint. The required mark alternates and each interval contains exponentially many inputs of that mark. Other inputs can coexist in the same interval. Either mark can start the sequence. Sections 36–47 also cover arbitrary subexponential sizes with different parameters. For fixed positive advantage, a fixed cap on the number of proofs per input on just one of the two types forces exponential size. Section 7 explains when projected counts are counts of witnesses and when they count pairs of a witness and a proof tree.

The results concern restricted representations. Two-sided DNNF approximation without count restrictions and P versus NP remain open here. The paper describes AI assistance. Independent scholarly review is pending.

## Verification

- [English instructions](Calculations/README.md) and [deutsche Anleitung](Calculations/LIESMICH.md) describe all fourteen checks. Run `python -B Calculations/Verify.py` with Python 3.12 and assertions enabled. The checks use the standard library and take longer than the repository tests.
- [Reference output](Calculations/Output.txt) and [script digests](Calculations/SHA256SUMS) are included. The finite computations test identities and reduced examples. The asymptotic statements have separate proofs.
- [SHA256.tsv](SHA256.tsv) records the source files, PDFs, archive and extracted copies. The [package tests](../../../tests/test_dnnf_proof_counts.py) check these bytes, both manuscripts, the arithmetic table, clipping and small spectra.
- The [English](ProofTrees_en.tex) and [German](ProofTrees_ger.tex) sources can be typeset twice with pdfLaTeX. The complete bibliography appears in each paper.
