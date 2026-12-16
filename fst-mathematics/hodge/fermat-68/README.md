# Six Fermat curves of degree 68

[English preprint](Fermat68_en.pdf) · [Deutsche Fassung](Fermat68_ger.pdf) · [Zenodo 0.1](https://doi.org/10.5281/zenodo.25271437) · [All versions](https://doi.org/10.5281/zenodo.25271436)

## What is proved

Two groups of three Fermat curves give two cyclic quotients. The construction in Table 1 produces covering curves of negative canonical degree on their smooth models. The resulting correspondence supplies the last generator of an integral lattice of balanced multiplicities. This proves the rational Hodge conjecture for every finite product of complex Fermat hypersurfaces of degrees dividing 68.

Corollary 7 extends the argument to degrees of the form 2ᵃ·17ᵇ with a,b ≥ 0, including the stated Jacobian and weighted cases. The paper describes a direct argument independent of the general CM theorem. The integral basis is a fact about multiplicities. Both the general Hodge conjecture and the integral cycle problem lie outside this result. Independent scholarly review is pending.

## What can be checked

The [archive](Fermat68_checks.zip) is identical to the one on Zenodo. Its [unpacked files](Calculations/README.md) include all three exact calculations and their reference output. From this directory use Python 3.10 or later with assertions enabled.

```sh
python -B Calculations/Verify.py
```

[SHA256.tsv](SHA256.tsv) covers both TeX files, both PDFs, the archive and its ten members. These computations verify finite arithmetic. The geometric proof is in the manuscripts.

## Inhalt und Grenzen

Die beiden Dreiergruppen liefern über die Quotienten einen algebraischen Tensor. Zusammen mit sechzehn Flächenlisten erzeugt er das vollständige Gitter der ausgeglichenen Vielfachheiten. Der Hauptsatz behandelt die Teiler von 68. Korollar 7 behandelt höhere Potenzen von 2 und 17. Durchgehend geht es um rationale Zyklenklassen. Die allgemeine Hodge-Vermutung bleibt offen.

Die [deutsche Anleitung](Calculations/LIESMICH.md) beschreibt die Rechnungen und ihre Grenzen. Das Prüfprogramm benötigt nur die Standardbibliothek. Die beiden Sprachfassungen beschreiben den Einsatz von KI auf der letzten Seite.

Lukas Geiger · 16 December 2026 · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
