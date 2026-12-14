# FST-DE · Dark energy as residual vacuum free energy

**Research preprint 1.14 · December 2026**
[English paper](FST-DE_DarkEnergy_Skeleton_v1_en.pdf) · [Deutsche Fassung](FST-DE_DarkEnergy_Skeleton_v1_de.pdf) · [Zenodo series](https://doi.org/10.5281/zenodo.19036235) · [Previous edition 1.13](https://doi.org/10.5281/zenodo.23093457)

## What is established?

For a positive density and fixed positive coefficients B, C and reference density ρ_Pl, the strictly convex function Φ(ρ) = A + Bρ ln(ρ/ρ_Pl) + Cρ² has exactly one minimizer. As C/B varies over positive values, the minimizer takes every value strictly between 0 and ρ_Pl/e. The minimum value also depends on the subtraction constant A. A physical calculation still needs to explain which quantity gravitates and how the coefficients are fixed.

The benchmark H₀²/(c²L) at L = 140 falls short by a factor of about 290. The canonical hilltop is unstable. The previously proposed slip of 5/4, lensing coefficient of 9/8 and stable-attractor interpretation remain withdrawn. The unscreened quasistatic slip tends to 1/2 for Φ/Ψ, with lensing response approximately 1/F under the conditions in the paper. Local screening, the horizon and ensemble, scalar evolution and tests against the official cosmological likelihoods remain open.

### Two checks added in this revision

* The logistic density and the shifted profile in [CRM Paper I, edition 8.5](https://doi.org/10.5281/zenodo.25166700) have different logarithmic derivatives. For separately conserved densities and the same finite parameters, w_log − w_CRM is 2κa/[3(exp(2κa)−1)] at κ,a > 0. Both stay below −1. The proposed QCD vacuum term involves a different assumption. No microscopic identification follows.
* A solar-system benchmark gives different equality points in two thin-shell approximations. The [calculation](screening_v114.py) and [reference output](screening_v114.json) give rational brackets for all 24 entries of Table 3. These are arithmetic checks using specified inputs. The [old exploratory summary](results/husawicki_mcmc_summary.txt) does not establish a local profile or an official likelihood result.

## Reproduce the table

From the repository root, with Python 3.10 or later, the first command uses only the standard library. The second requires pytest and checks both manuscripts, strict inequalities and boundary cases.

```sh
python fst-cosmology/dark-energy/screening_v114.py
python -m pytest -q tests/test_fst_de_v114.py
```

The script writes JSON to standard output. In each row, A1 and A2 use ε = 2.3 × 10⁻⁵, B1 and B2 use ε = 1.15 × 10⁻⁵. The digit gives the exponent index n. For D = R_env/R₀, compare |f_R0| with 2Φ☉ ε Dⁿ⁺¹ **before rounding**, with Φ☉ = 2.12 × 10⁻⁶ and the interior field set to zero. A strict pass requires a smaller value on the left. At D = 1 even 9.8 × 10⁻¹¹ exceeds both thresholds. The high-curvature approximation and a physical environment must be checked separately.

The [English source](FST-DE_DarkEnergy_Skeleton_v1_en.tex) and [German source](FST-DE_DarkEnergy_Skeleton_v1_de.tex) are self-contained apart from standard LaTeX packages. Run pdfLaTeX three times on each source in this directory with shell escape disabled. The two PDFs use distinct English and German destination names. The filename suffix `v1` denotes the series, with the edition identified above.

## Was ist bewiesen?

Für feste positive B, C und ρ_Pl besitzt die reduzierte Funktion genau einen Minimierer. Ändert man C/B, lässt sich jeder Wert im offenen Intervall (0, ρ_Pl/e) erreichen. Der Wert der Funktion am Minimum hängt zusätzlich von A ab. Ohne unabhängige Bestimmung der Koeffizienten und der gravitationswirksamen Größe bleibt offen, welche Dichte die Natur realisiert. Beim Vergleich mit L = 140 fehlt etwa ein Faktor 290. Auch die früheren Vorhersagen für Slip, Linsenwirkung und einen stabilen Attraktor bleiben zurückgezogen.

Version 1.14 korrigiert die Vorzeichen bei kinetischem Term und Fluidspur. Für die logistische Kurve und das verschobene Profil aus CRM I ergibt sich bei festen gemeinsamen Parametern die Differenz w_log − w_CRM = 2κa/[3(exp(2κa)−1)]. Sie hängt bei κ,a > 0 nicht vom Übergangszeitpunkt ab. Beide getrennt erhaltenen Dichten führen zu w < −1. Der Vergleich mit dem vorgeschlagenen QCD-Vakuumbeitrag klärt den mikroskopischen Ursprung der Dunklen Energie nicht.

Die Befehle oben reproduzieren Tabelle 3 und prüfen ihre 24 Werte. Für die Sonnenumgebung verwenden A und B zwei Näherungen mit verschiedenen Grenzen. Geprüft wird die strikte Ungleichung mit dem ungerundeten Wert. Das lokale Feldprofil, die physikalische Entwicklung des Skalarfelds, die Festlegung von Horizont und Ensemble sowie die Auswertung der offiziellen kosmologischen Likelihoods bleiben offen.

## History and licence

Version 1.12 corrected source identities. Version 1.13 revised the figure and the presentation of the research programme. This branch carries the original 1.13 files in a separate commit before the 1.14 changes. Earlier public editions remain available on Zenodo.

Lukas Geiger · [CC BY 4.0](../../LICENSE)
