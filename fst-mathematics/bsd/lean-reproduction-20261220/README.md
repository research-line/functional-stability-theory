# Reproducing the Lean comparator run for the Birch and Swinnerton-Dyer rank statement

**Lukas Geiger · Reproduction dataset 1.0 · Run of 20 December 2026**
[Zenodo dataset 1.0](https://doi.org/10.5281/zenodo.25467246) · [Deutsch](README_de.md) · [Observations](results.json) · [SHA-256](SHA256SUMS)

This dataset records a formal comparison. It does not evaluate the conjecture. The comparator accepted the solution for `WeierstrassCurve.Affine.Rat.weakBSD` and reported that Lean’s default kernel accepted it. A separate `#print axioms` query reported exactly `propext`, `Classical.choice` and `Quot.sound`. The two checks used the same Lean installation. Nanoda was disabled. No independent second kernel was used.

The [formalization and submitted solution](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/lean) are upstream work. This dataset documents a separate run. It claims no proof, resolution of a Millennium Prize Problem or official recognition. The GitHub repository `research-line/functional-stability-theory` groups material on elliptic curves by topic. The run does not test functional stability theory.

## What was checked

Informal reading follows. The Lean source is authoritative. The [rank challenge](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/BSD.lean) asks for a meromorphic continuation of the L-series of each elliptic Weierstrass curve over ℚ, agreeing with the series on Re(s) > 3/2. Its order at 1 must equal the ℤ-rank of the rational point group. The [configuration](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/BSD.json) selects one theorem and no definitions to fill. The deliberate `sorry` in the target accounts for the one placeholder warning. The comparator checked the separate [solution module](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/OAI/NumberTheory/BSD/WeakBSD.lean).

Other [family 386 targets](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/docs/386.md), including separate Tate–Shafarevich finiteness statements, were outside this run. The rank target contains no formula for the leading coefficient over ℚ.

## Recorded observations

| Stage | Elapsed | Observation |
|---|---:|---|
| Small controls | 5 s | Matching statement accepted, altered statement rejected |
| Textual import scan | 2 s | 14,694 modules reached by the scan, 80,121,115 bytes |
| Solution build | 3 h 03 min 15 s | Lake reported 23,635 jobs |
| Comparator | 1 h 35 min 31 s | Challenge build reported 8,924 jobs. Default kernel accepted solution |
| Axiom query | 2 min 15 s | Exactly the three permitted axioms |

The positive control derived `n = a` from `n ≤ a` and `a ≤ n` for natural numbers. The negative control proved `n = n` under the same hypotheses and name, `testBound`. The comparator rejected the statement mismatch. This was a small, separate example. The control harness returned 0 because both outcomes were expected. Neither an unpermitted axiom nor a `sorry` in a solution was tested as a negative control.

Times are wall-clock intervals from UTC logs. The axiom query overlapped the comparator. All five listed stages returned 0. An earlier setup extraction failed and succeeded on retry. Job counts include dependencies and cached work. The compiled solution module had the same SHA-256 in the build, comparator and axiom-query logs. That digest identifies the module file in this build. It does not cover its dependencies.

## Dependency changes in the original run

The original `lake update` followed the project’s [build rules](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/lakefile.lean#L221-L396). The log records compatibility patches for 11 packages before dependency resolution and 16 afterwards. The two lists in `results.json` identify the packages. The [pinned patch directory](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/patches) contains the changes under `<package>-lean4341.patch`. The first group includes `iut` and `elliptic-curves`, the second includes `AINTLIB` and `ClassFieldTheory`.

The tracked manifest stayed unchanged. The Mathlib revision in `results.json` is its source pin. Mathlib is absent from both patch lists. These pins do not provide a complete record of the working trees after patching. The run did not retain a separate digest of the patched dependency trees. The project import scan cannot check those changes.

## Limits of this run

The solution had already been built in the same working directory when the comparator started. This departs from the [comparator’s fresh-environment assumption](https://github.com/leanprover/comparator/blob/d03acab154d269c06e60e4de7e4cc85deebff94b/README.md#L25-L55). Immediately before the solution build, comparison and axiom query, tests in the respective jobs confirmed that creating an AF_UNIX socket was denied. These were point-in-time checks. The run also relied on the project configuration, dependencies, a Mathlib cache, the sandbox and the Lean kernel. Recorded acceptance concerns the statement as written. The dataset does not assess how faithfully the definitions of L-series, meromorphic continuation, order and rank express the classical conjecture. It does not evaluate the upstream mathematical claims.

## Check the data

Use Python 3.10 or later in this directory. The first command checks the four file digests, timing arithmetic, recorded controls, target and reported verdict. The checker runs entirely offline. For the second command, first obtain the linked challenge, configuration and solution at the pinned revision. Save their original bytes under a local directory, preserving the three paths listed in `source_sha256` relative to `lean/`. The command compares these three files and checks the comparator configuration.

```sh
python3 check.py
python3 check.py --inputs /path/to/inputs
```

With a local checkout at `25d68c071b4859f800ddbe07a3d51f37830104d2` and unchanged LF line endings, run `python3 check.py --lean-dir /path/to/math/lean`. This also repeats the project import scan. Starting from the solution module, the scanner follows the first module on each recognized import line, excluding Mathlib, Lean and Std. It hashes sorted lines of the form `module SHA256` joined by LF without a final newline. The scan follows the original heuristic, which may count import-like lines in block comments and stops if a module outside the three excluded prefixes has no local file. This is a textual consistency check. It cannot certify Lean’s full dependency graph.

These checks do not invoke Lean or authenticate the original run. AI agents compared the selected values with the private run records. The selection covers the input, five main stages and controls. System logs contain operational details and remain private. Compiled modules, caches and third-party sources are excluded. Compare the files with the [Zenodo record](https://doi.org/10.5281/zenodo.25467246) before running the checker. Keep LF line endings. A checksum file distributed alongside the data cannot establish provenance by itself.

## Recommendation for a fresh comparison

This procedure differs from the recorded sequence. Use a fresh, isolated Linux environment with a systemd user session and an unprivileged account. In a separate environment, build Comparator and lean4export with Lean 4.34.1. Use the revisions in `results.json` and place `comparator`, `lean4export` and `landrun` on PATH. Follow the [project instructions](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/lean/ComparatorChallenges/README.md) and [comparator assumptions](https://github.com/leanprover/comparator/blob/d03acab154d269c06e60e4de7e4cc85deebff94b/README.md#L25-L55).

Take a clean [checkout](https://github.com/openai/math/tree/25d68c071b4859f800ddbe07a3d51f37830104d2) at the specified commit. Inspect the target, imports, build configuration and dependency pins before trusting them. Prepare dependencies in `lean/` without building the solution. If following the project’s `lake update` step, stop if the tracked manifest changes. Use `lake exe cache get` only if you trust the cache. Run the comparator first, with no prior solution build or axiom query in this environment. The systemd restriction blocks creation of Unix-domain sockets by the comparison process.

```sh
set -eu
git diff --exit-code HEAD -- lake-manifest.json lakefile.lean lean-toolchain
systemd-run --user --pty --property=RestrictAddressFamilies=~AF_UNIX \
  -E PATH="$PATH" --working-directory="$PWD" -- \
  lake env comparator ComparatorChallenges/BSD.json
```

After a successful comparison, perform the optional axiom query separately in an isolated environment with the solution module built.

```sh
printf '%s\n' 'import OAI.NumberTheory.BSD.WeakBSD' '#print axioms WeierstrassCurve.Affine.Rat.weakBSD' | lake env lean --stdin
```

Compare the verdict and axiom list above. A fresh build can differ in runtime and binary hashes. This recommended procedure has not been run as part of this release.

## Attribution and methods

Lukas Geiger commissioned the reproduction, authorised publication and is responsible for this release. The original dataset and checker are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The linked upstream projects retain their own licences. AI assistance covered execution and analysis of the run, extraction and checking of results, programming, writing and translation. AI agents compared the inputs with the pinned sources and reviewed the positive and negative controls. These consistency checks do not constitute an independent external audit.
