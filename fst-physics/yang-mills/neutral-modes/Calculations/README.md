# Neutral modes on Wilson lattices with magnetic center flux

Lukas Geiger · 16 December 2026 · preprint 0.1 · CC BY 4.0

Extract the archive into one directory and run `python -B Verify.py` with assertions enabled. Use Python 3.12 and the original LF line endings. There are no external packages, data downloads or installation steps.

The runner checks the SHA-256 manifest and executes seven scripts. It compares all standard output to Output.txt. A failed assertion, a subprocess error or a change in the reference output stops the run. The tests use exact integers and fractions. They check finite examples of the proof and do not simulate the Wilson measure.

- Twist.py computes ordered squares in finite subgroups of SU(3) and SU(5). Reversing the plaquette convention while keeping the translation fixed gives failures.
- Cycle.py lists cyclic labels modulo a common shift. It includes a trivial twist and examples with a nonzero division remainder. It also checks the orders of finite momentum progressions.
- Detour.py checks oriented products on every square, the strip comparison and the affected columns on three small two-dimensional tori.
- Clipping.py uses rational thresholds. It checks endpoint stability and the size of changes in sparse rows. The shorter rows test only the Lipschitz estimate.
- Clusters.py uses the same primitives. It compresses the two pairs of vertical columns that bound a stripe and the five sites around each isolated flip. It then performs the remaining mergers, erasures and replacements. Two starting orders may revisit the same test. The count is a count of tests.
- Fock.py compares two symbolic differentiations. The second test encloses exponentials with rational Taylor bounds for one-dimensional measures.
- Measurements.py checks the categorical probabilities and centered covariance forms on specified rays for four alphabets.

The proofs use no numerical inequalities inferred from the examples. The lower threshold for the coupling in the article is existential. The small finite groups and rows in these checks are not additional instances of its spectral theorem. Artificial intelligence assisted the development and testing of the code.
