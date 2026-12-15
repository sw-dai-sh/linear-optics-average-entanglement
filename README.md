# Average entanglement in linear optics: an all-q upper bound, equality rigidity, and the q=3 numerical window

**Status:** research note v0.3.3 / preliminary, not peer-reviewed. Updated 2026-12-15.

## Main results

1. **All-q upper bound.** For q output modes at Alice, q at Bob, n>=2q unbunched single photons, any U(n), with Harold measuring the remaining modes in the photon-number basis:

       bar S <= log2[ 3 * binom(2q-1, q-1) ]   (q>=2),   bar S <= log2 3   (q=1).

   This gives log2 3 (q=1), log2 9 (q=2), log2 30 (q=3), log2 105 (q=4). The per-m rank bound and its closed form are already in Proposition V.9/Table I of arXiv:1702.05209; the new part is the n>=2q averaging over Harold's outcomes (concave envelope + Jensen + E[m]=2q), which is strictly stronger than the n-dependent Table I bound for n>2q.

2. **Equality rigidity (new).** For every q>=1 and n>=2q, attaining the ceiling C_q forces n-2q photons to be deterministically in Harold's modes, the unitary to be block diagonal U_H(n-2q) direct-sum U_AB(2q), and the 2q-mode AB state to be tight. Hence the ceiling is attainable at n iff it is attainable at n=2q. This also gives structural lemmas for vanishing endpoint probabilities p0, pq.

3. **q=2 closure of Conjecture V.1.** The original paper already proves q=1 tightness (Theorem V.8) and q=2,n=4 tightness (Table I + Sec. V D); our n>4 bound closes the relative Conjecture V.1 for q=2. For q>=3 it remains open.

4. **q=3 numerical window and structural evidence.** A real orthogonal U(6) gives S=4.7783497578 > log2 27 = 4.7548875022, refuting the natural (but unpublished) extrapolation max bar S = q log2 3. Complex multi-start optimization raises the lower bound to 4.8046877951, so

       4.804687795 <= max bar S(q=3,n=6) <= log2 30 = 4.906890596.

   Diagnostics indicate that the k=3 block is the main obstruction: ratio3=|det M3|/(P3/10)^5 <= 0.7978 in 4190 local optimizations (target 1), N=Tr sqrt(rho_A) <= 5.3696 (target sqrt30=5.4772), purity Tr(rho_A^2) >= 0.0370186 in 1906 local optimizations (target 1/30=0.0333333). If one proves Tr(rho_A^2)>1/30, then N<sqrt30 follows; proving the numerical value >=0.0370186 would give N<=5.43358 and S<=4.87383 < log2 30. At P3=1/3, the largest singular value of M3 is numerically >= about 0.332 in a real O(6) constrained search (target 0.1826); the sum s3 of the three smallest eigenvalues of the k=3 block, which must equal 0.1 at tightness, reaches only about 0.0064 (real O(6)) or 0.0089 (complex U(6)) in constrained searches, i.e. P3 near 1/3 pushes the k=3 block towards rank 7.

5. **q=4 window.** For q=4,n=8,

       6.492789928 <= max bar S <= log2 105 = 6.714245518   (gap 0.2215; ratio 96.70%).

   The gap grows from q=3 to q=4 among best-known points; block-diagonal constructions give S(q)>=S_3+(q-3)log2 3 for q>=3.

## Scope and honest status

- Unbunched single-photon Fock input; exact photon-number measurement by Harold; conditional AB states pure.
- Analytic: all-q bound; equality rigidity; p0/pq lemmas; q=2 closure; q=1,2 tightness (the latter two largely in [1]).
- Numerical (not proofs): q=3 and q=4 windows, k=3 ratio3/purity/N bounds, n=7/8 tests.
- Open: prove N<sqrt30 (e.g. purity>1/30 or ratio3<1); determine whether max bar S(q=3,n=6)=log2 30; prove/disprove relative Conjecture V.1 for q>=3; classify q=2 tight solutions.
- A dimension count (target codimension 1325 vs 13 effective complex parameters for q=3) is a heuristic only: q=1 and q=2 already violate naive counting yet have tight constructions.

## Reproduce

Python 3 with numpy is sufficient. From the repository root:

    python code/verify_results.py
    python code/verify_general_q.py
    python code/verify_counterexample.py
    python code/verify_q3_lower_bound.py

`verify_results.py` loads all saved matrices and recomputes S, N, H, R, ratio3, purity, q=4 diagnostics, the n=7 decoupled state, the q=2 n=5 equality example and the p0=p6=0 block-diagonal example. `verify_general_q.py` checks the rank closed forms; `verify_counterexample.py` independently verifies the 4.778 counterexample; `verify_q3_lower_bound.py` recomputes the 4.804 lower bound.

## Files

- `paper/short-note.md` -- current note v0.3.0;
- `paper/short-note-v0.2.0-2026-12-15.md` -- archived previous version (all-q bound + q=3 counterexample);
- `paper/short-note-q2-2026-12-13.md` -- archived earlier q=2-only note;
- `code/qlib.py` -- fast Fock-state/entropy evaluator;
- `code/verify_results.py` -- unified verification of all data files;
- `code/verify_general_q.py`, `verify_counterexample.py`, `verify_q3_lower_bound.py`, `verify_theorem.py`, `exact_U4.py` -- earlier verification scripts;
- `data/` -- saved U(6), U(7), U(8) matrices (see paper and `verify_results.py` for values);
- `CITATION.cff`, `LICENSE`, `LICENSE-paper`, `AI_USAGE.md`.

## Relation to previous work (corrected 2026-12-15)

arXiv:1702.05209 (Stanisic, Linden, Montanaro, Turner, Phys. Rev. A 96, 043861 (2017)) introduced the multi-mode Alice problem. It proves q=1 tightness (Theorem V.8), q=2,n=4 tightness (Table I + Sec. V D), and the per-m rank bound (Proposition V.9/Table I); its Conjecture V.1 is the relative statement n>2q average <= n=2q maximum. It does not state a q log2 3 formula and does not give an n>=2q all-q average bound. The first author's 2020 Bristol PhD thesis restates Conjecture V.1 (Conjecture 2.5.11) and lists proving it as future work; it contains no all-q bound, no q=3 counterexample and no value above log2 27. No follow-up proving or disproving Conjecture V.1 was found. The data.bris dataset covers Figures 4,5,6 only; the value ~4.745 for M_A=M_B=3,n=6 is a digitization from Fig. 10 (about +-0.01), not an original data point. To our knowledge the all-q bound (n>2q part), the equality-rigidity theorem, the q=2 closure, and the q=3 counterexample are new.

## AI contribution / provenance

This work was carried out jointly by the human author and AI assistants. The human author selected the research direction, set the kill criteria, checked the literature, and verified all results. AI systems -- **DeepSeek**, **Qwen (通义千问)**, and **DeepSeek-V4.1-flash** -- contributed to derivations, code, literature search, and drafting. All mathematical claims and code were checked by the human author, who takes responsibility for the content. AI systems are not formal authors.

See `AI_USAGE.md` for details.

## Citation

If you use this note, please cite the repository and arXiv:1702.05209.

## License

Code: MIT (see `LICENSE`). Text/paper: CC BY 4.0 (see `LICENSE-paper`).