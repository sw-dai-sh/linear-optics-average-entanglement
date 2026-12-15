# Average entanglement in linear optics: exact q=1,2 results, an all-q upper bound, and a q=3 counterexample

**Status:** research note / preliminary, not peer-reviewed. Updated 2026-12-15.

## Main results

1. **All-q upper bound.** For q output modes at Alice, q at Bob, n>=2q unbunched single photons, any U(n), with Harold measuring the remaining modes in the photon-number basis:

       bar S <= log2[ 3 * binom(2q-1, q-1) ].

   This gives log2 3 (q=1), log2 9 (q=2), log2 30 (q=3), log2 105 (q=4).

2. **Tightness for q=1,2.** Explicit qutrit Bell-pair constructions attain log2 3 and log2 9.

3. **q=3 counterexample to the q log2 3 conjecture.** A real orthogonal U(6) gives

       S(rho_A) = S(rho_B) = 4.7783497578 > log2 27 = 4.7548875022.

   Further optimization gives the lower bound 4.8042434563, so

       4.80424346 <= max bar S(q=3,n=6) <= log2 30 = 4.906890596.

4. **Original Conjecture V.1 of arXiv:1702.05209** is relative (n>2q average <= n=2q maximum). It is proved for q=1,2; for q>=3 it remains open. The all-q bound is an absolute ceiling, not by itself a proof of the relative statement.

## Scope

- Unbunched single-photon Fock input;
- exact photon-number measurement by Harold;
- conditional AB states pure.

Not covered: bunched inputs or other Harold measurements. q=3 tightness and the relative Conjecture V.1 are open.

## Reproduce

Python 3 with numpy is sufficient.

    python code/verify_theorem.py
    python code/verify_general_q.py
    python code/verify_counterexample.py
    python code/verify_q3_lower_bound.py

`verify_theorem.py` checks the exact U4 construction and random q=2 checks; `verify_general_q.py` checks the closed-form rank lemmas; `verify_counterexample.py` independently verifies the q=3 U6 counterexample; `verify_q3_lower_bound.py` recomputes the 4.804 lower bound.

## Files

- `paper/short-note.md` -- current note (all-q bound, q=1,2 tightness, q=3 counterexample);
- `paper/short-note-q2-2026-12-13.md` -- archived earlier q=2-only note;
- `code/` -- verification scripts;
- `data/counterexample_U6.npy` -- the 4.778 counterexample U(6);
- `data/U6_best_4804.npy` -- the 4.804 lower-bound U(6);
- `CITATION.cff`, `LICENSE`, `LICENSE-paper`, `AI_USAGE.md`.

## Relation to previous work

arXiv:1702.05209 introduced the multi-mode Alice problem, gave the n=4, M_A=M_B=2 bound log2 9, and numerical evidence up to n=7; its Table I has an n-dependent dimensionality bound. This note proves an n-independent all-q upper bound, exact tightness for q=1,2, and a q=3 counterexample to the stronger q log2 3 guess. To our knowledge the all-q bound and the q=3 counterexample are new; a complete citation-chain check is pending.

## AI contribution / provenance

This work was carried out jointly by the human author and AI assistants. The human author selected the research direction, set the kill criteria, checked the literature, and verified all results. AI systems -- **DeepSeek**, **Qwen (通义千问)**, and **DeepSeek-V4.1-flash** -- contributed to derivations, code, literature search, and drafting. All mathematical claims and code were checked by the human author, who takes responsibility for the content. AI systems are not formal authors.

See `AI_USAGE.md` for details.

## Citation

If you use this note, please cite the repository and arXiv:1702.05209.

## License

Code: MIT (see `LICENSE`). Text/paper: CC BY 4.0 (see `LICENSE-paper`).