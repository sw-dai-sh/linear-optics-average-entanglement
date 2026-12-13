# Exact average-entanglement bound for two-mode parties in linear optics

**Status:** preliminary technical note, not peer-reviewed. q=2 case complete; q>=3 open.

## Result

For any n>=4 single photons injected one per mode into an arbitrary linear-optical network U(n), with Alice holding two output modes, Bob two output modes, and a third party (Harold) performing exact photon-number measurements on the remaining n-4 modes, the average conditional von Neumann entropy satisfies

    bar S <= log2 9 = 3.169925...

The bound is tight for every n>=4. Equality is attained by U4 + I_{n-4}, where U4 is built from two two-photon qutrit Bell pairs (mode pairs (1,3) and (2,4)).

## Scope

- M_A = M_B = 2;
- unbunched single-photon Fock input;
- Harold performs exact photon-number measurement;
- the conditional AB state is pure.

Not covered: M_A = M_B >= 3, bunched inputs, or other Harold measurements. The q>=3 cases remain open (the q=3 rank function is not log-concave; a simple three-pair construction only reaches log2 27 < log2 30).

## Reproduce

Requires Python 3 with numpy.

    python code/verify_theorem.py

The script constructs the explicit U4, verifies that Alice's reduced state is I_9/9 with entropy log2 9, and checks the upper bound on random networks for n=4,5,6.

## Files

- `paper/short-note.md` -- the note (Markdown);
- `code/verify_theorem.py` -- numerical verification;
- `code/exact_U4.py` -- original exact-construction script;
- `CITATION.cff`, `LICENSE`, `LICENSE-paper`.

## Relation to previous work

arXiv:1702.05209 introduced the multi-mode Alice problem and gave the n=4, M_A=M_B=2 bound log2 9, with numerical evidence up to n=7. This note proves the average-entropy bound for all n>=4 in the M_A=M_B=2 case and gives an exact equality construction. To our knowledge this all-n q=2 case has not been reported; a complete citation-chain check is pending.

## AI contribution / provenance

This work was carried out jointly by the human author and AI assistants. The human author selected the research direction, set the kill criteria, checked the literature, and verified all results. AI systems -- **DeepSeek**, **Qwen (通义千问)**, and **DeepSeek-V4.1-flash** -- contributed to derivations, code, literature search, and drafting. All mathematical claims and code were checked by the human author, who takes responsibility for the content. AI systems are not formal authors.

See `AI_USAGE.md` for details.

## Citation

If you use this note, please cite the repository and arXiv:1702.05209.

## License

Code: MIT (see `LICENSE`). Text/paper: CC BY 4.0 (see `LICENSE-paper`).