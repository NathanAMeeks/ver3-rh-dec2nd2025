# Ver3 RH Dec 2, 2025 draft

**Credit:** Nathan A. Meeks & Grok. The second LaTeX draft also lists Gemini (Google).

**Status:** Candidate, unrefereed. This repository does **not** prove the Riemann Hypothesis.

These are the December 2, 2025 drafts titled *A Leech-Lattice Kähler Deformation and the Li Positivity Criterion for the Riemann Hypothesis*, published here on November 29, 2026 at Nathan's request. They were stored on Google Drive as `Ver3 RH Dec2nd2025 Proof` and had not been posted to GitHub before.

The main theorem in both drafts is stated only if two conjectures hold:

- Conjecture A / centroid bound on the prime-weighted Leech shells
- Conjecture B / weighted theta Mellin identity (the error term \(H(s)\) is entire)

The drafts themselves say the result is conditional on those conjectures.

## Files

| File | What it is |
|---|---|
| `original/Ver3-RH-Dec2nd2025-Proof.txt` | Byte-for-byte copy of the Drive file |
| `drafts/leech-kahler-li-draft-a.tex` | First LaTeX draft (Nathan A. Meeks and Grok 4) |
| `drafts/leech-kahler-li-draft-b.tex` | Second LaTeX draft (Nathan A. Meeks, Grok 4, and Gemini). Some sections and appendices are marked redacted in the source. |
| `notes/centroid-bound-note.txt` | Short centroid-bound note that was stored after the drafts |

A block of webpage CSS that had been appended to the Drive file is omitted from the `.tex` files and the note. It is still in the original copy.

Nothing in these drafts has been refereed. No claim is made that either conjecture has been proved, or that RH follows from this work unconditionally.

## Numerical test (November 29, 2026)

`numtest/` is a numerical check of whether `E(n)` and `D(n)`, as defined in these drafts, track the Li coefficients `λ_n`. It is a test only. It is not a proof, and it does not make the drafts a proof of RH.

What it found, candidate and unrefereed:

- `D(n)` does not track `2λ_n`. On the Leech minimal shell, `D/(2λ_2)` is about `5.84×10^7`.
- `E(n)` depends on how primes are assigned to vectors. It ranged from about `2.6×10^{-3}` to `1.2×10^8` on that shell.
- The draft's `E(2) = 0.0864359` and the E8 energy table did not reproduce under the orders tested. The draft's described sort is not determined uniquely.
- Scripts, outputs, and the write-up are in `numtest/`. Rerun from that folder; see `numtest/README.md`.
