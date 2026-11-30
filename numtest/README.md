# leech_li_numtest (2026-11-29) — Nathan A. Meeks & Grok. Numerical test only; not a proof; no RH claim.
Rerun (≈1 min total, numpy/sympy/mpmath):
  python3 li_coeffs.py 20   > li_coeffs.out   # λ_n two ways (+ s=1/2 Taylor coeffs) -> li_coeffs.json (~45 s)
  python3 lattices.py                         # Golay/Leech/E8 generation + verification
  python3 energy.py         > energy.out      # E, D under many orders -> energy_results.json
  python3 greedy_cancel.py  > greedy_cancel.out  # shows tiny E is reachable by choosing order; prime-index checks
Write-up: REPORT.md in this folder.
Requires: Python 3, numpy, sympy, mpmath.
