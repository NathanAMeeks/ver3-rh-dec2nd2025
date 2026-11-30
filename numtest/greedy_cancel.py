"""Show that small E is an artefact of ordering choice: antipodal pairs + greedy sign choice. [NUM]
Pairs (p_{2k}, p_{2k+1}) go to (lambda, -lambda); for each pair choose which of lambda/-lambda gets the larger weight
so as to shrink the running sum (greedy). This is a deliberately cancelling order, not a canonical one."""
import numpy as np, sympy
from lattices import leech_min, e8_shell
P = np.array(list(sympy.primerange(2, 3_000_000)), float)
def greedy(X, scale2, seed=0):
    Xf = X / np.sqrt(scale2); n = len(X)
    key = {tuple(r): i for i, r in enumerate(X)}; seen = np.zeros(n, bool); reps = []
    for i in range(n):
        if not seen[i]:
            j = key[tuple(-X[i])]; seen[i] = seen[j] = True; reps.append(i)
    reps = np.array(reps); np.random.default_rng(seed).shuffle(reps)
    w = np.sqrt(np.log(P[:n])); d = w[0::2] - w[1::2]          # negative: first prime smaller
    order = np.argsort(-np.abs(d)); V = np.zeros(X.shape[1])
    for k, r in zip(order, reps):                               # largest |d| first
        v = abs(d[k]) * Xf[r]
        V = V + v if np.dot(V + v, V + v) < np.dot(V - v, V - v) else V - v
    return float(V @ V)
for name, X, s2 in [('E8 norm 2', e8_shell(2), 4.0), ('E8 norm 4', e8_shell(4), 4.0), ('Leech norm 4', leech_min()[1], 8.0)]:
    print(name, "greedy-cancelling E (3 seeds):", [f"{greedy(X, s2, s):.3e}" for s in range(3)])
for p in (1427, 18931, 2525000):
    print("pi(%d) = %d" % (p, sympy.primepi(p)))
print("p_240, p_2160, p_196560 =", sympy.prime(240), sympy.prime(2160), sympy.prime(196560))
