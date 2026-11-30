"""E(n), D(n) under many prime orderings. [NUM]  Nathan A. Meeks & Grok numerical test, 2026-11-29.
E(n) = || sum_{lambda in S_2n} sqrt(ln p_lambda) lambda ||^2 ,  D(n) = sum 2n ln p_lambda  (draft definitions).
Prime pools: 'all' = first |S| primes (2,3,5,..; draft B wording), 'odd' = first |S| odd primes (draft A wording).
"""
import numpy as np, json, sympy
from lattices import leech_min, e8_shell

primes_all = np.array(list(sympy.primerange(2, 3_000_000)), dtype=np.float64)
def pool(N, kind): return primes_all[:N] if kind == 'all' else primes_all[1:N+1]

def energy(X, scale2, order, p):
    """X integer coords (actual = X/sqrt(scale2)); order: permutation, k-th prime -> X[order[k]]"""
    w = np.sqrt(np.log(p))
    V = (w[:, None] * X[order]).sum(0)
    return float(V @ V / scale2), float(np.sqrt(V @ V / scale2))

def orders(X, types=None, nrand=20):
    n = len(X); out = {}
    lexa = np.lexsort(X.T[::-1]); out['lex_ascending'] = lexa
    out['lex_descending'] = lexa[::-1].copy()
    out['generation_order'] = np.arange(n)
    if types is not None:
        # draft proxy: (Golay type, sorted |coords|, tie-break). sorted|coords| is constant inside each Leech type,
        # so the key is decided entirely by the tie-break. Killing-form trace is undefined for a vector: omitted.
        sa = np.sort(np.abs(X), axis=1)
        for tb_name, tb in [('lex', X), ('revlex', -X), ('signs_then_lex', np.hstack([(X < 0).sum(1, keepdims=True), X]))]:
            keys = [tb[:, i] for i in range(tb.shape[1]-1, -1, -1)] + [sa[:, i] for i in range(sa.shape[1]-1, -1, -1)] + [types]
            out[f'draft_proxy_type123_tiebreak_{tb_name}'] = np.lexsort(keys)
        keys = [X[:, i] for i in range(X.shape[1]-1, -1, -1)] + [-types]
        out['draft_proxy_type321_tiebreak_lex'] = np.lexsort(keys)
    # antipodal-paired: lambda and -lambda get consecutive primes
    key = {tuple(r): i for i, r in enumerate(X)}
    seen = np.zeros(n, bool); pair = []
    for i in lexa:
        if seen[i]: continue
        j = key[tuple(-X[i])]; seen[i] = seen[j] = True; pair += [i, j]
    out['antipodal_paired'] = np.array(pair)
    rng = np.random.default_rng(20261129)
    for r in range(nrand): out[f'random_{r:02d}'] = rng.permutation(n)
    return out

def run(name, X, scale2, n, types=None, lam=None, nrand=20):
    N = len(X); res = {'shell': name, 'n': n, 'count': N}
    unw = X.sum(0) / np.sqrt(scale2); res['unweighted_centroid_norm'] = float(np.linalg.norm(unw))
    ords = orders(X, types, nrand)
    for kind in ('all', 'odd'):
        p = pool(N, kind); D = float((2*n*np.log(p)).sum())
        tri = float(np.sqrt(2*n) * np.sqrt(np.log(p)).sum())
        Es = {k: energy(X, scale2, o, p) for k, o in ords.items()}
        rnd = np.array([v[0] for k, v in Es.items() if k.startswith('random')])
        res[kind] = {'pmax': int(p[-1]), 'w_max': float(np.sqrt(np.log(p[-1]))), 'D': D,
                     'triangle_bound_on_norm': tri,
                     'E': {k: v[0] for k, v in Es.items()},
                     'random_E_min_median_max': [float(rnd.min()), float(np.median(rnd)), float(rnd.max())],
                     'var_w_times_N_times_norm': float(np.var(np.sqrt(np.log(p))) * N * 2*n)}
        if lam is not None:
            res[kind]['D_over_2lambda'] = D / (2*lam); res[kind]['D_minus_2lambda'] = D - 2*lam
    res['n6_sqrt_ln_n'] = float(n**6 * np.sqrt(np.log(n))) if n > 1 else 0.0
    return res

if __name__ == "__main__":
    lam = {int(k): float(v) for k, v in json.load(open('li_coeffs.json'))['lambda'].items()}
    out = []
    for n in range(1, 6):
        Y = e8_shell(2*n); out.append(run(f'E8 norm {2*n}', Y, 4.0, n, lam=lam[n]))
    # E8 cumulative-prime variant (primes continue across shells, lex order and random)
    t, X = leech_min()
    out.append(run('Leech norm 4 (min shell)', X, 8.0, 2, types=t, lam=lam[2], nrand=20))
    json.dump(out, open('energy_results.json', 'w'), indent=1)
    for r in out:
        print(f"\n== {r['shell']} n={r['n']} |S|={r['count']} unweighted centroid norm={r['unweighted_centroid_norm']:.3g}")
        for kind in ('all', 'odd'):
            d = r[kind]
            print(f"  [{kind} primes] pmax={d['pmax']} w_max={d['w_max']:.4f} D={d['D']:.6g} D/(2lam_n)={d['D_over_2lambda']:.4g} D-2lam={d['D_minus_2lambda']:.6g}")
            print(f"    triangle bound on ||V||={d['triangle_bound_on_norm']:.6g}  n^6 sqrt(ln n)={r['n6_sqrt_ln_n']:.4g}  heuristic random E ~ N*Var(w)*2n = {d['var_w_times_N_times_norm']:.4g}")
            for k, e in d['E'].items():
                if not k.startswith('random'): print(f"    E[{k}] = {e:.6g}   ||V||={np.sqrt(e):.5g}")
            print(f"    E[random x{sum(k.startswith('random') for k in d['E'])}] min/median/max = " + " / ".join(f"{v:.6g}" for v in d['random_E_min_median_max']))
