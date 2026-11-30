"""Independent Li coefficients. [NUM]
Convention L1 (Li 1997 / Bombieri-Lagarias 1999, Keiper 1992):
  lambda_n = 1/(n-1)! d^n/ds^n [ s^(n-1) log xi(s) ] at s=1
           = sum_rho [1-(1-1/rho)^n]
  equivalently  d/dz log xi(1/(1-z)) = sum_{n>=0} lambda_{n+1} z^n  (expansion at s=1, z=0).
Convention H (s=1/2): log xi(1/2+t) = log xi(1/2) + sum_k c_k t^(2k)  (Taylor at the centre; odd terms vanish).
xi(s) = 1/2 s(s-1) pi^(-s/2) Gamma(s/2) zeta(s).  Computed with mpmath at 30 digits.
Cross-checks: lambda_1 closed form 1 + gamma/2 - log(4 pi)/2; and Bombieri-Lagarias/Coffey Stieltjes formula.
"""
import mpmath as mp, json, sys
mp.mp.dps = 30
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20

def logxi(s):
    return mp.log(mp.mpf(1)/2*s*(s-1)) - s/2*mp.log(mp.pi) + mp.loggamma(s/2) + mp.log(mp.zeta(s))

# method 1: Taylor of f(z)=log xi(1/(1-z)) at z=0 -> f = sum lambda_n/n z^n
f = lambda z: logxi(1/(1-z))
tc = mp.taylor(f, 0, N, method='quad', radius=mp.mpf('0.5'))
lam = [None] + [tc[n]*n for n in range(1, N+1)]

# method 2: Stieltjes-constant formula (Coffey 2004 / Bombieri-Lagarias 1999 Thm 2):
# lambda_n = 1 - n/2 (gamma + log pi + 2 log 2) + sum_{j=2}^n (-1)^j C(n,j)(1-2^-j) zeta(j) - sum_{j=1}^n C(n,j) eta_{j-1}
# with -zeta'/zeta(s) = 1/(s-1) + sum_{k>=0} eta_k (s-1)^k  (eta_0 = -gamma)
g = lambda t: -mp.zeta(1+t, derivative=1)/mp.zeta(1+t) - 1/t
etc = mp.taylor(g, 0, N, method='quad', radius=mp.mpf('0.5'))
eta = [c for c in etc]
lam2 = [None]
for n in range(1, N+1):
    s = 1 - mp.mpf(n)/2*(mp.euler + mp.log(mp.pi) + 2*mp.log(2))
    s += mp.fsum((-1)**j*mp.binomial(n, j)*(1-mp.mpf(2)**-j)*mp.zeta(j) for j in range(2, n+1))
    s -= mp.fsum(mp.binomial(n, j)*eta[j-1] for j in range(1, n+1))
    lam2.append(s)

# convention H
# Taylor of xi itself (entire, no branch cut), then series log: log xi(1/2+t) - log xi(1/2)
xi = lambda s: mp.mpf(1)/2*s*(s-1)*mp.pi**(-s/2)*mp.gamma(s/2)*mp.zeta(s)
K = 2*min(N,10)
a = mp.taylor(lambda t: xi(mp.mpf(1)/2+t), 0, K, method='quad', radius=mp.mpf('0.25'))
a = [mp.re(x)/mp.re(a[0]) for x in a]   # normalise a0=1
hc = [mp.mpf(0)]*(K+1)                 # log(1+u) series via h' = a'/a recursion
for k in range(1, K+1):
    hc[k] = (k*a[k] - mp.fsum(j*hc[j]*a[k-j] for j in range(1, k)))/k
cH = {2*k: hc[2*k] for k in range(1, min(N,10)+1)}

closed1 = 1 + mp.euler/2 - mp.log(4*mp.pi)/2
out = {"convention": "Li/Bombieri-Lagarias at s=1", "lambda": {}, "s_half_taylor_c2k": {}}
print("lambda_1 closed form:", mp.nstr(closed1, 25))
print(" n  lambda_n (Taylor)                 lambda_n (Stieltjes)              |diff|")
for n in range(1, N+1):
    d = abs(lam[n]-lam2[n])
    print(f"{n:2d}  {mp.nstr(lam[n],22):32s}  {mp.nstr(lam2[n],22):32s}  {mp.nstr(d,3)}")
    out["lambda"][n] = mp.nstr(lam[n], 20)
print("s=1/2 Taylor coefficients of log xi(1/2+t):")
for k, v in cH.items():
    print(f"  t^{k}: {mp.nstr(v,20)}"); out["s_half_taylor_c2k"][k] = mp.nstr(v, 20)
json.dump(out, open("li_coeffs.json", "w"), indent=1)
