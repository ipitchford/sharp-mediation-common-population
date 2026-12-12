"""Random and adversarial attempts to break Theorem 2 of the manuscript (sharp range) with the independent oracle.
K=2: branch-and-bound outer and inner values. K=3: inner values only (lower bound on sharpness gap)."""
import sys, random, time
from pathlib import Path; _h = Path(__file__).resolve().parent; sys.path.insert(0, str(_h)); sys.path.insert(1, str(_h.parent))
from lp_oracle import vertices, outer, inner
from mediation import bounds
from fractions import Fraction as Fr

random.seed(20261212)
worst = 0.0; n = 0; t0 = time.time()
def rf(lo, hi, den=97):
    return Fr(random.randint(int(lo * den) + 1, int(hi * den) - 1), den)
def simplex(K):
    w = [random.randint(1, 60) for _ in range(K)]
    if random.random() < 0.3: w[random.randrange(K)] *= 15  # skewed
    s = sum(w); return [Fr(x, s) for x in w]
for trial in range(160):
    K = 2 if trial < 110 else 3
    a = simplex(K); b = simplex(K)
    G = random.choice([Fr(1), Fr(6, 5), Fr(3, 2), Fr(2), Fr(3), Fr(5)])
    q = []
    for i in range(K):
        mode = random.random()
        if mode < 0.15: q.append(Fr(1) / G)  # at anchor kink
        elif mode < 0.25: q.append(Fr(96, 97))
        else: q.append(rf(0.01, 0.99))
    D = random.choice([None, Fr(11, 10), Fr(3, 2), Fr(2), Fr(4)])
    H = random.choice([None, Fr(11, 10), Fr(3, 2), Fr(2), Fr(4)])
    lo, hi = bounds(a, b, q, G=G, D=D, H=H)
    af = [float(x) for x in a]; bf = [float(x) for x in b]; qf = [float(x) for x in q]
    d = 0 if D is None else 1 / float(D); h = 0 if H is None else 1 / float(H)
    V = vertices(af, bf, d, h)
    if K == 2:
        ou, iu = outer(af, bf, qf, float(G), V, True); ol, il = outer(af, bf, qf, float(G), V, False)
        gaps = [float(hi) - ou, ol - float(lo), iu - float(hi), float(lo) - il]  # positive first two = paper outside outer; last two = oracle attains beyond paper
        tag = 'B&B'
    else:
        iu = inner(af, bf, qf, float(G), V, True, grid=8); il = inner(af, bf, qf, float(G), V, False, grid=8)
        gaps = [iu - float(hi), float(lo) - il, float(hi) - iu, il - float(lo)]  # first two: oracle beats paper (break); last two: paper not attained by grid
        tag = 'inner'
    n += 1
    viol = max(gaps[:2])
    worst = max(worst, viol)
    if viol > 1e-6 or (K == 3 and max(gaps[2:]) > 1e-4):
        print('FLAG', tag, K, a, b, q, G, D, H, float(lo), float(hi), gaps)
print(f'{n} cases; worst violation of paper bound by oracle (or paper outside outer box) {worst:.2e}; {time.time()-t0:.0f}s')
