"""Extension test: exact rule for when the classical lower bound theta_obs/B(D,G) is sharp.
Claim: with only the forward cap D>1 (d=1/D), G>1 and interior risks, the classical bound is sharp iff
  for every level i with b_i >= d a_i:  b_i + (1-2d) a_i <= T,  T = sum_j (b_j - d a_j)_+ .
Binary mediator: sharp only when b_0 + (1-2d) a_0 = 1-d exactly.
Sufficient for any K: max_i [b_i + (1-2d) a_i] <= 1-d.
Exact rational arithmetic with mediation.py's bounds()."""
import sys, random
from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fractions import Fraction as Fr
from mediation import bounds, split

def B(s, G): return s * G / (s + G - 1)
def rule(a, b, d):
    T = sum(max(Fr(0), y - d * x) for x, y in zip(a, b))
    return all(y + (1 - 2 * d) * x <= T for x, y in zip(a, b) if y >= d * x)
random.seed(7)
agree = n = sharp = suff_ok = 0
def simplex(K):
    w = [random.randint(1, 40) for _ in range(K)]
    if random.random() < .4: w[random.randrange(K)] *= random.randint(2, 12)
    s = sum(w); return [Fr(x, s) for x in w]
for _ in range(3000):
    K = random.choice([2, 3, 4, 5, 6])
    a = simplex(K); b = simplex(K)
    D = random.choice([Fr(11, 10), Fr(3, 2), Fr(2), Fr(3), Fr(5)]); G = random.choice([Fr(6, 5), Fr(2), Fr(4)])
    q = [Fr(random.randint(1, 96), 97) for _ in range(K)]
    lo, _ = bounds(a, b, q, G=G, D=D)
    oi = sum(x * r for x, r in zip(a, q))
    classical = oi / B(D, G)
    is_sharp = (lo == classical)
    _, S = split(a, b, D, None)
    pred = rule(a, b, 1 / D)
    assert is_sharp == (max(S) == 0), (a, b, D)
    n += 1; agree += (pred == is_sharp); sharp += is_sharp
    d = 1 / D
    if max(y + (1 - 2 * d) * x for x, y in zip(a, b)) <= 1 - d: suff_ok += 1; assert is_sharp
    if K == 2:
        knife = (b[0] + (1 - 2 * d) * a[0] == 1 - d)
        assert is_sharp == knife
# knife-edge binary example where it IS sharp
D = Fr(2); d = Fr(1, 2); a = [Fr(1, 3), Fr(2, 3)]; b = [Fr(1, 2), Fr(1, 2)]  # b0 + 0*a0 = 1/2 = 1-d
lo, _ = bounds(a, b, [Fr(1, 5), Fr(2, 5)], G=Fr(2), D=D)
print('knife-edge example sharp:', lo == sum(x * r for x, r in zip(a, [Fr(1, 5), Fr(2, 5)])) / B(D, Fr(2)))
print(f'{n} random tables (K=2..6): rule agrees with exact sharp/non-sharp {agree}/{n}; sharp cases {sharp}; sufficient-condition cases {suff_ok} all sharp')
# School example, D=2 only
from mediation import study
a, b, q, p0, oi, p1 = study([(43, 308), (40, 63)], [(43, 439), (30, 54)])
lo, _ = bounds(a, b, q, G=Fr(2), D=Fr(2))
print('school D=G=2: classical', float(oi / B(Fr(2), Fr(2))), 'sharp', float(lo), 'rule says sharp:', rule(a, b, Fr(1, 2)))
