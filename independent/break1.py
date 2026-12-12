import sys
from pathlib import Path; _h = Path(__file__).resolve().parent; sys.path.insert(0, str(_h)); sys.path.insert(1, str(_h.parent))
from lp_oracle import vertices, outer
from mediation import study, bounds
from fractions import Fraction as Fr

a, b, q, p0, oi, p1 = study([(43, 308), (40, 63)], [(43, 439), (30, 54)])
af = [float(x) for x in a]; bf = [float(x) for x in b]; qf = [float(x) for x in q]
print('p0', float(p0), 'oi', float(oi), 'p1', float(p1))
for (D, H, G) in [(None, 2, 2), (2, None, 2), (2, 2, 2), (1.5, 3, 1.6), (None, None, 2)]:
    lo, hi = bounds(a, b, q, G=Fr(str(G)), D=None if D is None else Fr(str(D)), H=None if H is None else Fr(str(H)))
    d = 0 if D is None else 1 / D; h = 0 if H is None else 1 / H
    V = vertices(af, bf, d, h)
    ou, iu = outer(af, bf, qf, G, V, True); ol, il = outer(af, bf, qf, G, V, False)
    print(f'D={D} H={H} G={G} paper [{float(lo):.9f},{float(hi):.9f}] oracle inner [{il:.9f},{iu:.9f}] outer [{ol:.9f},{ou:.9f}] nV={len(V)}')
print('473/5441+20/159 =', float(Fr(473, 5441) + Fr(20, 159)))
