"""Check where the transcribed bounds of [2] (mediation.published) coincide with the simple
Ding-VanderWeele terms theta_obs*B and theta_obs/B, for the two printed tables."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from fractions import Fraction as F
from mediation import study, published
def B(s, G): return s * G / (s + G - 1)
tabs = {'MPP': ([(43, 308), (40, 63)], [(43, 439), (30, 54)]),
        'LRC': ([(669, 751), (1081, 1167)], [(332, 365), (1426, 1523)])}
for name, (C, T) in tabs.items():
    a, b, q, p0, oi, p1 = study(C, T)
    for k in [F(11, 10), F(3, 2), F(2)]:
        Bk = B(k, k)
        up = published(a, b, q, Bk, True); lo = published(a, b, q, Bk, False)
        print(name, 'cap', k, 'upper', float(up), 'simple', float(min(1, oi * Bk)), up == min(1, oi * Bk),
              '| lower', float(lo), 'simple', float(oi / Bk), lo == oi / Bk)
