"""Exact rational tests for a uniform guarantee on a given mediator prevalence range.
Certify sign of piecewise polynomials by cubic Bernstein subdivision.
All F,G > 1. No third-party dependencies.
"""
from fractions import Fraction as R
from pathlib import Path
import csv

def event_safe(F,G):
    F,G=R(F),R(G)
    # F*G-1 <= 2 F sqrt(G)
    return (F*G-1)**2 <= 4*F*F*G

def safe(m,F,G):
    m,F,G=R(m),R(F),R(G)
    assert 0<m<1 and F>1 and G>1
    if not event_safe(F,G):return False
    B=F*G/(F+G-1)
    def polynomial(t):
        d=1+(F-1)*t
        e=F-(F-1)*t
        lo=max(0,t*(d-F*m))
        hi=min((1-m)*e,t*(e-m))
        return (B-1)*(1-m)*d*e+(G-1)*(B*lo*e-hi*d)
    points=sorted({R(0),R(1),max(R(0),(F*m-1)/(F-1)),min(R(1),F*(1-m)/(F-1))})
    pending=[(x,y,0) for x,y in zip(points,points[1:])]
    while pending:
        x,y,k=pending.pop()
        a,b,c,d=[polynomial(x+(y-x)*j/3) for j in range(4)]
        if min(a,b,c,d)<0:return False
        # Bernstein controls P(x), (2s-t)/18, (2t-s)/18, P(y).
        s,t=27*b-8*a-d,27*c-a-8*d
        if 2*s>=t and 2*t>=s:continue
        if k>=80:raise ArithmeticError("Unresolved contact at requested cut")
        z=(x+y)/2
        pending.extend([(x,z,k+1),(z,y,k+1)])
    return True

def threshold(F,G):
    F,G=R(F),R(G)
    assert F>1 and G>1
    if not event_safe(F,G):return R(0),R(0)
    a,b=R(0),R(1)
    for _ in range(32):
        m=(a+b)/2
        if safe(m,F,G):a=m
        else:b=m
    assert (not a or safe(a,F,G)) and (b==1 or not safe(b,F,G))
    return a,b

if __name__=='__main__':
    with open(Path(__file__).parent/'results'/'prevalence.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['F','G','safe_through','unsafe_at','midpoint'])
        for v in ['1.1','1.5','1.6','2','2.47','3','4','4.4','5']:
            k=R(v)
            l,h=threshold(k,k)
            print(k,float(l),float(h))
            w.writerow([k,k,l,h if h else 'all positive limits fail',float((l+h)/2)])
