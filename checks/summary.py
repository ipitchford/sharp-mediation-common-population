"""Verify the summary-only corollary with exact nulls for both reported school ratios.
These auxiliaries are proof witnesses over varying tables, not empirical observations.
"""
from fractions import Fraction as R
from pathlib import Path
import sys, math
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from examples import study,tables
def check(t,direct,L,both):
    # A rational approximation to the extreme share. Verify each inequality exactly.
    f=L if both else R(10**6)
    beta=R(1,1+f*R(str(math.sqrt(float(L)))))
    alpha=f*f*beta/(1-beta+f*f*beta)
    if t<1:alpha,beta=beta,alpha
    v0=R(1,2)/L
    u,v=[v0*(1+(L-1)*w) for w in (alpha,beta)]
    assert (u/v-t)*(t-1)>0
    odds=alpha/(1-alpha)*(1/f if t>1 else f)
    prob=odds/(1+odds)
    a=R(1,2)
    for _ in range(150):
        c=a*(u-t*v)/((t-1)*(1-a))
        if c<min(u,v):
            b=a if direct else a*(u-c)/(v-c)
            x=[a*alpha/prob,a*(1-alpha)/(1-prob)]
            y=[b*beta/prob,b*(1-beta)/(1-prob)]
            if max(x+y)<1 and all((1-min(z))/(1-max(z))<=L for z in (x,y)):break
        a/=2
    else:raise ArithmeticError()
    assert min(x+y)>0 and all(max(z)/min(z)==f for z in (x,y))
    def avg(z):return z[0]*prob+z[1]*(1-prob)
    def score(z):return avg([z[0]*v0*L+(1-z[0])*c,z[1]*v0+(1-z[1])*c])
    assert (avg(x),avg(y))==(a,b)
    theta,p1=score(x),score(y)
    p0=theta if direct else (theta+1)/2
    obs=c+a*(v-c)
    assert theta==t*obs
    assert (p0==theta)==direct and (p1==theta)!=direct
    assert (obs/p0 if direct else p1/obs)==(1/t if direct else t)
def K_at_least(L,r):
    # (L+1/L+3-r) >= 2(sqrt(L)+1/sqrt(L)).
    left=L+1/L+3-r
    return left>=0 and left**2>=4*(L+1/L+2)
if __name__=='__main__':
    _,_,_,p0,o,p1=study(*tables()['MPP'])
    for direct,t in [(True,p0/o),(False,p1/o)]:
        r=max(t,1/t)
        lo,hi=R(1),R(4)
        for _ in range(42):
            v=(lo+hi)/2
            if K_at_least(v,r):hi=v
            else:lo=v
        assert not K_at_least(lo,r) and K_at_least(hi,r)
        print('Direct' if direct else 'Indirect','one-event infimum',float(r),'two-event bracket',float(lo),float(hi))
        for sign in [t,1/t]:
            for both,L in [(False,r),(True,hi)]:
                check(sign,direct,L+R(1,10**5),both)
    print('Eight ratio-only witness checks passed.')
