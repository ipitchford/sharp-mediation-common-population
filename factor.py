"""Enclose the exact one-sided bound if only the composite bounding factor is known."""
from mediation import split, optimise, published, study, F
from examples import tables
from heapq import heappop,heappush
import csv
from pathlib import Path

def score(a,b,q,u,v,up):
    # u and v are reciprocal directional and outcome caps
    D=None if not u else 1/u
    c,_=split(a,b,None if up else D,D if up else None)
    if v:
        return sum(optimise(r,z,1/v,up)[0] for r,z in zip(c,q))
    val=0
    for r,z,m in zip(c,q,b):
        need=z*m
        for x,y in sorted(r,key=lambda p:(not p[1],p[0]/p[1] if p[1] else 0),reverse=up):
            take=min(y,need)
            val+=x*(take/y if y else int(up))
            need-=take
        assert need==0
    return val
def enclose(a,b,q,B,up,eps=F(1,10000)):
    B=F(B)
    if B<=1: raise ValueError('B must be >1')
    def v(u):return (1/B-u)/(1-u)
    sign=1 if up else -1
    best=sign*score(a,b,q,1/(2*B),v(1/(2*B)),up)
    queue=[]
    def push(l,r):
        bound=sign*score(a,b,q,l,v(r),up)
        if bound>best:heappush(queue,(-bound,l,r))
    push(F(0),1/B)
    n=1
    while queue and -queue[0][0]>best+eps:
        _,l,r=heappop(queue)
        mid=(l+r)/2
        best=max(best,sign*score(a,b,q,mid,v(mid),up))
        push(l,mid)
        push(mid,r)
        n+=2
        if n>100000:raise ArithmeticError('Budget exhausted')
    outer=max(best,-queue[0][0]) if queue else best
    return (best,outer,n) if up else (-outer,-best,n)
if __name__=='__main__':
    with open(Path(__file__).parent/'results'/'factor.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['table','complement_Y','side','BF','SW','exact_lo','exact_hi','nodes'])
        for name,arms in tables().items():
            for rev in [False,True]:
                a,b,q,*_=study(*([[(n-k,n) for k,n in r] for r in arms] if rev else arms))
                for up in [False,True]:
                    B=F(4,3)
                    sw=published(a,b,q,B,up)
                    l,h,n=enclose(a,b,q,B,up)
                    assert h-l<=F(1,10000)
                    w.writerow([name,rev,'upper' if up else 'lower',B,sw,l,h,n])
                    print(name,rev,up,*map(float,[sw,l,h]),n,flush=True)
                    if name=='MPP' and rev:assert h<sw if up else l>sw
