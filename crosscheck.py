"""Independent LP comparisons and rational invariant tests, using deterministic seeds."""
import numpy as np
from random import Random
from checks.vertices import bounds as oracle
from examples import *
rnd=Random(3212)
def check():
    err=0
    n=0
    for k in (2,3,4,5,7):
        for rep in range(10):
            def simplex():
                t=[rnd.randint(1,35) for _ in range(k)]
                return [F(v,sum(t)) for v in t]
            a,b=simplex(),simplex()
            if rep==0:a=b
            q=[F(rnd.randint(1,99),100) for _ in a]
            G=[F(rnd.randint(10,65),10) for _ in a]
            v=F(rnd.randint(11,37),10)
            w=F(rnd.randint(11,54),10)
            for D,H in [(v,None),(None,w),(v,w),(None,None),(F(1),w)]:
                p=np.array([float(y/x) for x,y in zip(a,b)])
                lo=0*p if H is None else p/float(H)
                hi=np.full(k,np.inf) if D is None else p*float(D)
                ans=oracle(a,b,q,lo,hi,G)
                exact=bounds(a,b,q,G,D,H)
                diff=max(abs(float(x)-y) for x,y in zip(exact,ans))
                assert diff<1e-7,(k,rep,D,H,diff)
                err=max(err,diff)
                n+=1
                assert exact==bounds(a[::-1],b[::-1],q[::-1],G[::-1],D,H)
                cols,s=split(a,b,D,H)
                assert sum(1 for z in s if z)<=1
                for c,x,y in zip(cols,a,b):
                    assert sum(u for u,_ in c)==x and sum(z for _,z in c)==y
                if k==2:
                    g=max(G)
                    if D and D>1:assert bounds(a,b,q,g,D,H)[0]>=published(a,b,q,g*D/(g+D-1),False)
                    if H:assert bounds(a,b,q,g,D,H)[1]<=published(a,b,q,g*H/(g+H-1),True)
    print(n,'comparisons of endpoint pairs with vertex LP; maximum absolute error',err)
    for name,arms in tables().items():
        a,b,q,*_=study(*arms)
        for D,H in [(2,None),(None,2),(2,2),(None,None)]:
            cols,_=split(a,b,D,H)
            for c in cols:
                for up in [False,True]:
                    for g in [F(6,5),F(2),F(5)]:
                        last=[0]*len(c)
                        for j in range(101):
                            r=optimise(c,F(j,100),g,up)[1]
                            assert all(x<=y for x,y in zip(last,r))
                            last=r
    print('Monotonicity checks passed for both studies over 101 risk values per column.')
if __name__=='__main__': check()
