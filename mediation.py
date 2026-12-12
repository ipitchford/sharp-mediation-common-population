"""Sharp mediation bounds. Input exact fractions or integers; no dependencies.
Each atom in a column is (control mass, treated mass).
D=forward, H=reverse, G=within-mediator outcome risk spread. None omits a direction.
"""
from fractions import Fraction as F

def rat(x):
    return x if isinstance(x,F) else F(str(x))

def split(a,b,D=None,H=None,exit_caps=None):
    """Return the maximally informative columns and the forced diagonal flows."""
    a,b=list(map(rat,a)),list(map(rat,b))
    D,H=[None if d is None else rat(d) for d in (D,H)]
    if len(a)!=len(b) or min(a+b)<=0 or sum(a)!=1 or sum(b)!=1:
        raise ValueError('Each arm needs positive mediator shares summing exactly to one')
    if any(d is not None and d<1 for d in (D,H)): raise ValueError('cap below one')
    exits=[F(1)]*len(a) if exit_caps is None else list(map(rat,exit_caps))
    if len(exits)!=len(a) or any(not max(0,x-y)<=e<=1 for x,y,e in zip(a,b,exits)):
        raise ValueError("Infeasible mediator exit cap or wrong length")
    if D==1 or H==1:
        return [[(x,y)] for x,y in zip(a,b)],[F(0)]*len(a)
    d,h=[F(0) if z is None else 1/z for z in (D,H)]
    v=(1-d)/(1-d*h)
    cols=[[(x*v,y*h*v),(x*d*(1-h*v),y*(1-h*v))] for x,y in zip(a,b)]
    P=[sum(max(y-x,0) for x,y in c) for c in cols]
    N=[sum(max(x-y,0) for x,y in c) for c in cols]
    T=sum(P)
    assert T==sum(N)
    cut=[max(F(0),n-e) for n,e in zip(N,exits)]
    T1=T-sum(cut)
    S=[k+max(F(0),p+n-2*k-T1) for k,p,n in zip(cut,P,N)]
    for i,z in enumerate(S):
        if z:
            x,y=cols[i][0]
            u,w=cols[i][1]
            k=z/(x-y)
            j=z/(w-u)
            B=x*k+u*j
            assert 0<k<=1 and 0<j<=1 and B==y*k+w*j
            cols[i]=[(x*(1-k),y*(1-k)),(B,B),(u*(1-j),w*(1-j))]
        cols[i]=[(x,y) for x,y in cols[i] if x+y>0]
    return cols,S

def optimise(c,q,G,upper):
    """Return endpoint and conditional risks in input order. Greedy continuous knapsack."""
    q,G=rat(q),rat(G)
    if G<1 or not 0<=q<=1: raise ValueError('Invalid outcome risk or cap')
    b=sum(y for x,y in c)
    order=sorted(range(len(c)),key=lambda i:(c[i][1]==0,c[i][0]/c[i][1] if c[i][1] else 0),reverse=upper)
    top=min(q,1/G)
    candidates={q/G,top}
    w=0
    for i in order:
        w+=c[i][1]
        t=b*q/(b+(G-1)*w)
        if t<=top: candidates.add(t)
    ans=[]
    for t in candidates:
        rem=b*(q-t)
        r=[t]*len(c)
        for i in order:
            y=c[i][1]
            inc=min(rem/y,(G-1)*t) if y else ((G-1)*t if upper else 0)
            r[i]+=inc
            rem-=y*inc
        assert rem==0
        ans.append((sum(x*z for (x,y),z in zip(c,r)),r))
    return (max if upper else min)(ans)

def bounds(a,b,q,G,D=None,H=None,exit_caps=None):
    """Optionally cap each P(M0=i,M1!=i) as a population fraction."""
    cols,S=split(a,b,D,H,exit_caps)
    if len(q)!=len(b): raise ValueError('one treated risk per mediator level')
    gs=G if isinstance(G,(list,tuple)) else [G]*len(q)
    if len(gs)!=len(q): raise ValueError('one outcome cap per mediator level')
    return tuple(sum(optimise(c,u,g,up)[0] for c,u,g in zip(cols,q,gs)) for up in (False,True))

def study(C,T):
    """Each row is a pair (successes,total). Return control shares, treated shares,
    treated conditional risks, control risk, standardised risk, treated risk."""
    def shares(rows):
        n=sum(j for _,j in rows)
        if any(k<0 or k>j or j<=0 for k,j in rows): raise ValueError('Invalid counts')
        return [F(j,n) for _,j in rows],F(sum(i for i,_ in rows),n)
    a,p0=shares(C)
    b,p1=shares(T)
    q=[F(i,j) for i,j in T]
    if len(a)!=len(b): raise ValueError('provide same levels in same order')
    return a,b,q,p0,sum(x*r for x,r in zip(a,q)),p1

def published(a,b,q,B,up):
    """SW (2024), Thms 2 and 4, binary only. B denotes the corresponding factor."""
    assert len(a)==2
    z=[b[i]*q[i] for i in range(2)]
    f=[b[i]-z[i] for i in range(2)]
    t=[a[i]*q[i]*(B if up else 1/B) for i in range(2)]
    pair=(lambda x,y:min(x,y)) if up else (lambda x,y:max(0,x+y-1))
    v=sum(pair(z[i],a[i])+pair(t[i],b[1-i]) for i in range(2))
    s=[z[i]+a[i]-1+(min(1,t[j]) if up else t[j])+pair(a[j],b[j])+pair(f[i],a[j])+pair(t[i],b[j]) for i,j in [(0,1),(1,0)]]
    if up: return min(1,sum(t),v,*s,*(sum(z)+a[i]+f[i] for i in (0,1)))
    return max(sum(t),v,*s,0)
