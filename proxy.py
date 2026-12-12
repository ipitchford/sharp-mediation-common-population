"""Certified MPP sensitivity analysis with Smith & VanderWeele's mediator risk ratio.

Run python proxy.py to regenerate results/proxy.csv. No external dependencies.
The event is the *mediator* value whose conditional risks are bounded in each
exposure arm. Changing that event changes the sensitivity assumption.

All calculations use exact fractions. For fixed armwise risk intervals, splitting
onto their endpoints and coupling the two arms antitonically simultaneously
maximises spread for both outcome problems. At a branch-and-bound node, using
the smallest lower and largest upper endpoint gives a valid outer relaxation.
Using a single anchor in each arm gives an inner value in the sharp closure.
"""
from fractions import Fraction as F
from pathlib import Path
import csv
import heapq
from itertools import product
from mediation import optimise, study
from examples import tables


def columns(p, t, x0, x1, y0, y1):
    """Couple the two endpoint distributions at fixed means p and t."""
    hx = (p - x0) / (x1 - x0) if x0 != x1 else F(0)
    hy = (t - y0) / (y1 - y0) if y0 != y1 else F(0)
    assert 0 <= x0 <= p <= x1 <= 1 and 0 <= y0 <= t <= y1 <= 1
    assert 0 <= hx <= 1 and 0 <= hy <= 1
    # x high on left, y high on right.
    rows = [(min(hx, 1 - hy), x1, y0), (min(1 - hx, hy), x0, y1)]
    if hx + hy > 1:
        rows.append((hx + hy - 1, x1, y1))
    elif hx + hy < 1:
        rows.append((1 - hx - hy, x0, y0))
    one = [(w*x, w*y) for w,x,y in rows if w and (x or y)]
    zero = [(w*(1-x), w*(1-y)) for w,x,y in rows if w and (x != 1 or y != 1)]
    return zero, one


def enclose(p, t, q, cap, G, upper, tol=F(1,10000000), target=None, limit=300000):
    """Enclose either endpoint, or stop early once it is separated from target.

    p, t are the shares of the coded event under control and treatment.
    q lists the two treated conditional risks in non-event, event order.
    cap bounds the mediator risk ratios and G the treated outcome risk ratios.
    Returns (lower bound, upper bound, count of visited boxes).
    """
    p,t,cap,G = map(F, (p,t,cap,G))
    q = list(map(F,q))
    if not (0 < p < 1 and 0 < t < 1 and min(cap,G) >= 1
            and len(q) == 2 and all(0 < v < 1 for v in q)):
        raise ValueError('Interior binary margins and risks, caps at least one required')
    if tol <= 0:
        raise ValueError('Tolerance must be positive')
    if cap == 1 or G == 1:
        v = (1-p)*q[0]+p*q[1]
        return v,v,0
    # Always maximise a signed value, including when seeking the lower endpoint.
    sign = 1 if upper else -1
    def score(a,b,c,d):
        cols = columns(p,t,a,cap*b,c,cap*d)
        return sign*sum(optimise(column,v,G,upper)[0] for column,v in zip(cols,q))
    root = (p/cap, min(p,1/cap), t/cap, min(t,1/cap))
    best = max(score(x,x,y,y) for x,y in product(root[:2],root[2:]))
    queue = []
    visited = 0

    def insert(box):
        nonlocal best, visited
        visited += 1
        outer = score(*box)
        if outer > best:
            a,b,c,d = box
            x,y = (a+b)/2,(c+d)/2
            inner = score(x,x,y,y)
            assert inner <= outer
            best = max(best,inner)
            if outer > best:
                heapq.heappush(queue,(-outer,box))
    insert(root)
    while queue:
        bound = -queue[0][0]
        if target is not None:
            if best > sign*target or bound < sign*target:
                break
        elif bound - best <= tol:
            break
        if visited >= limit:
            raise ArithmeticError('Box budget exhausted; no certificate claimed')
        _,(a,b,c,d) = heapq.heappop(queue)
        if (b-a)*(root[3]-root[2]) >= (d-c)*(root[1]-root[0]):
            x=(a+b)/2
            insert((a,x,c,d))
            insert((x,b,c,d))
        else:
            y=(c+d)/2
            insert((a,b,c,y))
            insert((a,b,y,d))
    outer = max(best,-queue[0][0]) if queue else best
    return (best,outer,visited) if upper else (-outer,-best,visited)


def threshold(p,t,q,target,tol=F(1,100000)):
    """Bracket the smallest common cap permitting target in the sharp closure."""
    p,t,target=map(F,(p,t,target))
    q=list(map(F,q))
    if tol <= 0:
        raise ValueError('Tolerance must be positive')
    baseline=(1-p)*q[0]+p*q[1]
    if target == baseline:
        return F(1),F(1),0
    upper=target>baseline
    visited=0
    def feasible(cap):
        nonlocal visited
        lo,hi,n = enclose(p,t,q,cap,cap,upper,target=target)
        visited += n
        if not (target < lo or target > hi):
            raise ArithmeticError('Inconclusive threshold comparison')
        return (lo>target) if upper else (hi<target)
    lo,hi=F(1),F(2)
    while not feasible(hi):
        lo,hi=hi,2*hi
        if hi>2**16:
            raise ArithmeticError('No crossing found in search range')
    while hi-lo > tol:
        mid=(lo+hi)/2
        if feasible(mid):
            hi=mid
        else:
            lo=mid
    return lo,hi,visited


def outward(f, up, places=9):
    scale=10**places
    n = -((-f*scale)//1) if up else (f*scale)//1
    return f'{n//scale}.{n%scale:0{places}d}'


def calculate():
    a,b,q,control,obs,treated=study(*tables()['MPP'])
    for event in (1,0):
        p,t,r=a[event],b[event],[q[1-event],q[event]]
        for cap in (F(2),F(8,5)):
            for up in (False,True):
                tol=F(1,10000000) if cap==2 else F(1,1000000)
                lo,hi,n=enclose(p,t,r,cap,cap,up,tol)
                assert hi-lo<=tol
                yield ['MPP',event,'upper' if up else 'lower',str(cap),'',outward(lo,False),outward(hi,True),n]
        for name,target in [('NDE_null',control),('NIE_null',treated)]:
            lo,hi,n=threshold(p,t,r,target)
            assert hi-lo<=F(1,100000)
            yield ['MPP',event,name,'',str(target),outward(lo,False),outward(hi,True),n]


if __name__=='__main__':
    rows=[]
    for row in calculate():
        rows.append(row)
        print(*row, flush=True)
    path=Path(__file__).parent/'results'/'proxy.csv'
    with path.open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['study','mediator_event','quantity','equal_cap','target','lower_certificate','upper_certificate','boxes'])
        w.writerows(rows)
