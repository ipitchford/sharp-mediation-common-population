"""Exact interval proof for the simultaneous event and reverse movement restriction.
All bounds are proportions. Run from the manuscript directory with Python 3.
"""
from fractions import Fraction as R
from examples import tables, study
from pathlib import Path
import csv

def enclose(p,s,qE,qN,F,G,e,n=64):
    """Enclose each endpoint. Returns (two lower endpoints, two upper endpoints,
    interval for v). Raises ValueError when sufficient conditions are unverified.
    Pass integer or Fraction values, or decimal strings.
    """
    p,s,qE,qN,F,G,e=map(R,(p,s,qE,qN,F,G,e))
    d=s-p
    k=G-1
    h=d+e
    if not (0<p<s<1 and F>1 and G>1 and 0<min(qE,qN)<=max(qE,qN)<=1/G and e>=0 and k*e<=d):
        raise ValueError("Outside theorem premises")
    def X(v):return F*p/(F-(F-1)*v)
    def Y(v):return (s-v)/(1-v)
    def C(v):return v*(1-X(v)/F)
    def slope(v):return 1-p*F/(F-(F-1)*v)**2
    # Existence of the first crossing requires a verified sign change. At a
    # point where C(v) >= h concavity permits bisection towards the left.
    l,r=R(0),s
    if C(r)<h:
        # The maximum can occur before s. Locate it by slope signs.
        a,b=l,r
        for _ in range(n):
            t=(a+b)/2
            if slope(t)>0:a=t
            else:b=t
            if C(t)>=h:
                r=t
                break
        else:raise ValueError("Could not verify a first crossing")
    for _ in range(n):
        v=(l+r)/2
        if C(v)<h:l=v
        else:r=v
    assert C(l)<=h<=C(r) and r-l<=R(1,2**n)
    if not (r<s and X(r)<=1 and Y(r)>=1/F and slope(r)>=max((d+k*h)/(s+k*l),(G*d-k*h)/(G*s-k*r))):
        raise ValueError("Endpoint conditions unverified")
    treated=s*qE+(1-s)*qN
    def low(v):return treated-s*qE*(d+k*h)/(s+k*v)+qN*(d-k*e)/G
    def high(v):return treated-s*qE*(G*d-k*h)/(G*s-k*v)+qN*(d+k*h)
    assert low(l)<=low(r)<=p*qE+(1-p)*qN<=high(r)<=high(l)
    return (low(l),low(r)),(high(r),high(l)),(l,r)

def main():
    a,b,q,c,o,z=study(*tables()['MPP'])
    p,s=a[0],b[0]
    f=g=R(8,5)
    cap=R(2,25)
    def solve(e):return enclose(p,s,*q,f,g,e)
    # Uniform verification for every e in [0, 0.08]. The first root is below .35.
    v=R(35,100)
    d=s-p
    h=d+cap
    k=g-1
    X=f*p/(f-(f-1)*v)
    assert v*(1-X/f)>h and X<1 and (s-v)/(1-v)>1/f
    assert 1-p*f/(f-(f-1)*v)**2>max((d+k*h)/s,g*d/(g*s-k*v))
    assert k*cap<d and g*max(q)<1
    rows=[]
    for e in [R(0),R(1,25),R(1,20),R(7,100),cap]:
        l,u,w=solve(e)
        rows.append(['range',e,*l,*u,*w])
        print('e',float(e),'lower, upper',float(l[0]),float(u[1]))
    for j,name,target in [(1,'direct',c),(0,'indirect',z)]:
        def enters(e):
            low,high=solve(e)[j]
            if low<=target<=high:raise ArithmeticError("Increase root precision")
            return low>target if j else high<target
        a0,b0=R(0),cap
        for _ in range(40):
            mid=(a0+b0)/2
            if enters(mid):b0=mid
            else:a0=mid
        assert not enters(a0) and enters(b0)
        print('null',name,'reverse fraction enclosed',float(a0),float(b0))
        for label,e in [('outside',a0),('inside',b0)]:
            l,u,w=solve(e)
            rows.append([name+'_'+label,e,*l,*u,*w])
    with (Path(__file__).parent/'results/joint.csv').open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow(['comparison','e','lower_left','lower_right','upper_left','upper_right','v_left','v_right'])
        writer.writerows(rows)
if __name__=='__main__':main()
