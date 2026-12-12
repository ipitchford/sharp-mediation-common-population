"""Minimum necessary reverse movement for a binary mediator in MPP."""
from examples import *
from pathlib import Path

def analyse():
    a,b,q,c,o,z=study(*tables()['MPP'])
    assert a[0]<b[0]
    print('Net shift towards no intention:',float(b[0]-a[0]))
    # Sensitivity on the risk of no intention in each arm, via outcome cap alone.
    G=F(8,5)
    L=q[1]/G-G*q[0]
    U=min(1,G*q[1])-q[0]/G
    for p in [c,z]:
        d=b[0]-a[0]
        print('Necessary from G alone (coarse)',float(max(0,(p-z-d*U)/(U-L),(d*L-p+z)/(U-L))))
    with open(Path(__file__).parent/'results'/'movement.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['direction','G','null','monotone_endpoint','low_reverse','high_reverse'])
        for mode in ['outcome_only','directional','both']:
            for G in [F(8,5),F(2),F(3),F(5)]:
                for side,p in [('direct',c),('indirect',z)]:
                    up=p>o
                    D=G if mode=='both' or (not up and mode=='directional') else None
                    H=G if mode=='both' or (up and mode=='directional') else None
                    def fn(e):return bounds(a,b,q,G,D,H,[e,1])[up]
                    def enters(e):return (fn(e)>=p) if up else (fn(e)<=p)
                    lo,hi=F(0),F(1)
                    if not enters(hi):
                        w.writerow([mode,G,side,fn(0),'excluded','excluded'])
                        print(mode,G,side,float(fn(0)),'excluded')
                        continue
                    if enters(0):hi=lo
                    else:
                        for _ in range(36):
                            mid=(hi+lo)/2
                            if enters(mid):hi=mid
                            else:lo=mid
                        assert not enters(lo) and enters(hi)
                    w.writerow([mode,G,side,fn(0),lo,hi])
                    print(mode,G,side,float(fn(0)),float(hi))
if __name__=='__main__':analyse()
