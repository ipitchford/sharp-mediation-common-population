from mediation import *
import csv
from pathlib import Path
def tables():
    data={}
    with open(Path(__file__).parent/'data/tables.csv') as f:
        for row in csv.DictReader(f):
            data.setdefault(row['study'],[[],[]])[int(row['arm'])].append((int(row['success']),int(row['total'])))
    return data
def endpoint(a,b,q,k,up,method):
    if method=='SW':return published(a,b,q,k*k/(2*k-1),up)
    if method=='both':return bounds(a,b,q,k,k,k)[up]
    if method=='sharp':return bounds(a,b,q,k,None if up else k,k if up else None)[up]
    raise ValueError(method)
def thresh(a,b,q,p,obs,method,n=32):
    up=p>obs
    def enough(x):
        y=endpoint(a,b,q,x,up,method)
        return y>=p if up else y<=p
    lo=hi=F(1)
    if p==obs:return lo,hi
    while not enough(hi):
        if hi>=2**20: raise ValueError('threshold > 2^20 or no crossing')
        hi*=2
    for _ in range(n):
        m=(lo+hi)/2
        if enough(m):hi=m
        else:lo=m
    return lo,hi
if __name__=='__main__':
    for name,(C,T) in tables().items():
        for rev in [False,True]:
            if rev:C,T=[[(n-k,n) for k,n in arm] for arm in [C,T]]
            a,b,q,p0,obs,p1=study(C,T)
            print(name,rev,*map(float,[p0,obs,p1,obs/p0,p1/obs]))
            for method in ['SW','sharp','both']:
                print(method,*[float(thresh(a,b,q,p,obs,method)[1]) for p in [p0,p1]])
                print('1.2 and 2',*[float(endpoint(a,b,q,k,u,method)) for k in [F(6,5),F(2)] for u in [False,True]])
