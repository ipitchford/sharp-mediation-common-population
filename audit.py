"""Exact endpoint checks, thresholds, sampling fragility, literal SW(2) construction."""
from examples import *
def literal():
    C,T=tables()['LRC']
    a,b,q,v,o,t=study(C,T)
    R=F(49,50)
    p=2*(1-t/R)
    w=[2*(1-x/R) for x in q]
    h=[(p-a[1]*w[1]/2)/a[0],w[1]/2]
    assert 0<min(w+h)<=max(w+h)<1
    assert sum(y*z for y,z in zip(b,w))==sum(x*z for x,z in zip(a,h))==p
    d=(F(*C[0])-F(*C[1]))/(h[0]-h[1])
    r=F(*C[0])-h[0]*d
    assert 0<r+d<r<1
    for i in (0,1):
        assert F(*C[i])==r+h[i]*d and q[i]==R-w[i]*R/2
    ratios=[x/y for x,y in zip(w,h)]+[(1-x)/(1-y) for x,y in zip(w,h)]
    D,H=max(ratios),1/min(ratios)
    assert D==2 and H==h[0]/w[0]
    assert published(a,b,q,F(4,3),False)<bounds(a,b,q,2,D,None)[0]<t
    assert published(a,b,q,2*H/(H+1),True)==1>bounds(a,b,q,2,None,H)[1]>t
    print('LRC literal: p, w0, w1, h0, h1, control low-U/high-U risks, D, H')
    print(*map(float,[p,*w,*h,r,r+d,D,H]))

def examples():
    root=Path(__file__).parent/'results'
    with open(root/'endpoints.csv','w',newline='') as f,open(root/'thresholds.csv','w',newline='') as g:
        e,t=csv.writer(f),csv.writer(g)
        e.writerow(['study','complement_Y','method','common_cap','p00','standardised','p11','lower','upper'])
        t.writerow(['study','complement_Y','method','null','delta_low','delta_high','midpoint'])
        for name,arms in tables().items():
            for rev in [False,True]:
                a,b,q,c,o,z=study(*([[(n-k,n) for k,n in r] for r in arms] if rev else arms))
                for method in ['SW','sharp','both']:
                    for cap in [F(1),F(6,5),F(8,5),F(2),F(3)]:
                        l,u=[endpoint(a,b,q,cap,i,method) for i in (False,True)]
                        assert 0<=l<=o<=u<=1
                        if cap==1:assert l==o==u
                        e.writerow([name,rev,method,cap,c,o,z,l,u])
                    for label,p in [('direct',c),('indirect',z)]:
                        l,h=thresh(a,b,q,p,o,method,38)
                        assert h-l<F(1,10**10)
                        for k,inside in [(l,False),(h,True)]:
                            y=endpoint(a,b,q,k,p>o,method)
                            assert (y>=p if p>o else y<=p)==inside
                        t.writerow([name,rev,method,label,l,h,float((l+h)/2)])
                if name=='MPP' and not rev:
                    assert bounds(a,b,q,2,None,2)[1]==F(473,5441)+F(20,159)<c<published(a,b,q,F(4,3),True)
                    assert bounds(a,b,q,2,2,None)[0]<z<bounds(a,b,q,2,2,2)[0]
                if name=='LRC' and not rev:
                    assert published(a,b,q,o/c,False)==c and published(a,b,q,z/o,True)==z
def fragility():
    # Only the MPP directional direct-null decision. Each change flips one Y label.
    # Given M fixed the null gap p00 - max theta is reduced by control losses and/or
    # treated gains (constant-one interpolation). Use all allocations of these changes.
    C,T=tables()['MPP']
    a,b,q,c,o,z=study(C,T)
    for n in range(25):
        combos=[]
        for i in range(n+1):
            for j in range(n-i+1):
                k=n-i-j
                if i>83 or j>396 or k>24:continue
                r=[q[0]+F(j,439),q[1]+F(k,54)]
                l,u=bounds(a,b,r,2,None,2)
                target=c-F(i,371)
                combos.append((target-u,i,j,k,target,l,u))
        gap,i,j,k,target,l,u=min(combos)
        print('Y flips',n,'minimum direct gap',float(gap),'control losses, treated gains M=0,1',i,j,k)
        if gap<=0:
            assert l<=target
            break
    else:raise AssertionError()
if __name__=='__main__':
    literal()
    examples()
    fragility()
