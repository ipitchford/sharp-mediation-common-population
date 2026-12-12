"""Two strictly positive MPP countermodels. Standalone, standard library only."""
from fractions import Fraction as F
from pathlib import Path
import csv
def mean(z): return sum(z)/2
def dot(x,y): return mean(u*v for u,v in zip(x,y))
def check():
    c=[(43,308),(40,63)]
    t=[(43,439),(30,54)]
    a,b=F(308,371),F(439,493)
    Q=[F(43,439),F(30,54)]
    z0,z1=F(83,371),F(73,493)
    naive=a*Q[0]+(1-a)*Q[1]
    cap=F(8,5)
    bf=cap**2/(2*cap-1)
    assert naive/bf>z1 and naive*bf<z0
    x=[F(49,50),2*a-F(49,50)]
    y=[2*b-F(49,50),F(49,50)]
    assert max(x)/min(x)<cap and max(y)/min(y)<cap
    print('naive p10',naive,'proxy interval',float(naive/bf),float(naive*bf))
    print('M=0 risks',list(map(float,x)),list(map(float,y)))
    out=[]
    for label,goal,patt in [('direct',z0,[[cap,1],[1,cap]]),('indirect',z1,[[1,cap],[cap,1]])]:
        def latent(cols,m):return cols if m==0 else [1-v for v in cols]
        A=[latent(x,m) for m in (0,1)]
        B=[latent(y,m) for m in (0,1)]
        R=[[v*F(t[m][0],493)/dot(B[m],patt[m]) for v in patt[m]] for m in (0,1)]
        theta=sum(dot(r,col) for r,col in zip(R,A))
        alpha=(goal-naive)/(theta-naive)
        assert 0<alpha<1
        R=[[alpha*v+(1-alpha)*q for v in r] for r,q in zip(R,Q)]
        for m in (0,1):
            assert max(R[m])/min(R[m])<cap
            assert all(0<v<1 for v in R[m]+A[m]+B[m])
            assert mean(B[m])==F(t[m][1],493) and mean(A[m])==F(c[m][1],371)
            assert dot(B[m],R[m])==F(t[m][0],493)
            assert dot(A[m],[F(*c[m])]*2)==F(c[m][0],371)
        assert sum(dot(r,col) for r,col in zip(R,A))==goal
        print(label,'unmixed',float(theta),'alpha',float(alpha),'target',goal,'G',float(max(max(r)/min(r) for r in R)))
        for u in (0,1):
            out.append([label,u,F(1,2),x[u],y[u],*[F(*pair) for pair in c],R[0][u],R[1][u],alpha,goal])
            print([round(float(i),8) for i in out[-1][1:]])
    with open(Path(__file__).resolve().parents[1]/'results'/'exact-null-witnesses.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['null','u','mass','P_M0eq0','P_M1eq0','risk00','risk01','risk10','risk11','alpha','theta'])
        w.writerows(out)
if __name__=='__main__':check()
