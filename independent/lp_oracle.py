"""Independent oracle for the identified set of theta = P(Y_{1 M_0}=1).

Written from the model definition only (no transport formula).
Latent type k: weight w_k, conditional mediator vectors x_k (control), y_k (treated),
treated controlled risks r_k. Constraints per type: x,y in simplex,
 d*y_i/b_i <= x_i/a_i,  h*x_i/a_i <= y_i/b_i  (d=1/D, h=1/H, 0 if omitted).
Common anchors t_i:  t_i <= r_ki <= G t_i, r_ki <= 1.
Moments: sum w x = a, sum w y = b, sum_k w_k y_ki r_ki = b_i q_i.
Target: sum_k w_k sum_i x_ki r_ki.
Reduction: split each type into vertices of its polytope keeping r; merge copies of
a vertex by averaging r. So one type per vertex; for fixed t this is an LP in
(w_v, s_vi = w_v r_vi).  Inner value: max over a t-grid with local refinement.
Outer value: branch and bound over t-boxes with relaxation w l_i <= s <= G u_i w.
"""
import itertools, numpy as np
from scipy.optimize import linprog

def vertices(a,b,d,h):
    K=len(a); n=2*K
    # inequalities G z <= g on z=(x,y)
    rows=[];rhs=[]
    for i in range(K):
        e=np.zeros(n); e[i]=-1; rows.append(e); rhs.append(0)      # x_i>=0
        e=np.zeros(n); e[K+i]=-1; rows.append(e); rhs.append(0)    # y_i>=0
        if d>0:
            e=np.zeros(n); e[K+i]=d/b[i]; e[i]=-1/a[i]; rows.append(e); rhs.append(0)
        if h>0:
            e=np.zeros(n); e[i]=h/a[i]; e[K+i]=-1/b[i]; rows.append(e); rhs.append(0)
    Gm=np.array(rows); g=np.array(rhs)
    E=np.zeros((2,n)); E[0,:K]=1; E[1,K:]=1
    V=[]
    for act in itertools.combinations(range(len(rows)),n-2):
        A=np.vstack([E,Gm[list(act)]]); rr=np.concatenate([[1,1],g[list(act)]])
        if abs(np.linalg.det(A))<1e-12: continue
        z=np.linalg.solve(A,rr)
        if np.all(Gm@z<=1e-11):
            if not any(np.allclose(z,v,atol=1e-10) for v in V): V.append(z)
    return np.array(V)

def lp(a,b,q,G,V,tl,tu,upper):
    """LP over (w_v, s_vi) with anchors in boxes [tl_i,tu_i] relaxed: w*tl<=s<=w*min(G*tu,1).
    With tl==tu this is the exact fixed-anchor problem. Returns optimum or None."""
    K=len(a); nv=len(V); X=V[:,:K]; Y=V[:,K:]
    nvar=nv+nv*K
    c=np.zeros(nvar)
    for v in range(nv):
        for i in range(K): c[nv+v*K+i]=X[v,i]
    if upper: c=-c
    Aeq=[];beq=[]
    for i in range(K):
        r=np.zeros(nvar); r[:nv]=X[:,i]; Aeq.append(r); beq.append(a[i])
        r=np.zeros(nvar); r[:nv]=Y[:,i]; Aeq.append(r); beq.append(b[i])
        r=np.zeros(nvar)
        for v in range(nv): r[nv+v*K+i]=Y[v,i]
        Aeq.append(r); beq.append(b[i]*q[i])
    Aub=[];bub=[]
    for v in range(nv):
        for i in range(K):
            r=np.zeros(nvar); r[nv+v*K+i]=-1; r[v]=tl[i]; Aub.append(r); bub.append(0)
            r=np.zeros(nvar); r[nv+v*K+i]=1; r[v]=-min(G*tu[i],1); Aub.append(r); bub.append(0)
    res=linprog(c,A_ub=np.array(Aub),b_ub=bub,A_eq=np.array(Aeq),b_eq=beq,bounds=[(0,None)]*nvar,method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    if res.status!=0: return None
    return -res.fun if upper else res.fun

def anchor_box(q,G):
    return [qi/G for qi in q],[min(qi,1/G) for qi in q]

def inner(a,b,q,G,V,upper,grid=25):
    lo,hi=anchor_box(q,G); K=len(a)
    best=None;bt=None
    axes=[np.linspace(lo[i],hi[i],grid) for i in range(K)]
    for t in itertools.product(*axes):
        val=lp(a,b,q,G,V,t,t,upper)
        if val is None: continue
        if best is None or (val>best if upper else val<best): best,bt=val,t
    # coordinate refinement
    step=[(hi[i]-lo[i])/grid for i in range(K)]
    t=list(bt)
    for _ in range(40):
        improved=False
        for i in range(K):
            for s in (-1,1):
                tt=list(t); tt[i]=min(hi[i],max(lo[i],tt[i]+s*step[i]))
                val=lp(a,b,q,G,V,tt,tt,upper)
                if val is not None and (val>best+1e-15 if upper else val<best-1e-15): best,t,improved=val,tt,True
        if not improved: step=[s/2 for s in step]
    return best

def outer(a,b,q,G,V,upper,tol=1e-7,maxit=4000):
    """Branch and bound on anchor boxes; returns (outer bound, inner value)."""
    lo,hi=anchor_box(q,G)
    inc=inner(a,b,q,G,V,upper,grid=9)
    boxes=[(lo,hi)]; it=0
    while boxes and it<maxit:
        it+=1
        vals=[]
        nb=[]
        for (l,u) in boxes:
            r=lp(a,b,q,G,V,l,u,upper)
            if r is None: continue
            if (r<=inc+tol if upper else r>=inc-tol): continue
            m=[(x+y)/2 for x,y in zip(l,u)]
            mv=lp(a,b,q,G,V,m,m,upper)
            if mv is not None and (mv>inc if upper else mv<inc): inc=mv
            j=int(np.argmax([y-x for x,y in zip(l,u)]))
            l1,u1=list(l),list(u); u1[j]=m[j]
            l2,u2=list(l),list(u); l2[j]=m[j]
            nb+= [(l1,u1),(l2,u2)]
        boxes=nb
        if len(boxes)>20000: break
    bound=inc+tol if upper else inc-tol
    if boxes:  # not converged: report worst remaining relaxation
        rs=[lp(a,b,q,G,V,l,u,upper) for l,u in boxes]
        rs=[r for r in rs if r is not None]
        bound=max(rs+[bound]) if upper else min(rs+[bound])
    return bound,inc
