"""Summary of an equilibrium complex by compressed blocks or explicit pairs.
No expansion of a positive-dimensional set of equilibria is attempted.
"""
from common import *
from aggregate import independent_rows
from rectangles import products
from blockfaces import face_summary
from blockcomponents import graphs,Forest

def exact_mask(M,w,b,p):
    d=math.lcm(*(x.denominator for x in w))
    cols=[(i,int(x*d))for i,x in enumerate(w)if x]
    score=[sum(r[i]*a for i,a in cols)for r in M];top=max(score)
    return sum(1<<(i+b)for i,x in cols)|sum(1<<(i+p)for i,x in enumerate(score)if x<top)
def dimension(A,k,base,pay):
    S=[i for i in range(len(A[0]))if k>>(base+i)&1]
    return len(S)-len(independent_rows([[v[i]for i in S]for j,v in enumerate(A)if not k>>(j+pay)&1]))
def expanded(A,B,solutions):
    # All compatible joins of extreme pairs give the relative interior masks of faces.
    # This alternative uses the original matrices and can be costly for large complexes.
    E=list(solutions);m=len(A);n=len(A[0]);T=transpose(B)
    tx={x:exact_mask(T,x,0,m)for x in {x for x,y in E}}
    ty={y:exact_mask(A,y,m,0)for y in {y for x,y in E}}
    F=Forest();seen=set();K=len(E)
    for x,y in E:
        a,b=tx[x],ty[y];assert not a&b
        F.merge((0,a),(1,b))
        seen.update([(a|u,b|v)for u,v in seen if not (a&v or b&u)])
        seen.add((a,b))
    sup=set();dims=Counter();d1={};d2={}
    for x,y in seen:
        if x not in d1:d1[x]=dimension(T,x,0,m)
        if y not in d2:d2[y]=dimension(A,y,m,0)
        dims[d1[x]+d2[y]]+=1
        sup.add((x&((1<<m)-1),y>>m))
    assert dims[0]==K
    comps=F.count();isolated=sum(F.size[r]==2 for r in F.p if F.find(r)==r)
    return dict(extreme_count=K,product_count=sum(1 for _ in products(E)),
        dimension=max(dims),face_count=len(seen),face_vector=[dims[j]for j in range(max(dims)+1)],
        support_count=len(sup),euler=sum((-1)**i*v for i,v in dims.items()),
        components=comps,isolated=isolated,nontrivial_components=comps-isolated)

def geometry(engine):
    if engine.name=='threshold':return dict(**engine.obj.summary(),geometry_source='threshold')
    if engine.name=='coupled':
        k=engine.count()
        if not engine.obj.stats['duplicate_labels']:
            return dict(extreme_count=k,product_count=k,dimension=0,face_count=k,face_vector=[k],
                        support_count=k,euler=k,components=k,isolated=k,nontrivial_components=0,geometry_source='coupled')
    if engine.nondegenerate or engine.name=='opposite':
        k=engine.count()
        return dict(extreme_count=k,product_count=k,dimension=0,face_count=k,face_vector=[k],
                    support_count=k,euler=k,components=k,isolated=k,nontrivial_components=0,
                    geometry_source='nondegenerate'if engine.nondegenerate else 'opposite')
    if engine.name=='blocks':
        obj=engine.obj;f=face_summary(obj)
        return dict(product_count=obj.product_count(),**f,**graphs(obj),geometry_source='blocks')
    return dict(**expanded(engine.A,engine.B,engine.pairs()),geometry_source='expanded')
