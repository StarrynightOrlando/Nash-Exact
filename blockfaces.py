"""Face numbers and distinct equilibrium supports by signed decomposition.
Each signed mask is a local relative-interior stratum. Reachable chart signs
are intersected, never separately summed, so strata spanning signs count once.
"""
from blocks import *
from aggregate import independent_rows
from collections import Counter

def local_masks(atoms,M,base,pay):
    a,d=len(M),len(M[0]);ax=((1<<d)-1)<<base
    # In a nonzero chart the recession cone has g=0. At zero its rays alone generate.
    out=[]
    for z in range(1<<(a+d)):
        sup=z&ax
        allowed=[v for v in atoms if not v.mask&~z]
        zero=union(v for v in allowed if v.sign==ZERO)
        flags=ZERO if zero==z else 0
        for sign in [PLUS,MINUS]:
            slots=[v for v in allowed if v.sign==sign]
            if slots and (zero|union(slots))==z:flags|=sign
        if not flags:continue
        S=[j for j in range(d)if z>>(base+j)&1]
        rows=[[r[j]for j in S]for i,r in enumerate(M) if not (z>>(pay+i)&1)]
        out.append((z,sup,flags,len(S)-len(independent_rows(rows))))
    return out

def classes(A,B,plan,L):
    X=[[B[i][j]-plan.cb[i]for i in L.I]for j in L.J]
    Y=[[A[i][j]-plan.ca[j]for j in L.J]for i in L.I]
    U=local_masks(L.X,X,0,L.m)
    V=local_masks(L.Y,Y,L.m,0)
    # Compatible masks form a characteristic quartet. Local positive supports
    # determine which opposite slack bits are forbidden, separately on each side.
    seen={};out=Counter()
    for x,s,h,f in U:
        for y,t,g,v in V:
            if x&y:continue
            u,w=seen.get((s,t),(0,0))
            seen[s,t]=(u|h,w|g)
            out[h,g,bool(s),bool(t),f+v]+=1
    supp=Counter((h,g,bool(s),bool(t),0)for(s,t),(h,g)in seen.items())
    return out,supp

def combine(state,H):
    m=Counter()
    for (p,q,x,y,k),c in state.items():
        for (u,v,s,t,h),b in H.items():
            if (p&u)and(q&v):
                m[p&u,q&v,x or s,y or t,k+h]+=c*b
    return m

def face_summary(obj):
    cells=Counter({(7,7,False,False,0):1})
    supports=cells.copy()
    for L in obj.chunks:
        a,b=classes(obj.A,obj.B,obj.plan,L)
        cells=combine(cells,a);supports=combine(supports,b)
    hist=Counter()
    for (p,q,x,y,k),n in cells.items():
        if x and y:
            dim=k-int(p==ZERO)-int(q==ZERO)
            assert dim>=0
            hist[dim]+=n
    w=sum(n for (p,q,x,y,k),n in supports.items()if x and y)
    assert hist and hist[0]==obj.count()
    return dict(extreme_count=hist[0],support_count=w,dimension=max(hist),
                face_vector=[hist[i]for i in range(max(hist)+1)],face_count=sum(hist.values()),
                euler=sum(n*(-1)**k for k,n in hist.items()))
if __name__=='__main__':
    A,B=game_read(sys.argv[1]);obj=Blocks(A,B)
    print(json.dumps(face_summary(obj),indent=2))
