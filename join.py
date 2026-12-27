"""Exact meet-in-the-middle enumeration for near-permutation games.
Rows of P are normal vectors of B^T, those of Q of A. See paths.py for certificates.
No known solutions or full polytope required. Tested on degenerate games too.
"""
from paths import Side,pair,components,equilibria
from common import *

def lin_add(x,y):return tuple(a+b for a,b in zip(x,y))
def eval_aff(e,z):
    den,a,b=e
    return F(b+sum(x*z[j]for j,x in a),den)
def primitive(e):
    m=math.lcm(*(x.denominator for x in e));v=[int(x*m)for x in e]
    g=math.gcd(*v) or 1
    return (m//g if m%g==0 else F(m,g)),tuple(vv//g for vv in v[:-1]),v[-1]//g
def expr(e):
    den=math.lcm(*(x.denominator for x in e))
    return den,tuple((j,int(x*den))for j,x in enumerate(e[:-1])if x),int(e[-1]*den)
def add_eq(R,a,k):
    """Eliminate known pivots from affine linear row in variables lambda[0:k], W,1.
    If independent, return an augmented RREF. Otherwise return residual."""
    a=list(a)
    for i,r in R.items():
        if a[i]:
            t=a[i];a=[x-t*y for x,y in zip(a,r)]
    j=next((i for i in range(k) if a[i]),None)
    if j is None:return None,tuple(a[k:])
    t=a[j];a=tuple(F(x,t)for x in a)
    B={i:(tuple(x-r[j]*y for x,y in zip(r,a))if r[j]else r)for i,r in R.items()}
    B[j]=a
    return B,None

def regions(types,scale):
    """Yield disjoint-by-greedy-basis affine vertex charts for a fixed choice of leading columns.
    A chart gives lambda(W) and tests C W <= rhs on the integer sum W.
    Dependent optional equalities are allowed, with no duplicate output."""
    b=len(types)
    ids=[i for i,x in enumerate(types)if x is not None];k=len(ids)
    # types[i] is None or (bounded, vector).
    eye=lambda n,j:tuple(int(i==j)for i in range(n))
    forced=[];optional=[]
    for j in range(b):
        row=tuple(types[i][1][j] for i in ids)+eye(b,j)+(-scale,)
        (forced if types[j]is not None else optional).append(row)
    for v,i in enumerate(ids):
        if types[i][0]:optional.append(eye(k,v)+(0,)*b+(-1,))
    def emit(R,checks):
        # Resolve all remaining checks, including strict positivity of each start.
        assert len(R)==k
        aff=[None]*b
        for p,i in enumerate(ids):aff[i]=expr(tuple(-x for x in R[p][k:]))
        tests={}
        for row,kind in checks+[(R[i],'var')for i in range(k)]:
            if kind=='var':v=row[k:]  # lambda = -(v.W); enforce v.W <0
            else:
                new,v=add_eq(R,row,k);assert new is None
            _,coef,c=primitive(v)
            for sign in ([1,-1] if kind=='eq'else [1]):
                rhs=-sign*c-int(kind in ('lt','var'))
                a=tuple(sign*x for x in coef)
                if not any(a):
                    if rhs<0:return
                    continue
                tests[a]=min(tests.get(a,rhs),rhs)
        # Coordinate check rows with opposite orientations can prove an empty region.
        if any(-w>tests.get(tuple(-x for x in a),-w)for a,w in tests.items()):return
        yield aff,tuple(tests.items())
    def search(R,at,checks):
        if len(R)==k:
            yield from emit(R,checks+[(a,'le')for a in optional[at:]])
            return
        if at==len(optional) or len(R)+len(optional)-at<k:return
        a=optional[at];new,_=add_eq(R,a,k)
        if new is not None:
            yield from search(new,at+1,checks)
            # If it could be an earlier pivot but was not used, require strict slack.
            yield from search(R,at+1,checks+[(a,'lt')])
        else:yield from search(R,at+1,checks+[(a,'le')])
    R={};checks=[]
    for row in forced:
        nxt,_=add_eq(R,row,k)
        if nxt is None:checks.append((row,'eq'))
        else:R=nxt
    yield from search(R,0,checks)

def dominance(red,blue,stats):
    """Offline reporting of all red <= blue componentwise, with exact comparisons.
    IDs are distinct even when projected keys agree. Red precedes blue at ties."""
    def go(A,B,axes):
        if not A or not B:return
        if len(A)*len(B)<=48:
            stats['direct_pairs']+=len(A)*len(B)
            for i,a in A:
                for j,b in B:
                    if all(a[k]<=b[k]for k in axes):yield i,j
            return
        cut=None;remain=[]
        for k in axes:
            la=min(a[k]for i,a in A);ub=max(b[k]for j,b in B)
            if la>ub:return
            if max(a[k]for i,a in A)<=min(b[k]for j,b in B):continue
            if cut is None:cut=k
            else:remain.append(k)
        if cut is None:
            for i,a in A:
                for j,b in B:yield i,j
            return
        stats['splits']+=1
        L=sorted([(a[cut],0,i,a)for i,a in A]+[(b[cut],1,j,b)for j,b in B])
        U=[[],[]];V=[[],[]]
        for q,(_,side,i,a)in enumerate(L):(U if q<len(L)//2 else V)[side].append((i,a))
        yield from go(U[0],V[1],remain)
        rem=[cut]+remain
        yield from go(U[0],U[1],rem)
        yield from go(V[0],V[1],rem)
    if red and blue:yield from go(red,blue,list(range(len(red[0][1]))))

def group_sums(groups,base):
    out=defaultdict(list)
    for selections in it.product(*(g.items()for g in groups)):
        z=base
        for delta,_ in selections:z=lin_add(z,delta)
        out[z].append(tuple(starts for _,starts in selections))
    return out

def join_sums(A,B,conditions,stats):
    # Shift strict tests once, then use weak inequalities in integer coordinates.
    if not conditions:
        yield from it.product(A,B);return
    small=min(len(A),len(B))
    if small==1 or len(A)*len(B)<=32:
        stats['direct_pairs']+=len(A)*len(B)
        for z,w in it.product(A,B):
            v=lin_add(z,w)
            if all(dot(k,v)<=c for k,c in conditions):yield z,w
        return
    red=[(z,tuple(dot(k,z)for k,c in conditions)) for z in A]
    blue=[(w,tuple(c-dot(k,w)for k,c in conditions))for w in B]
    yield from dominance(red,blue,stats)

def enumerate_pairs(P,Q,stats=None):
    if stats is None:stats=Counter()
    # The normalized model uses strict positivity of maximal bonuses over both simplices.
    # A side lacking every regular row may have no such guarantee; use the homogeneous fallback.
    if not P.reg or not Q.reg:
        stats['fallback']=1
        yield from equilibria(P,Q,stats);return
    d=P.d
    cc=list(components(P,Q));paths=[p for p,loop in cc if not loop];loops=[p for p,loop in cc if loop]
    b=len(paths);zero=(0,)*b;stats['b']=b;stats['a']=len(loops)
    stats['support_space']=2**len(loops)*math.prod(len(p)+1 for p in paths)
    scale=[F(1)]*(2*d);bounded=[False]*(2*d)
    for S,offset in [(P,0),(Q,d)]:
        for i,k in S.inv.items():scale[offset+S.arc[i]]=k;bounded[offset+S.arc[i]]=True
    # In each column use the free-head units. A finite upper bound becomes 1.
    cols=[]
    for j in range(2*d):
        v=[]
        for p in paths:
            e=p[-1]
            if j<d<=e:val=P.err[e-d][j]
            elif e<d<=j:val=Q.err[e][j-d]
            else:val=0
            v.append(scale[j]*val)
        cols.append(v)
    den=math.lcm(*(x.denominator for v in cols for x in v))
    cols=[tuple(int(x*den)for x in v)for v in cols]
    menus=[]
    for p in paths:
        g={None:{zero:[len(p)]}};tail=zero
        for i in range(len(p)-1,-1,-1):
            j=p[i]
            key=(bounded[j],cols[j])
            g.setdefault(key,{}).setdefault(tail,[]).append(i)
            tail=lin_add(tail,cols[j])
        menus.append(g)
    stats['type_product']=math.prod(len(m)for m in menus)
    stats['max_types']=max([len(m)for m in menus]+[0])
    # Fixed split is chosen once. Cache only the current two half tables.
    split=b//2
    for types in it.product(*(g.keys()for g in menus)):
        data=[g[k]for g,k in zip(menus,types)]
        parts=None
        for aff,checks in regions(types,den):
            stats['charts']+=1
            if parts is None:
                A=group_sums(data[:split],zero);B=group_sums(data[split:],zero)
                parts=(A,B)
                stats['left_keys']+=len(A);stats['right_keys']+=len(B)
            A,B=parts
            for subset in range(1<<len(loops)):
                if not subset and not any(types):continue
                cycles=[j for k,p in enumerate(loops) if subset>>k&1 for j in p]
                fixed=zero
                for j in cycles:fixed=lin_add(fixed,cols[j])
                conditions=[(c,h-dot(c,fixed)) for c,h in checks]
                stats['join_calls']+=1
                for v,w in join_sums(A,B,conditions,stats):
                    stats['aggregate_hits']+=1
                    total=lin_add(lin_add(v,w),fixed)
                    lam=[eval_aff(e,total)if e else None for e in aff]
                    for us,vs in it.product(A[v],B[w]):
                        for positions in it.product(*(us+vs)):
                            z=[F(0)]*(2*d)
                            for j in cycles:z[j]=scale[j]
                            for p,start,q in zip(paths,positions,lam):
                                if start==len(p):continue
                                assert q is not None and q>0
                                z[p[start]]=q*scale[p[start]]
                                for j in p[start+1:]:z[j]=scale[j]
                            # Empty opposite support would force 0 = 1 on an active payoff.
                            assert any(z[:d])and any(z[d:])
                            stats['pairs']+=1
                            yield norm(z[:d]),norm(z[d:])

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    P,Q=pair(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None)
    stats=Counter()
    for x,y in enumerate_pairs(P,Q,stats):
        u,v=verify_solution(A,B,x,y)
        print(2,*y,u);print(1,*x,v)
    print('*Number of equilibria found:',stats['pairs'])
    print(dict(stats),file=sys.stderr)
if __name__=='__main__':main()
