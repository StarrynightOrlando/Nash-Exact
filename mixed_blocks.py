"""Exact signed blocks with nonlocal rows.

This reference implementation enumerates histograms of local options.
Paper IX gives a fixed-parameter extension oracle using bounded-variable ILP.
The code does not invoke that ILP algorithm or claim its delay guarantee.
"""
from common import *
from dataclasses import dataclass
from aggregate import independent_rows
from functools import cached_property, lru_cache

def modes(A,B):
    return tuple(Counter(x).most_common(1)[0][0]for x in zip(*A)),tuple(Counter(x).most_common(1)[0][0]for x in B)
def arrows(A,B,ca,cb):
    m=len(A);n=len(A[0])
    adj=[[]for _ in range(m+n)]
    for i,r in enumerate(A):
        for j,t in enumerate(r):
            if t!=ca[j]:adj[i].append((m+j,i));adj[m+j].append((i,i))
            if B[i][j]!=cb[i]:adj[m+j].append((i,m+j));adj[i].append((m+j,m+j))
    return adj

def clusters(adj,erased,labels=None):
    unseen=set(range(len(adj))) if labels is None else set(labels)
    parts=[]
    while unseen:
        root=min(unseen);unseen.remove(root)
        group=[root];tails=[]
        for i in group:
            for j,h in adj[i]:
                if h not in erased and j in unseen:
                    unseen.remove(j);group.append(j);tails.append(h)
        parts.append((tuple(group),tuple(tails)))
    return parts

def totals(groups,m):
    r=sum(len(g)==1 and g[0]<m for g,h in groups)
    c=sum(len(g)==1 and g[0]>=m for g,h in groups)
    a=len(groups)-r-c
    return a+r,a+c

def mixed_groups(groups,m):
    out=[];single=[[],[]]
    for g,_ in groups:
        if len(g)==1:single[int(g[0]>=m)].append(g[0]);continue
        out.append(list(g))
    paircount=min(map(len,single))
    out.extend([x,y]for x,y in zip(*single))
    import heapq
    sizes=[(len(v),i)for i,v in enumerate(out)];heapq.heapify(sizes)
    for S in single:
        for i in S[paircount:]:
            k,j=sizes[0];out[j].append(i);heapq.heapreplace(sizes,(k+1,j))
    return tuple(sorted((tuple(sorted(i for i in g if i<m)),tuple(sorted(i-m for i in g if i>=m)))for g in out))

@dataclass(frozen=True)
class Network:
    ca:tuple
    cb:tuple
    parts:tuple
    R:tuple
    C:tuple
    @property
    def width(self):return max(len(I)+len(J)for I,J in self.parts)
    @property
    def exceptions(self):return len(self.R)+len(self.C)
    def check(self,A,B):
        m=len(A);n=len(A[0])
        assert all(I and J for I,J in self.parts)
        assert sorted(u for I,J in self.parts for u in I)==list(range(m))
        assert sorted(v for I,J in self.parts for v in J)==list(range(n))
        for I,J in self.parts:
            for j in set(range(n))-set(J):
                for i in I:
                    assert i in self.R or A[i][j]==self.ca[j]
                    assert j in self.C or B[i][j]==self.cb[i]
        return self

def discover(A,B,p,w,ca=None,cb=None):
    """Complete search given baselines. The defaults are coordinate modes."""
    m=len(A);n=len(A[0]);k=(m+n+w-1)//w
    if w<2 or k>min(m,n):return None
    if ca is None or cb is None:ca,cb=modes(A,B)
    adj=arrows(A,B,ca,cb)
    def build(erased):
        U=clusters(adj,erased);parts=mixed_groups(U,m)
        plan=Network(tuple(ca),tuple(cb),parts,tuple(sorted(i for i in erased if i<m)),
                    tuple(sorted(i-m for i in erased if i>=m)))
        assert plan.width<=w and plan.exceptions<=p
        return plan.check(A,B)
    @lru_cache(None)
    def visit(erased):
        budget=p-len(erased)
        groups=clusters(adj,erased)
        for g,tree in groups:
            if len(g)>w:
                if budget==0:return None
                for h in sorted(set(tree[:w]),key=lambda v:-sum(q==v for j,q in adj[v])):
                    z=visit(erased|{h})
                    if z:return z
                return None
        if min(totals(groups,m))>=k:return build(erased)
        if budget==0:return None
        # Resolve remaining isolate-packing deficits exactly. Count components
        # containing rows, and separately components containing columns.
        dp={(0,0):frozenset()}
        for g,_ in groups:
            choices={}
            tails=sorted(set(u for i in g for j,u in adj[i] if u==i and u not in erased))
            for s in range(min(budget,len(tails))+1):
                for extra in it.combinations(tails,s):
                    h=frozenset(extra)
                    key=totals(clusters(adj,erased|h,g),m)
                    if key not in choices:choices[key]=h
            nxt={}
            for (r,c),T in dp.items():
                for (u,v),h in choices.items():
                    if len(T)+len(h)>budget:continue
                    key=min(k,r+u),min(k,c+v)
                    if key not in nxt or len(nxt[key])>len(T)+len(h):nxt[key]=T|h
            dp=nxt
        if (k,k)in dp:return build(erased|dp[k,k])
        return None
    return visit(frozenset())

def certificate(A,B,p,w):
    """Complete recognition, including the bounded-size case.
    Enumeration of all eligible baselines is intended for tiny controls.
    """
    if p<0 or w<2:return None
    m=len(A);n=len(A[0]);L=m+n
    if L>w*min(m,n):return None
    if L<=w:return Network((0,)*n,(0,)*m,((tuple(range(m)),tuple(range(n))),),(),())
    z=discover(A,B,p,w)
    if z or min(m,n)>2*(p+w-1):return z
    # In a mixed split every outside value is either tied to an ordinary
    # outside label, or can be set arbitrarily. Try actual entry values.
    a=[sorted(set(c))for c in zip(*A)];b=[sorted(set(r))for r in B]
    for ca in it.product(*a):
        for cb in it.product(*b):
            z=discover(A,B,p,w,ca,cb)
            if z:return z
    return None

def eq_chart(M,S,T):
    """Describe M[T,S] x_S = g 1 as x_S = g base + F lambdas.
    When the right side is inconsistent record g=0, and take base zero."""
    rows=[[F(M[i][j])for j in S]+[F(1)]for i in T]
    k=len(S);piv=[]
    for j in range(k):
        a=len(piv);p=next((i for i in range(a,len(rows))if rows[i][j]),None)
        if p is None:continue
        rows[a],rows[p]=rows[p],rows[a]
        t=rows[a][j];r=[v/t for v in rows[a]];rows[a]=r
        for i,v in enumerate(rows):
            if i!=a and v[j]:rows[i]=[x-v[j]*y for x,y in zip(v,r)]
        piv.append(j)
    forced=any(v[k] for v in rows[len(piv):])
    base=[F(0)]*k
    if not forced:
        for j,l in enumerate(piv):base[l]=rows[j][-1]
    free=[]
    for j in range(k):
        if j in piv:continue
        v=[F(0)]*k;v[j]=F(1)
        for i,l in enumerate(piv):v[l]=-rows[i][j]
        free.append(tuple(v))
    return tuple(base),tuple(free),forced

@dataclass(frozen=True)
class Pattern:
    mask:int
    length:int
    S:tuple
    base:tuple
    free:tuple
    force:bool
    G:tuple
    Loose:tuple
    @property
    def dim(self):return len(self.free)
    def allowed(self,g,coef):
        if g and self.force:return None
        u=[g*v+sum(x*a[j]for x,a in zip(coef,self.free))for j,v in enumerate(self.base)]
        if any(v<=0 for v in u)or any(dot(r,u)>=g for r in self.Loose):return None
        out=[F(0)]*self.length
        for j,x in zip(self.S,u):out[j]=x
        return tuple(out)
    @cached_property
    def offset(self):return tuple(dot(row,self.base)for row in self.G)
    @cached_property
    def columns(self):return tuple(tuple(dot(row,f)for row in self.G)for f in self.free)

def side_options(M,G,owner,n,base,pay,g,H):
    # owner[i] is -1 for a local payoff, else its index among global rows on this side.
    real=[j for j,v in enumerate(owner)if v<0]
    pending=sum(1<<(pay+j) for j,v in enumerate(owner)if v>=0 and not H>>v&1)
    for s in range(1<<n):
        S=tuple(j for j in range(n)if s>>j&1)
        for t in range(1<<len(real)):
            T=[j for i,j in enumerate(real)if t>>i&1]
            if len(S)>len(T)+H.bit_count()+int(not g):continue
            base0,F0,force=eq_chart(M,S,T)
            if g and force or len(F0)>H.bit_count()+int(not g):continue
            loose=[j for j in real if j not in T]
            key=(s<<base)|pending|sum(1<<(pay+j)for j in loose)
            v=Pattern(key,n,S,base0,F0,force,tuple(tuple(r[j]for j in S)for r in G),
                      tuple(tuple(M[i][j]for j in S)for i in loose))
            if F0 or v.allowed(g,())is not None:yield v

def solutions_for_group(A,B,z,I,J):
    # Full local table signatures, including the order of exceptional labels.
    return (tuple(tuple(B[i][j]-z.cb[i]for i in I)for j in J),
            tuple(tuple(B[i][j]-z.cb[i]for i in I)for j in z.C),
            tuple(z.C.index(j)if j in z.C else -1 for j in J),
            tuple(tuple(A[i][j]-z.ca[j]for j in J)for i in I),
            tuple(tuple(A[i][j]-z.ca[j]for j in J)for i in z.R),
            tuple(z.R.index(i)if i in z.R else -1 for i in I))

def recover(options,g,p,H):
    """options is a list of (multiplicity,Pattern). One side only.
    For the zero chart the original g column may also carry rank.
    """
    C=[F(-1)]*p;columns=[];weights=[]
    for n,z in options:
        C=[v+n*b for v,b in zip(C,z.offset)]
        if z.free:
            assert n==1
            columns.extend(z.columns);weights.extend(sum(v)for v in z.free)
    r=len(columns)
    A=[tuple(row[i]for row in columns)for i in range(p)]
    T=[j for j in range(p)if H>>j&1]
    M=[A[j]for j in T];rhs=[-g*C[j]for j in T]
    ids=independent_rows(M)
    if g:
        if len(ids)!=r:return
    else:
        if r==0 or len(ids)!=r-1:return
        if not any(z.force for n,z in options):
            if len(independent_rows([list(A[j])+[C[j]]for j in T]))!=r:return
        M.append(weights);rhs.append(F(1));ids=ids+(len(M)-1,)
    lam=solve([M[j]for j in ids],[rhs[j]for j in ids])
    if lam is None:return
    for i in range(p):
        a=dot(A[i],lam)+g*C[i]
        if (a!=0 if i in T else a>=0):return
    values=[];j=0;number=0
    for n,z in options:
        v=z.allowed(g,lam[j:j+z.dim]);j+=z.dim
        if v is None:return
        number+=n*sum(v);values.append(v)
    return [tuple(F(a,number)for a in x)for x in values]if number>0 else None

def assignments(choices,n,budgets):
    # For equivalent copies of a block a positive-dimensional option cannot
    # occur twice. The two copies would permit opposite null motions.
    if n==1:
        for x,y in choices:
            if x.dim<=budgets[0]and y.dim<=budgets[1]:
                yield ((1,x,y),),1,x.dim,y.dim
        return
    stack=[(0,n,(),1,0,0)]
    while stack:
        i,left,arr,count,a,b=stack.pop()
        if not left:
            yield arr,count,a,b;continue
        if i>=len(choices):continue
        x,y=choices[i];p,q=x.dim,y.dim
        u=min(1,left)if p+q else left
        if a+p>budgets[0]or b+q>budgets[1]:u=0
        for c in range(left if i==len(choices)-1 else 0,u+1):
            stack.append((i+1,left-c,arr+(((c,x,y),)if c else ()),count*math.comb(left,c),a+c*p,b+c*q))

class CoupledBlocks:
    def __init__(self,A,B,z):
        self.A=A;self.B=B;self.plan=z.check(A,B)
        self.m=len(A);self.n=len(A[0])
        groups=defaultdict(list)
        for I,J in self.plan.parts:groups[solutions_for_group(A,B,z,I,J)].append((I,J))
        # Prefer singletons or special blocks before large repeated types.
        self.types=sorted(groups.items(),key=lambda z:len(z[1]))
        self.stats=Counter()
    def signs(self,rows,c):
        if min(mean_test(rows,c))>0:return (1,)
        # Strict positivity through the exact mixture alternative is optional.
        if len(rows)*len(c)<=5000:
            from duality import alternative
            if alternative([[x-y for x,y in zip(r,c)]for r in rows])[0]:return (1,)
        return (1,-1,0)
    def bins(self):
        z=self.plan;p=len(z.C);q=len(z.R)
        sx=self.signs(transpose(self.B),z.cb);sy=self.signs(self.A,z.ca)
        stats=self.stats=Counter()
        cache={}
        def patterns(key,m,n,ax,pay,s,h):
            k=(key,m,n,ax,pay,s,h)
            if k not in cache:cache[k]=tuple(side_options(*key,n,ax,pay,s,h))
            return cache[k]
        for gx,gy,h,k in it.product(sx,sy,range(1<<p),range(1<<q)):
            stats['charts']+=1
            menus=[]
            for key,group in self.types:
                m=len(group[0][0]);n=len(group[0][1])
                X=patterns(key[:3],n,m,0,m,gx,h)
                Y=patterns(key[3:],m,n,m,0,gy,k)
                D=[(x,y)for x in X for y in Y if not x.mask&y.mask]
                stats['local_pairs']+=len(D)
                if not D:break
                menus.append(D)
            if len(menus)!=len(self.types):continue
            def walk(i,cnt,a,b):
                if i==len(self.types):
                    stats['histograms']+=1
                    local=[v for V,u in rows for v in V]
                    x=recover([(n,X)for n,X,Y in local],gx,p,h)
                    if x is None:return
                    y=recover([(n,Y)for n,X,Y in local],gy,q,k)
                    if y is None:return
                    choices=[];j=0
                    for V,u in rows:
                        choices.append((u,[(n,x[l],y[l])for l,(n,X,Y)in enumerate(V,j)]))
                        j+=len(V)
                    if any((X.mask|Y.mask).bit_count()<X.length+Y.length for n,X,Y in local):
                        stats['duplicate_labels']+=cnt
                    stats['accepted']+=1;stats['K']+=cnt
                    yield cnt,choices
                    return
                for V,u,c,d in assignments(menus[i],len(self.types[i][1]),(a,b)):
                    rows.append((V,u));yield from walk(i+1,cnt*u,a-c,b-d);rows.pop()
            rows=[]
            yield from walk(0,1,h.bit_count()+int(not gx),k.bit_count()+int(not gy))
    def count(self):return sum(c for c,l in self.bins())
    def member(self,choices,pos):
        x=[F(0)]*self.m;y=[F(0)]*self.n
        for (f,items),(_,group)in zip(choices,self.types):
            pos,r=divmod(pos,f);c=[n for n,u,v in items];size=f
            for i,(I,J)in enumerate(group):
                left=len(group)-i
                for j,(n,u,v)in enumerate(items):
                    nr=size*c[j]//left
                    if r>=nr:r-=nr;continue
                    size=nr;c[j]-=1
                    for h,w in zip(I,u):x[h]=w
                    for h,w in zip(J,v):y[h]=w
                    break
                else:raise ArithmeticError('histogram rank')
        assert pos==0 and sum(x)==sum(y)==1
        return tuple(x),tuple(y)
    def pairs(self):
        for c,l in self.bins():
            for i in range(c):yield self.member(l,i)
    def select(self,indices):
        todo=sorted(set(indices));ans={};start=0
        if todo and todo[0]<0:raise IndexError('negative pair index')
        for c,l in self.bins():
            while todo and todo[0]<start+c:
                j=todo.pop(0);ans[j]=self.member(l,j-start)
            start+=c
        return start,ans

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('game')
    parser.add_argument('--p',type=int,default=1);parser.add_argument('--width',type=int,default=8)
    parser.add_argument('--all-baselines',action='store_true')
    parser.add_argument('--index',type=int)
    args=parser.parse_args();A,B=game_read(args.game)
    plan=(certificate if args.all_baselines else discover)(A,B,args.p,args.width)
    if not plan:raise ValueError('no certificate with tested baselines')
    model=CoupledBlocks(A,B,plan)
    if args.index is None:n=model.count();rows={}
    else:n,rows=model.select([args.index])
    for x,y in rows.values():verify_solution(A,B,x,y)
    print(json.dumps(dict(width=plan.width,global_rows=plan.R,global_columns=plan.C,types=len(model.types),
                         extreme_count=n,stats=model.stats,answers=rows),default=str,indent=2))
