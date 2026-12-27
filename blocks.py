"""Exact signed block decomposition for arbitrary positive bimatrix games.
Uses only Python's standard library. Coordinates in local tables are in the
chart g=+1 or -1, or have mass 1 when g=0. The inactive marker is distinct
from the origin of the + chart. See the signed-block paper for the proof.
"""
from common import *
from dataclasses import dataclass
from functools import lru_cache, cached_property

NIL,PLUS,MINUS,ZERO=0,1,2,4
SIGN={NIL:'inactive',PLUS:'+',MINUS:'-',ZERO:'0'}

@dataclass(frozen=True)
class Plan:
    ca:tuple
    cb:tuple
    blocks:tuple
    @property
    def width(self):return max(len(x)+len(y) for x,y in self.blocks)
    def score(self):
        return tuple(sorted((len(r)+len(c) for r,c in self.blocks),reverse=True))
    def check(self,A,B):
        m,n=len(A),len(A[0])
        if sorted(j for I,J in self.blocks for j in I)!=list(range(m)):raise ValueError('row partition')
        if sorted(j for I,J in self.blocks for j in J)!=list(range(n)):raise ValueError('column partition')
        assert len(self.ca)==n and len(self.cb)==m
        for I,J in self.blocks:
            if not I or not J:raise ValueError('empty player in one block')
            outside=set(range(n))-set(J)
            for i in I:
                if any(A[i][j]!=self.ca[j] or B[i][j]!=self.cb[i] for j in outside):
                    raise ValueError('nonzero entry across blocks')
        return True

def split(A,B,ca,cb):
    """Minimum largest mixed block for these baselines, including isolated labels."""
    m,n=len(A),len(A[0])
    parent=[-1]*(m+n)
    def top(i):
        while parent[i]>=0:
            j=parent[i]
            if parent[j]>=0:parent[i]=parent[j]
            i=j
        return i
    for i,(r,s)in enumerate(zip(A,B)):
        for j,(u,v)in enumerate(zip(r,s)):
            if u!=ca[j] or v!=cb[i]:
                x,y=top(i),top(m+j)
                if x!=y:
                    if parent[x]>parent[y]:x,y=y,x
                    parent[x]+=parent[y];parent[y]=x
    parts=defaultdict(lambda:([],[]))
    for i in range(m):parts[top(i)][0].append(i)
    for j in range(n):parts[top(m+j)][1].append(j)
    C=[];empty=[[],[]]
    for r,s in parts.values():
        if r and s:C.append((r,s))
        else:empty[int(not r)].extend(r or s)
    k=min(map(len,empty))
    C.extend(([x],[y])for x,y in zip(*empty))
    import heapq
    sizes=[(len(r)+len(s),i) for i,(r,s) in enumerate(C)];heapq.heapify(sizes)
    for t,left in enumerate(empty):
        for v in left[k:]:
            w,i=sizes[0];C[i][t].append(v);heapq.heapreplace(sizes,(w+1,i))
    return Plan(tuple(ca),tuple(cb),tuple(sorted((tuple(sorted(r)),tuple(sorted(s)))for r,s in C)))

def candidates(M):
    """A majority per column of three reference rows from distinct parts."""
    distinct=tuple(dict.fromkeys(map(tuple,M)))
    if len(distinct)!=len(M):distinct=tuple(map(tuple,M)) # equal rows with different labels are legitimate anchors
    seen=set()
    for r,s,t in it.combinations(distinct,3):
        v=[]
        for a,b,c in zip(r,s,t):
            if a==b or a==c:v.append(a)
            elif b==c:v.append(b)
            else:break
        else:
            p=tuple(v)
            if p not in seen:seen.add(p);yield p

def propose(A,B,exhaustive=False):
    """Scan all mixed partitions in polynomial time when exhaustive is requested.
    A unique majority may certify that the inexpensive mode is already optimal."""
    m=len(A);n=len(A[0])
    mode=lambda v:Counter(v).most_common(1)[0][0]
    best=split(A,B,list(map(mode,zip(*A))),list(map(mode,B)))
    if exhaustive and 2*(best.width-1)>=min(m,n) and min(m,n)>=3:
        triples=list(candidates(transpose(B)))
        for ca in candidates(A):
            for cb in triples:
                p=split(A,B,ca,cb)
                if p.score()<best.score():best=p
    if exhaustive and best.width>(m+n+1)//2 and min(m,n)>=2 and 2*(best.width-1)>=min(m,n):
        from blockcuts import two_parts
        for p in two_parts(A,B):
            if p.score()<best.score():best=p
            if best.width<=(m+n+1)//2:break
    if len(best.blocks)<2:
        best=Plan((0,)*n,(0,)*m,((tuple(range(m)),tuple(range(n))),))
    best.check(A,B)
    return best

def integer_solve(M,rhs):
    """Fraction-free elimination on a square integer matrix, with pivoting."""
    n=len(rhs)
    if n==1:return (F(rhs[0],M[0][0]),) if M[0][0] else None
    if n==2:
        (a,b),(c,d)=M;p,q=rhs;z=a*d-b*c
        return (F(p*d-q*b,z),F(q*a-p*c,z)) if z else None
    A=[list(row)+[v] for row,v in zip(M,rhs)];d=1
    for j in range(n):
        k=next((k for k in range(j,n)if A[k][j]),None)
        if k is None:return
        A[j],A[k]=A[k],A[j];r=A[j];p=r[j]
        for i in range(j+1,n):
            v=A[i];b=v[j]
            for k in range(j+1,n+1):v[k]=(v[k]*p-r[k]*b)//d
        d=p
    x=[F(0)]*n
    for i in reversed(range(n)):
        x[i]=F(A[i][n]-sum(A[i][j]*x[j]for j in range(i+1,n)),A[i][i])
    return tuple(x)

@dataclass(frozen=True)
class Atom:
    sign:int
    mask:int
    x:tuple
    @cached_property
    def positive(self):return any(self.x)
    def doc(self):return dict(sign=SIGN[self.sign],mask=hex(self.mask),vector=self.x)

def vertices(M,base,pay,sections=True):
    """V(+1), V(-1), and the vertices of the sum=1 section of the zero cone.
    M has one row per payoff and a column per action, in integer bonus units.
    """
    a=len(M);d=len(M[0])
    yield Atom(PLUS,((1<<a)-1)<<pay,(F(0),)*d)
    signed=all(isinstance(v,int) for row in M for v in row)
    seen=set()
    # A strictly positive column sum suffices to rule out both nonpositive charts.
    zero=sections and min(map(sum,zip(*M)))<=0
    for k in range(1,min(d,a+int(zero))+1):
        for S in it.combinations(range(d),k):
            mask=sum(1<<(j+base)for j in S)
            reduced=[tuple(r[j]for j in S)for r in M]
            for cone in range(1+int(zero)):
                rhs=[0]*(k-1)+[1] if cone else [1]*k
                for rows in it.combinations(range(a),k-cone):
                    mat=[reduced[i]for i in rows]
                    if cone:mat.append([1]*k)
                    v=(integer_solve if signed else solve)(mat,rhs)
                    if v is None:continue
                    if min(v)>0:score=0 if cone else 1
                    elif not cone and zero and max(v)<0:score=-1;v=tuple(-w for w in v)
                    else:continue
                    sig=ZERO if cone else PLUS if score==1 else MINUS
                    h=math.lcm(*(x.denominator for x in v));z=[int(x*h)for x in v]
                    key=mask
                    for i,row in enumerate(reduced):
                        val=dot(row,z)
                        if val>score*h:break
                        if val<score*h:key|=1<<(i+pay)
                    else:
                        if (sig,key)in seen:continue
                        seen.add((sig,key));coord=[F(0)]*d
                        for j,t in zip(S,v):coord[j]=t
                        yield Atom(sig,key,tuple(coord))

def union(L):
    mask=0
    for t in L:mask|=t.mask
    return mask

def signs(L):
    m=0
    for t in L:m|=t.sign
    return m

class Local:
    def __init__(self,A,B,P,I,J):
        self.I=I;self.J=J;self.m=m=len(I);self.n=n=len(J)
        X=[[B[i][j]-P.cb[i]for i in I]for j in J]
        Y=[[A[i][j]-P.ca[j]for j in J]for i in I]
        self.X=tuple(vertices(X,0,m))
        self.Y=tuple(vertices(Y,m,0))
        self.nx=Atom(NIL,0,(F(0),)*m);self.ny=Atom(NIL,0,(F(0),)*n)
    @cached_property
    def edges(self):
        D=defaultdict(list)
        for x in self.X+(self.nx,):
            for y in self.Y+(self.ny,):
                if not x.mask&y.mask:
                    D[x.sign,y.sign,x.positive or y.positive].append((x,y))
        return list(D.items())
    def concepts(self,s,t):
        # The inactive symbol has an empty fact mask. It drops out of both closures.
        D=defaultdict(list)
        for mask in range(1<<(self.m+self.n)):
            A=[x for x in self.X if not x.mask&mask]
            U=tuple(x for x in A if x.sign&(s|ZERO));d=union(U)
            B=[y for y in self.Y if not y.mask&d]
            V=tuple(y for y in B if y.sign&(t|ZERO))
            if union(V)!=mask:continue
            u,v=signs(A),signs(B)
            if u&s!=s or v&t!=t:continue
            D[u&3,v&3,bool(u&ZERO),bool(v&ZERO),any(z.positive for z in U+V)].append((U,V))
        return list(D.items())
    def doc(self):
        return dict(rows=self.I,cols=self.J,X=[v.doc()for v in self.X],Y=[v.doc()for v in self.Y])

class Program:
    """Suffix counts for a labelled, constant-state branching program."""
    def __init__(self,layers,start,transition,finish):
        self.layers=layers;self.start=start;self.transition=transition
        N=len(layers);S=[{start}]
        for i,L in enumerate(layers):
            S.append({v for s in S[-1] for symbol,_ in L if (v:=transition(s,symbol))is not None})
        C=[{}for _ in range(N+1)];C[N]={s:1 for s in S[N] if finish(s)}
        for i in reversed(range(N)):
            for s in S[i]:
                z=sum(len(group)*C[i+1].get(transition(s,a),0)for a,group in layers[i])
                if z:C[i][s]=z
        self.C=C;self.total=C[0].get(start,0)
    def at(self,k):
        if not 0<=k<self.total:raise IndexError(k)
        s=self.start;out=[]
        for i,L in enumerate(self.layers):
            for a,group in L:
                t=self.transition(s,a);p=self.C[i+1].get(t,0)
                if k>=p*len(group):k-=p*len(group);continue
                q,k=divmod(k,p);out.append(group[q]);s=t;break
            else:raise ArithmeticError('miscounted state')
        return out

def extend(a,b):
    # 8 is the initial state. NIL means only inactive components have been seen.
    if a==8:return b
    if a in (PLUS,MINUS):return a if b==a else None
    if a==NIL:return b if b in (NIL,ZERO) else None
    return ZERO if b==NIL else None

def step_edge(q,a):
    u,v,z=q;s,t,w=a
    x=extend(u,s);y=extend(v,t)
    if x is None or y is None:return
    return x,y,z or w
def step_rectangle(q,a):
    u,v,x,y,z=q;s,t,j,k,w=a
    return u&s,v&t,x or j,y or k,z or w

class Blocks:
    def __init__(self,A,B,plan=None,exhaustive=False):
        if not A or not A[0] or len(A)!=len(B):raise ValueError('empty or unequal tables')
        if any(len(r)!=len(A[0]) or min(r)<=0 for r in A+B):raise ValueError('positive common dimensions required')
        self.A=A;self.B=B;self.m=len(A);self.n=len(A[0])
        self.plan=plan or propose(A,B,exhaustive)
        self.plan.check(A,B)
        if len(self.plan.blocks)==1 and (any(self.plan.ca) or any(self.plan.cb)):
            raise ValueError('one unsplit game must use zero baselines')
    @cached_property
    def chunks(self):
        return [Local(self.A,self.B,self.plan,I,J)for I,J in self.plan.blocks]
    @cached_property
    def pair_dp(self):
        return Program([u.edges for u in self.chunks],(8,8,False),step_edge,lambda q:q[0] and q[1] and q[2])
    def count(self):return self.pair_dp.total
    def lift(self,is_y,seq):
        v=[F(0)]*(self.n if is_y else self.m)
        for t,chunk in zip(seq,self.chunks):
            for j,u in zip(chunk.J if is_y else chunk.I,t.x):v[j]=u
        return norm(v)
    def pair_at(self,k):
        x,y=zip(*self.pair_dp.at(k))
        return self.lift(False,x),self.lift(True,y)
    def pairs(self,start=0,stop=None):
        for k in range(start,self.count() if stop is None else min(stop,self.count())):
            yield self.pair_at(k)
    @cached_property
    def rect_dp(self):
        result=[]
        for s,t in it.product(range(4),repeat=2):
            def ok(q):
                u,v,x,y,z=q
                return u==s and v==t and (s or x) and (t or y) and z
            p=Program([u.concepts(s,t)for u in self.chunks],(3,3,False,False,False),step_rectangle,ok)
            if p.total:result.append((s,t,p))
        return result
    def product_count(self):
        return sum(p.total for s,t,p in self.rect_dp)
    def selected(self,k):
        if k<0:raise IndexError(k)
        for s,t,p in self.rect_dp:
            if k<p.total:
                U,V=zip(*p.at(k));return s,t,U,V
            k-=p.total
        raise IndexError('product index')
    def axis_size(self,S,G):
        return (sum(sum(x.sign==ZERO for x in L)for L in G)
               +sum(math.prod(sum(x.sign==a for x in L)for L in G)for a in [PLUS,MINUS] if S&a))
    def axis(self,S,G,is_y):
        for a in [PLUS,MINUS]:
            if S&a:
                for x in it.product(*[tuple(z for z in L if z.sign==a)for L in G]):
                    yield self.lift(is_y,x)
        v=[chunk.ny if is_y else chunk.nx for chunk in self.chunks]
        for i,L in enumerate(G):
            nil=v[i]
            for x in L:
                if x.sign==ZERO:v[i]=x;yield self.lift(is_y,v)
            v[i]=nil
    def product_at(self,k):
        s,t,U,V=self.selected(k)
        return tuple(sorted(self.axis(s,U,False))),tuple(sorted(self.axis(t,V,True)))
    def products(self,start=0,stop=None):
        for i in range(start,self.product_count() if stop is None else min(stop,self.product_count())):
            yield self.product_at(i)
    def compact(self,k):
        s,t,U,V=self.selected(k)
        def record(G,A):
            return [[(c.Y if A else c.X).index(x) for x in L]for c,L in zip(self.chunks,G)]
        def support(G,A):
            return sorted(j for c,L in zip(self.chunks,G)for h,j in enumerate(c.J if A else c.I)
                          if any(x.x[h] for x in L))
        return dict(index=k,x_enabled=s,y_enabled=t,X_sizes=self.axis_size(s,U),Y_sizes=self.axis_size(t,V),
                    rows=support(U,False),columns=support(V,True),X=record(U,False),Y=record(V,True))
    def strategy_at(self,k,is_y,index):
        """One extreme strategy of a maximal product, without expanding either axis."""
        s,t,U,V=self.selected(k)
        if index<0:raise IndexError(index)
        flags,G=(t,V) if is_y else (s,U)
        for a in [PLUS,MINUS]:
            if not (flags&a):continue
            choices=[tuple(z for z in L if z.sign==a)for L in G]
            size=math.prod(map(len,choices))
            if index>=size:index-=size;continue
            out=[]
            for L in reversed(choices):
                index,w=divmod(index,len(L));out.append(L[w])
            return self.lift(is_y,reversed(out))
        for i,L in enumerate(G):
            for x in L:
                if x.sign!=ZERO:continue
                if not index:
                    out=[c.ny if is_y else c.nx for c in self.chunks];out[i]=x
                    return self.lift(is_y,out)
                index-=1
        raise IndexError('extreme strategy index')
    def document(self,with_products=True):
        doc=dict(format='Nash-signed-blocks-1',shape=[self.m,self.n],ca=self.plan.ca,cb=self.plan.cb,
                 width=self.plan.width,blocks=[c.doc()for c in self.chunks],extreme_count=self.count())
        if with_products:doc.update(product_count=self.product_count())
        return doc

def direct(A,B):
    """Standalone reference without decomposition, including rectangular games."""
    m=len(A);n=len(A[0])
    X=list(vertices(transpose(B),0,m,False))[1:]
    all_=(1<<len(X))-1
    empty=[all_ for _ in range(m+n)]
    for i,x in enumerate(X):
        k=x.mask
        while k:
            bit=k&-k;k-=bit;empty[bit.bit_length()-1]^=1<<i
    Y=vertices(A,m,0,False);next(Y)
    for y in Y:
        h=all_;k=y.mask
        while k and h:
            bit=k&-k;k-=bit;h&=empty[bit.bit_length()-1]
        if h:w=norm(y.x)
        while h:
            v=h&-h;h-=v
            yield norm(X[v.bit_length()-1].x),w

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--exhaustive',action='store_true',help='exact minimum-width recognition with triples and balanced cuts')
    parser.add_argument('--count',action='store_true')
    parser.add_argument('--describe',action='store_true')
    parser.add_argument('--factors',action='store_true')
    parser.add_argument('--product',type=int)
    parser.add_argument('--pair',type=int)
    a=parser.parse_args()
    A,B=game_read(a.game);z=Blocks(A,B,exhaustive=a.exhaustive)
    info=dict(width=z.plan.width,blocks=len(z.plan.blocks))
    if a.describe:out=info
    elif a.factors:out=z.document()
    elif a.product is not None:out=z.compact(a.product)
    elif a.pair is not None:
        x,y=z.pair_at(a.pair);s,t=verify_solution(A,B,x,y)
        out=dict(x=x,y=y,row_payoff=s,column_payoff=t)
    elif a.count:out=dict(**info,extreme_count=z.count(),product_count=z.product_count())
    else:
        for x,y in z.pairs():
            u,v=verify_solution(A,B,x,y);print(2,*y,u);print(1,*x,v)
        print('*Number of equilibria found:',z.count());sys.exit(0)
    print(json.dumps(out,default=str,indent=2))
