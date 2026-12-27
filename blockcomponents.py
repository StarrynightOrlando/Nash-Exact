"""Connected components and isolated Nash equilibria without global graph expansion.
Nonzero charts use bipartite graph products. Zero-chart vertices suffice to
mediate every contact between distinct nonzero sign products.
"""
from blocks import *

class Forest:
    def __init__(self):
        self.p={};self.size={}
    def find(self,v):
        if v not in self.p:self.p[v]=v;self.size[v]=1
        while self.p[v]!=v:
            self.p[v]=self.p[self.p[v]];v=self.p[v]
        return v
    def merge(self,u,v):
        a,b=self.find(u),self.find(v)
        if a==b:return
        if self.size[a]<self.size[b]:a,b=b,a
        self.p[b]=a;self.size[a]+=self.size[b]
    def clique(self,G):
        G=iter(G);a=next(G,None)
        if a is None:return
        self.find(a)
        for v in G:self.merge(a,v)
    def count(self):return len({self.find(k)for k in self.p})

def fuse(F,sets):
    """Tags in different nonempty blocks can co-occur independently."""
    groups=[g for g in sets if g]
    if len(groups)>=2:F.clique(it.chain.from_iterable(groups))

def graphs(obj):
    T=obj.chunks;N=len(T)
    L=[(u.X,u.Y)for u in T]
    def opts(i,side,sign):return tuple(q for q in L[i][side]if q.sign==sign)
    lists={(i,side,s):opts(i,side,s)for i in range(N)for side in (0,1)for s in (PLUS,MINUS,ZERO)}
    Zs=[[[(a,i,z)for z in lists[i,a,ZERO]]for i in range(N)]for a in (0,1)]
    Z=[list(it.chain.from_iterable(group))for group in Zs]
    core=Forest();deg=Counter();first={}
    for x in Z[0]:
        for y in Z[1]:
            if x[1]!=y[1]or not x[2].mask&y[2].mask:
                core.merge(x,y)
                deg[x]+=1;deg[y]+=1
                first[x]=('zero',y);first[y]=('zero',x)
    # A vertex of sign s may only have zero-ray neighbors. Include all such stars.
    for side in (0,1):
        for s in (PLUS,MINUS):
            choices=[lists[i,side,s]for i in range(N)]
            total=math.prod(map(len,choices))
            if not total:continue
            groups=[]
            for i,M in enumerate(choices):
                S=set();scale=total//len(M)
                for q in M:
                    tags=[z for z in Zs[1-side][i]if not z[2].mask&q.mask]
                    core.clique(tags);S.update(tags)
                    for z in tags:
                        deg[z]+=scale
                        if deg[z]==1:first[z]=('tuple',side,s,i,q)
                groups.append(S)
            fuse(core,groups)
    assert set(core.p)==set(deg)
    plain=singles=0
    for s,t in it.product([PLUS,MINUS],repeat=2):
        all_comp=[];contacts=[]
        for i in range(N):
            W=Forest()
            for u in lists[i,0,s]:
                for v in lists[i,1,t]:
                    if not u.mask&v.mask:W.merge((0,u),(1,v))
            if not W.p:break
            M=defaultdict(set)
            for x in W.p:
                a,u=x
                root=W.find(x)
                M[root].update(v for v in Zs[1-a][i]if not u.mask&v[2].mask)
            all_comp.append((sum(not g for g in M.values()),
                             sum(not g and W.size[k]==2 for k,g in M.items())))
            contacts.append(list(M.values()))
        else:
            # At least one edge component can be chosen in every block.
            plain+=math.prod(n for n,v in all_comp)
            singles+=math.prod(v for n,v in all_comp)
            union_by_block=[]
            for bucket in contacts:
                for group in bucket:core.clique(group)
                union_by_block.append(set().union(*bucket))
            fuse(core,union_by_block)
    assert set(core.p)==set(deg)
    # The all-origin component has one edge and no zero-chart contact.
    plain-=1;singles-=1;through=core.count()
    def degree(qs,side):
        k=0
        for sign in [PLUS,MINUS]:
            k+=math.prod(sum(not a.mask&u.mask for u in lists[i,1-side,sign])for i,a in enumerate(qs))
        k+=sum(not a.mask&u.mask for i,a in enumerate(qs)for u in lists[i,1-side,ZERO])
        return k
    for v,n in deg.items():
        if n!=1:continue
        d=first[v]
        if d[0]=='zero':
            if v[0]==0 and deg[d[1]]==1:singles+=1
        else:
            _,side,s,i,q=d
            qs=[q if j==i else lists[j,side,s][0]for j in range(N)]
            if degree(qs,side)==1:singles+=1
    assert plain>=0 and 0<=singles<=plain+through
    return dict(components=plain+through,isolated=singles,nontrivial_components=plain+through-singles,
                components_with_zero_chart=through,active_zero_vertices=len(core.p))
if __name__=='__main__':
    A,B=game_read(sys.argv[1])
    print(graphs(Blocks(A,B)))
