"""Maximal nonempty products of extreme equilibrium pairs.
Reused from the first-round exact solver. NextClosure on each component.
"""
from collections import defaultdict
def products(sols):
    # Split the bipartite graph before Ganter's NextClosure.
    adj=defaultdict(set);rev=defaultdict(set)
    for x,y in sols:adj[x].add(y);rev[y].add(x)
    done=set()
    for x in sorted(adj):
        if x in done:continue
        left={x};right=set();q=[x]
        while q:
            u=q.pop()
            for v in adj[u]-right:
                right.add(v)
                for w in rev[v]-left:left.add(w);q.append(w)
        done.update(left)
        X=sorted(left);Y=sorted(right)
        if all(len(adj[u])==len(Y) for u in X):
            yield tuple(X),tuple(Y);continue
        yid={v:i for i,v in enumerate(Y)}
        masks=[sum(1<<yid[v] for v in adj[u])for u in X]
        def close(a):
            b=(1<<len(Y))-1
            for i,v in enumerate(masks):
                if a>>i&1:b&=v
            return sum(1<<i for i,v in enumerate(masks) if v&b==b),b
        a,b=close(0)
        while True:
            if a and b:yield tuple(x for i,x in enumerate(X)if a>>i&1),tuple(y for j,y in enumerate(Y)if b>>j&1)
            for i in reversed(range(len(X))):
                if a>>i&1:continue
                prefix=(1<<i)-1
                u,v=close((a&prefix)|(1<<i))
                if u&prefix==a&prefix:
                    a,b=u,v;break
            else:break
