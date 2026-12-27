"""Exact scalar feedback, allowing a local term and shared term on the SAME coordinate.
The coefficient matrix is inferred by off-block rank-one completion and verified exactly.
No nondegeneracy promise. Polynomial delay for polynomial total lattice height.
"""
from common import *
from paths import components,pair
from dataclasses import dataclass
from functools import lru_cache

def complete_one(X,owner):
    b=len(X)
    if not b:return [],[F(0)]*len(owner),[F(0)]*len(owner)
    m=len(owner);U=[None]*b;G=[None]*m
    edges=[[j for j,v in enumerate(row)if v and owner[j]!=i]for i,row in enumerate(X)]
    for start in range(b):
        if U[start] is not None or not edges[start]:continue
        U[start]=F(1);q=[start]
        while q:
            i=q.pop()
            for j in edges[i]:
                v=X[i][j]/U[i]
                if G[j] is not None:
                    if G[j]!=v:raise ValueError('incompatible scalar ratios')
                    continue
                G[j]=v
                for l in range(b):
                    if owner[j]!=l and X[l][j]:
                        z=X[l][j]/v
                        if U[l] is None:U[l]=z;q.append(l)
                        elif U[l]!=z:raise ValueError('incompatible scalar row')
    U=[v or F(0) for v in U];G=[v or F(0)for v in G]
    A=[]
    for j,k in enumerate(owner):
        A.append(X[k][j]-U[k]*G[j] if k>=0 else F(0))
    for i in range(b):
        if any((A[j]if owner[j]==i else 0)+U[i]*G[j]!=X[i][j] for j in range(m)):
            raise ValueError('no scalar factorization respecting zeros')
    return U,G,A

@dataclass(frozen=True)
class Opt:
    pos:int
    tag:str
    a:F=F(0)        # local coefficient of the free head
    rhs:F=F(0)
    cap:bool=False
    g:F=F(0)
    B:F=F(0)        # constant part of the aggregate
    slope:F=F(0)    # coefficient multiplying D in the aggregate
    def resolve(self,u,D):
        y=u*D
        if self.tag=='cycle':return 1,False
        if self.tag=='empty':
            if y>1:return
            return 0,bool(u and y==1)
        if self.tag in ('cap','free'):
            if y!=self.rhs:return
            return 1,bool(u)
        z=F(self.rhs-y,self.a)
        if z>0 and (not self.cap or z<=1):return z,bool(self.cap and z==1 and u)
    def equation(self,u):
        if not u:return
        if self.tag=='empty':return 1/u
        if self.tag in ('cap','free'):return self.rhs/u
        if self.tag=='solve' and self.cap:return (self.rhs-self.a)/u

class RankOne:
    def __init__(self,P,Q):
        if not P.reg or not Q.reg:raise ValueError('need certificates of strictly positive maximal bonuses')
        d=P.d;self.d=d
        cc=list(components(P,Q));pa=[p for p,cycle in cc if not cycle];cy=[p for p,cycle in cc if cycle]
        self.parts=pa+cy;self.b=b=len(pa);self.a=len(cy)
        self.space=(1<<len(cy))*math.prod(len(p)+1 for p in pa)
        self.unit=[F(1)]*(2*d);bounded=[False]*(2*d)
        for obj,start in [(P,0),(Q,d)]:
            for i,z in obj.inv.items():
                j=obj.arc[i]+start;self.unit[j]=z;bounded[j]=True
        owner=[-1]*(2*d)
        for i,p in enumerate(pa):
            for j in p:owner[j]=i
        X=[[0]*(2*d)for _ in range(b)]
        for i,p in enumerate(pa):
            j=p[-1];raw=P.err[j-d] if j>=d else Q.err[j];off=0 if j>=d else d
            for k,t in enumerate(raw):X[i][off+k]=self.unit[off+k]*t
        U,G,A=complete_one(X,owner);self.U=U+[F(0)]*len(cy)
        self.overlap=sum(bool(g and a) for g,a in zip(G,A))
        self.ordinary=[];self.free=[];self.levels=set()
        for i,v in enumerate(self.parts):
            oo=[Opt(len(v),'empty'if i<b else 'cycle')];s=F(0);h=F(1);u=self.U[i]
            for k in range(len(v)-1,-1,-1):
                j=v[k];g=G[j];a=A[j];c=bounded[j]
                if i<b:
                    if a:
                        oo.append(Opt(k,'solve',a,h,c,g,s+g*h/a,-g*u/a))
                    else:
                        if c:oo.append(Opt(k,'cap',a,h,c,g,s+g))
                        if g:self.free.append((i,Opt(k,'free',a,h,c,g,s)))
                s+=g;h-=a
            if i>=b:oo.append(Opt(0,'cycle',B=s))
            self.ordinary.append(oo)
            self.levels.update(z for z in [o.equation(u) for o in oo]if z is not None)
        self.stats=Counter()

    def tables(self):
        stats=self.stats=Counter()
        @lru_cache(maxsize=16384)
        def local(i,D):
            return [(o,v)for o in self.ordinary[i] if (v:=o.resolve(self.U[i],D)) is not None]
        def tab(D,pivot=-1,opt=None):
            data=[]
            for i in range(len(self.parts)):
                if i==pivot:
                    v=opt.resolve(self.U[i],D)
                    if v is None:return
                    lst=[(opt,v)]
                else:lst=local(i,D)
                if not lst:return
                data.append(lst)
            stats['tables']+=1
            dp=[{(F(0),F(0),False):1}]
            for lst in data:
                m=Counter((o.B,o.slope,active)for o,(_,active) in lst)
                w=defaultdict(int)
                for (u,l,h),c in dp[-1].items():
                    for (a,b,f),v in m.items():
                        w[u+a,l+b,h or f]+=c*v
                dp.append(w);stats['states']+=len(w)
            for (constant,slope,extra),number in dp[-1].items():
                rem=D*(1-slope)-constant
                if pivot<0:
                    if rem or (slope==1 and not extra):continue
                    y=None
                else:
                    if not extra:continue
                    y=rem/opt.g
                    if y<=0 or (opt.cap and y>=1):continue
                yield number,(constant,slope,extra),dp,data,pivot,y
        targets={(F(0),F(0))}
        for L in self.ordinary:
            V={(o.B,o.slope) for o in L}
            targets={(a+c,b+d)for a,b in targets for c,d in V}
            stats['max_targets']=max(stats['max_targets'],len(targets))
        values={a/(1-b)for a,b in targets if b!=1}
        if (0,1)in targets:values.update(self.levels)
        for D in sorted(values):
            stats['systems']+=1
            yield from tab(D)
        for i,o in self.free:
            u=self.U[i]
            if not u and o.rhs!=0:continue
            for D in ([o.rhs/u]if u else sorted(self.levels)):
                stats['systems']+=1
                yield from tab(D,i,o)
    def count(self):
        z=sum(n for n,*_ in self.tables())-1;assert z>=1;return z
    def pairs(self):
        arr=[None]*len(self.parts)
        def gen(i,target,dp,data,pivot,y):
            if i==0:
                x=[F(0)]*(2*self.d)
                for p,(o,v)in zip(self.parts,arr):
                    if o.pos==len(p):continue
                    j=p[o.pos];x[j]=self.unit[j]*v
                    for j in p[o.pos+1:]:x[j]=self.unit[j]
                if any(x):yield norm(x[:self.d]),norm(x[self.d:])
                return
            a,b,extra=target
            for o,(v,tight)in data[i-1]:
                arr[i-1]=(o,y if i-1==pivot else v)
                for prev in (False,True):
                    if (prev or tight)!=extra:continue
                    r=(a-o.B,b-o.slope,prev)
                    if r in dp[i-1]:yield from gen(i-1,r,dp,data,pivot,y)
        for _,target,dp,data,pivot,y in self.tables():
            yield from gen(len(self.parts),target,dp,data,pivot,y)

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    parser.add_argument('--count',action='store_true')
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    z=RankOne(*pair(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None))
    if args.count:n=z.count()
    else:
        n=0
        for x,y in z.pairs():
            u,v=verify_solution(A,B,x,y)
            print(2,*y,u);print(1,*x,v);n+=1
    print('*Number of equilibria found:',n);print(dict(z.stats),file=sys.stderr)
if __name__=='__main__':main()
