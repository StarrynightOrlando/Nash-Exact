"""Exact arbitrary-rank overlapping shared contributions.

Provide local coefficients on the 2d normalized coordinates, or each local row in
the original bonus units (see the README). The residual factors are derived
and verified. A sufficient minor test may also recover uniquely determined local
coefficients. The algorithm is pseudopolynomial only at fixed rank.
"""
from aggregate import *

def unit_system(P,Q):
    d=P.d
    cc=list(components(P,Q));pa=[p for p,cycle in cc if not cycle];cy=[p for p,cycle in cc if cycle]
    unit=[F(1)]*(2*d);bounded=[False]*(2*d)
    for obj,start in [(P,0),(Q,d)]:
        for i,z in obj.inv.items():
            j=obj.arc[i]+start;unit[j]=z;bounded[j]=True
    owner=[-1]*(2*d);X=[[F(0)]*(2*d)for _ in pa]
    for i,p in enumerate(pa):
        for j in p:owner[j]=i
        h=p[-1];raw=P.err[h-d] if h>=d else Q.err[h];off=0 if h>=d else d
        for j,t in enumerate(raw):X[i][off+j]=unit[off+j]*t
    return pa,cy,unit,bounded,owner,X

def by_minors(X,owner,r):
    b=len(X)
    if r<0 or r>b:raise ValueError('invalid rank bound')
    coeff=[F(0)]*len(owner)
    for row in range(b):
        # The unknown entries are confined to (owner[j],j). A fully observed
        # invertible r by r block determines every missing column of this row.
        owned=[j for j,i in enumerate(owner)if i==row]
        for R in it.combinations([i for i in range(b)if i!=row],r):
            J=[j for j,i in enumerate(owner)if i!=row and i not in R]
            ids=independent_rows([[X[i][j]for i in R]for j in J])
            if len(ids)<r:continue
            columns=[J[j]for j in ids]
            A=[[X[i][j]for i in R]for j in columns]
            v=solve(A,[X[row][j]for j in columns]);assert v is not None
            for j in owned:coeff[j]=X[row][j]-sum(a*X[i][j] for a,i in zip(v,R))
            break
        else:raise ValueError('simple minor certificate insufficient at this rank')
    Y=[[x-(coeff[j]if owner[j]==i else 0)for j,x in enumerate(z)]for i,z in enumerate(X)]
    if len(independent_rows(Y))>r:raise ValueError('forced completion violates rank bound')
    return coeff

class Shared(Aggregates):
    def __init__(self,P,Q,alpha=None,rank_bound=None):
        if not P.reg or not Q.reg:raise ValueError('at least one regular row on both sides')
        pa,cy,unit,bounded,owner,X=unit_system(P,Q)
        d=P.d;self.d=d;self.P=P;self.Q=Q;self.b=b=len(pa);self.a=len(cy)
        self.parts=pa+cy;self.unit=unit
        self.space=(1<<len(cy))*math.prod(len(p)+1 for p in pa)
        if alpha is None:
            if rank_bound is not None:alpha=by_minors(X,owner,rank_bound)
            else:
                alpha=[X[h][j]if h>=0 and all(i==h or not row[j] for i,row in enumerate(X))else 0 for j,h in enumerate(owner)]
        if len(alpha)!=2*d:raise ValueError('expected alpha on 2d coordinates')
        self.alpha=alpha=list(map(F,alpha))
        for j,i in enumerate(owner):
            if i>=0:X[i][j]-=alpha[j]
            elif alpha[j]:raise ValueError('cycle has no local term')
        self.U,G=compress(X);self.rank=r=len(G)
        if rank_bound is not None and r>rank_bound:raise ValueError('residual rank too high')
        self.gamma=Gamma=[tuple(row[j]for row in G)for j in range(2*d)]
        self.overlap=sum(bool(a and any(g))for a,g in zip(alpha,Gamma))
        self.axes=r+r*r;zero=(0,)*r;self.zero=(0,)*self.axes
        self.ordinary=ordinary=[];self.pivots=pivots=[];self.levels=[]
        for i,p in enumerate(self.parts):
            oo=[Option(len(p),'empty'if i<b else 'cycle',self.zero)]
            ff=[];s=zero;h=F(1)
            for k in range(len(p)-1,-1,-1):
                j=p[k];u=Gamma[j];a=alpha[j];cap=bounded[j]
                if i<b:
                    if a:
                        data=tuple(c+v*h/a for v,c in zip(u,s))+tuple(-v*t/a for v in u for t in self.U[i])
                        oo.append(Option(k,'solve',data,h,a,cap))
                    else:
                        if cap:oo.append(Option(k,'cap',add(s,u)+(0,)*(r*r),h))
                        if u!=zero:ff.append(Option(k,'free',s+(0,)*(r*r),h,a,cap,u))
                s=add(s,u);h-=a
            if i>=b:oo.append(Option(0,'cycle',s+(0,)*(r*r)))
            ordinary.append(oo);pivots.append(ff)
            self.levels.append(sorted({v.rhs()for v in oo if v.rhs()is not None}))
        # Primitive integer keys are counted for the height statistic. Python's
        # actual sparse keys use the exact equivalent rational sum tuples.
        keys=[o.base for l in ordinary+pivots for o in l]
        mul=[]
        for j in range(self.axes):
            L=math.lcm(*(x[j].denominator for x in keys))
            mul.append(F(L,math.gcd(*(int(x[j]*L)for x in keys))or 1))
        self.height=sum(max([max((abs(int(x*y))for x,y in zip(o.base,mul)),default=0)
                             for o in ordinary[i]+pivots[i]])for i in range(len(self.parts)))
        self.stats=Counter()

    def determine(self,piv,target):
        """Generate candidate (D, pivot masses) with local greedy-basis conditions."""
        r=self.rank;p=len(piv);k=r+p
        global_eq=[]
        for i in range(r):
            line=tuple(int(i==j)-target[r+i*r+j]for j in range(r))+tuple(-o.vector[i]for o in piv.values())
            global_eq.append((line,target[i]))
        for i,o in piv.items():global_eq.append((self.U[i]+(0,)*p,o.charge))
        ids=independent_rows([v for v,_ in global_eq])
        H=[global_eq[i][0]for i in ids];rhs=[global_eq[i][1] for i in ids]
        order=[i for i in range(self.b)if i not in piv]
        def extend(at,A,B,flags):
            if len(A)==k:
                self.stats['systems']+=1
                sol=solve(A,B);assert sol is not None
                if any(dot(row,sol)!=b for row,b in global_eq):return
                masses=dict(zip(piv,sol[r:]))
                if any(y<=0 or (piv[i].capped and y>=1)for i,y in masses.items()):return
                yield tuple(sol[:r]),masses,flags
                return
            if len(A)+len(order)-at<k:return
            i=order[at];v=self.U[i]+(0,)*p
            if len(independent_rows(A+[v]))>len(A):
                for h in self.levels[i]:
                    yield from extend(at+1,A+[v],B+[h],{**flags,i:True})
                yield from extend(at+1,A,B,{**flags,i:False})
            else:yield from extend(at+1,A,B,flags)
        yield from extend(0,H,rhs,{})

    def tables(self):
        stats=self.stats=Counter()
        @lru_cache(maxsize=16384)
        def local(i,h):return self.decode(i,h,None)
        for piv in self.pivotsets():
            stats['pivots']+=1
            targets={self.zero}
            for i,L in enumerate(self.ordinary):
                inc={piv[i].base} if i in piv else {o.base for o in L}
                targets={add(a,b) for a in targets for b in inc}
                stats['max_targets']=max(stats['max_targets'],len(targets))
            stats['aggregate_guesses']+=len(targets)
            for target in sorted(targets):
                for D,values,flags in self.determine(piv,target):
                    effect=multiply(self.U,D);cand=[]
                    for i in range(len(self.parts)):
                        if i in piv:L=[(piv[i],values[i])]
                        else:
                            L=[(o,v) for o,v,tight in local(i,effect[i]if i<self.b else 0)
                               if i not in flags or tight==flags[i]]
                        if not L:break
                        cand.append(L)
                    if len(cand)!=len(self.parts):continue
                    dp=[{self.zero:1}];stats['dp_calls']+=1
                    for group in cand:
                        M=Counter(o.base for o,v in group)
                        w=defaultdict(int)
                        for a,count in dp[-1].items():
                            for t,k in M.items():w[add(a,t)]+=count*k
                        stats['dp_states']+=len(w)
                        dp.append(dict(w))
                    if target in dp[-1]:
                        stats['successful_tables']+=1
                        yield target,dp,cand

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    parser.add_argument('--count',action='store_true')
    parser.add_argument('--local',help='JSON list of rational normalized local coefficients, 2d entries')
    parser.add_argument('--rank',type=int,help='try a forced completion of this rank if no local array is supplied')
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    z=Shared(*pair(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None),
             alpha=json.loads(Path(args.local).read_text())if args.local else None,rank_bound=args.rank)
    print(f'a={z.a} b={z.b} rank={z.rank} overlap={z.overlap} height={z.height}',file=sys.stderr)
    if args.count:n=z.count()
    else:
        n=0
        for x,y in z.pairs():
            u,v=verify_solution(A,B,x,y)
            print(2,*y,u);print(1,*x,v);n+=1
    print('*Number of equilibria found:',n);print(dict(z.stats),file=sys.stderr)
if __name__=='__main__':main()
