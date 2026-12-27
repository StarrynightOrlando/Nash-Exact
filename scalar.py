"""Rank-one branch of aggregate.py. Pivot equations fix the single shared value.
A single sum table handles all candidate sums at that value, then checks the
pivot mass exactly. Rank zero and higher ranks use the generic algorithm."""
from aggregate import *

class Scalar(Aggregates):
    def tables(self):
        if self.rank!=1:
            yield from super().tables();return
        stats=self.stats=Counter()
        parts=len(self.parts)
        @lru_cache(maxsize=16384)
        def local(i,h):return self.decode(i,h,None)
        def combine(piv,D,flags):
            effect=multiply(self.U,(D,));cand=[]
            for i in range(parts):
                if i in piv:
                    if effect[i]!=piv[i].charge:return None
                    l=[(piv[i],None)]
                else:l=[(o,v) for o,v,tight in local(i,effect[i]if i<self.b else 0)
                              if i not in flags or tight==flags[i]]
                if not l:return None
                cand.append(l)
            dp=[{(0,):1}];stats['dp_calls']+=1
            for group in cand:
                M=Counter(o.base[0] for o,v in group)
                w=defaultdict(int)
                for (a,),count in dp[-1].items():
                    for t,k in M.items():w[a+t,]+=count*k
                stats['dp_states']+=len(w);stats['max_targets']=max(stats['max_targets'],len(w))
                dp.append(dict(w))
            return dp,cand
        for piv in self.pivotsets():
            stats['pivots']+=1
            if not piv:
                targets={0}
                for choices in self.ordinary:
                    M={o.base[0] for o in choices}
                    targets={x+y for x in targets for y in M}
                    stats['max_targets']=max(stats['max_targets'],len(targets))
                for D in sorted(targets):
                    stats['systems']+=1
                    out=combine(piv,D,{})
                    if out is not None:
                        dp,cand=out
                        if (D,) in dp[-1]:
                            stats['successful_tables']+=1
                            yield (D,),dp,cand
            else:
                i,=piv
                for active,rows,rhs,flags in self.charts(piv):
                    h,=active
                    D=F(rhs[0],self.U[h][0])
                    stats['systems']+=1
                    out=combine(piv,D,flags)
                    if out is None:continue
                    dp,cand=out
                    for target in dp[-1]:
                        v=F(D-target[0],piv[i].vector[0])
                        if v>0 and (not piv[i].capped or v<1):
                            stats['successful_tables']+=1
                            chosen=cand.copy();chosen[i]=[(piv[i],v)]
                            yield target,dp,chosen

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    parser.add_argument('--count',action='store_true')
    parser.add_argument('--max-rank',type=int,default=None)
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    z=Scalar(*pair(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None))
    if args.max_rank is not None and z.rank>args.max_rank:raise ValueError('rank limit')
    print(f'a={z.a} b={z.b} rank={z.rank} height={z.height} patterns={z.space}',file=sys.stderr)
    if args.count:n=z.count()
    else:
        n=0
        for x,y in z.pairs():
            u,v=verify_solution(A,B,x,y)
            print(2,*y,u);print(1,*x,v);n+=1
    print('*Number of equilibria found:',n);print(dict(z.stats),file=sys.stderr)
if __name__=='__main__':main()
