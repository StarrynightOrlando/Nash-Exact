"""Block-local exceptional rows plus low-rank shared linear forms.

Disjoint case: a coordinate is either local to one path or shared, never both.
The row space of the nonlocal columns is found from the supplied matrices.
The solver never needs the formula for a test family, the number of outputs,
or a nondegeneracy promise. See Paper V for parameter bounds and assumptions.
"""
from common import *
from paths import pair,components
from dataclasses import dataclass
from functools import lru_cache

def add(x,y):return tuple(a+b for a,b in zip(x,y))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def multiply(A,x):return tuple(dot(row,x)for row in A)
def independent_rows(M):
    """Indices of an independent spanning list of rows, greedy in input order."""
    B={}
    for i,row in enumerate(M):
        v=list(map(F,row))
        for c,(_,p) in B.items():
            if v[c]:v=[a-v[c]*b for a,b in zip(v,p)]
        j=next((k for k,x in enumerate(v)if x),None)
        if j is not None:B[j]=(i,[x/v[j]for x in v])
    return tuple(i for i,_ in B.values())

def compress(M):
    """Factor M=U Gamma with independent, primitive integral rows of Gamma."""
    rows=independent_rows(M)
    if not rows:return [()for _ in M],[]
    G=[]
    for j in rows:
        L=math.lcm(*(x.denominator for x in M[j]))
        y=[int(x*L)for x in M[j]];g=math.gcd(*y)
        G.append([x//g for x in y])
    ix=independent_rows(zip(*G));assert len(ix)==len(rows)
    H=[[r[j]for r in G]for j in ix]
    U=[]
    for row in M:
        a=solve(H,[row[j]for j in ix]);assert a is not None
        assert list(multiply(zip(*G),a))==list(row)
        U.append(tuple(a))
    return U,G

@dataclass(frozen=True)
class Option:
    at:int             # initial position in component, len for the empty choice
    kind:str           # empty, cycle, solve, cap, free
    base:tuple         # integer sum of shared coordinates, excluding a free variable
    charge:F=F(0)      # required RHS for the local equality: alpha*y + U.S = charge
    alpha:F=F(0)
    capped:bool=False
    vector:tuple=()
    def rhs(self):
        if self.kind=='empty':return F(1)
        if self.kind=='solve':return self.charge-self.alpha if self.capped else None
        if self.kind=='cap' or self.kind=='free':return self.charge
        return None

class Aggregates:
    def __init__(self,P,Q):
        if not P.reg or not Q.reg:raise ValueError('at least one regular row on each side required by this implementation')
        self.P=P;self.Q=Q;d=P.d;self.d=d
        cc=list(components(P,Q));paths=[p for p,cycle in cc if not cycle];cycles=[p for p,cycle in cc if cycle]
        self.parts=paths+cycles;self.b=b=len(paths);self.a=len(cycles)
        self.space=(1<<self.a)*math.prod(len(p)+1 for p in paths)
        unit=[F(1)]*(2*d);bounded=[False]*(2*d)
        for obj,start in [(P,0),(Q,d)]:
            for i,z in obj.inv.items():
                j=obj.arc[i]+start;unit[j]=z;bounded[j]=True
        self.unit=unit
        own={v:i for i,p in enumerate(paths)for v in p}
        X=[[0]*(2*d)for _ in paths]
        for j,p in enumerate(paths):
            i=p[-1];r=P.err[i-d] if i>=d else Q.err[i]
            offset=0 if i>=d else d
            for k,t in enumerate(r):X[j][offset+k]=unit[offset+k]*t
        alpha=[F(0)]*(2*d)
        for v,i in own.items():
            if all(j==i or not X[j][v]for j in range(b)):
                alpha[v]=X[i][v];X[i][v]=F(0)
        self.U,G=compress(X);self.rank=r=len(G);self.alpha=alpha
        self.zero=(0,)*r
        self.gamma=Gamma=[tuple(row[j]for row in G)for j in range(2*d)]
        self.ordinary=ordinary=[];self.pivots=pivots=[];self.levels=[]
        for i,p in enumerate(self.parts):
            oo=[Option(len(p),'empty' if i<b else 'cycle',self.zero)]
            ff=[];s=self.zero;h=F(1)
            for k in range(len(p)-1,-1,-1):
                j=p[k];u=Gamma[j];a=alpha[j];cap=bounded[j]
                if i<b:
                    if a:
                        assert u==self.zero
                        oo.append(Option(k,'solve',s,h,a,cap))
                    else:
                        if cap:oo.append(Option(k,'cap',add(s,u),h))
                        if u!=self.zero:ff.append(Option(k,'free',s,h,F(0),cap,u))
                s=add(s,u);h-=a
            if i>=b:oo.append(Option(0,'cycle',s))
            ordinary.append(oo);pivots.append(ff)
            self.levels.append(tuple(sorted({v.rhs()for v in oo if v.rhs()is not None})))
        self.height=sum(max([max(map(abs,o.base),default=0)for o in ordinary[i]+pivots[i]]) for i in range(len(self.parts)))
        self.stats=Counter()

    def prune_constant_rows(self):
        """A zero row of U has no shared contribution at any aggregate.
        Discard impossible free starts and test ordinary starts once here.
        """
        removed=0
        for i,row in enumerate(self.U):
            if any(row):continue
            old=len(self.ordinary[i])+len(self.pivots[i])
            self.ordinary[i]=[o for o,_,_ in self.decode(i,F(0),None)]
            self.pivots[i]=[o for o in self.pivots[i]if not o.charge]
            self.levels[i]=tuple(sorted({v.rhs()for v in self.ordinary[i]if v.rhs()is not None}))
            removed+=old-len(self.ordinary[i])-len(self.pivots[i])
        return removed

    def pivotsets(self):
        H=[i for i in range(self.b)if self.pivots[i]]
        for k in range(1+min(len(H),self.rank)):
            for idx in it.combinations(H,k):
                for P in it.product(*(self.pivots[i]for i in idx)):
                    if len(independent_rows([v.vector for v in P]))==k:
                        yield dict(zip(idx,P))

    def charts(self,piv):
        """A nonsingular greedy basis on the shared degrees of freedom.
        Required pivot equalities come first. For prior eligible rows skipped by
        the basis, impose strict slack in the subsequent per-option test.
        """
        p=len(piv)
        if p==0:yield (),(),(),{};return
        coef=[tuple(dot(row,opt.vector)for opt in piv.values()) for row in self.U]
        order=list(piv)+[i for i in range(self.b)if i not in piv]
        def branch(k,indices,rows,flags):
            if len(rows)==p:
                rhs=[(piv[i].charge,) if i in piv else self.levels[i]for i in indices]
                for h in it.product(*rhs):yield tuple(indices),tuple(rows),h,flags
                return
            if k==len(order)or len(order)-k<p-len(rows):return
            i=order[k];v=coef[i]
            if len(independent_rows(rows+[v]))>len(rows):
                yield from branch(k+1,indices+[i],rows+[v],{**flags,i:True})
                if i not in piv:yield from branch(k+1,indices,rows,{**flags,i:False})
            else:yield from branch(k+1,indices,rows,flags)
        yield from branch(0,[],[],{})

    def decode(self,index,offset,mu):
        """Valid options and the values of their first coordinate at a fixed shared sum."""
        valid=[]
        if index>=self.b:return [(o,1,None)for o in self.ordinary[index]]
        for o in self.ordinary[index]:
            if o.kind=='empty':
                if offset<=1:valid.append((o,0,offset==1))
            elif o.kind=='cap':
                if offset==o.charge:valid.append((o,1,True))
            else:
                y=(o.charge-offset)/o.alpha
                if y>0 and (not o.capped or y<=1):valid.append((o,y,o.capped and y==1))
        return valid

    def tables(self):
        """Yield feasible, disjoint DP tables. The sum of their final counts is K+1."""
        stats=self.stats=Counter()
        r=self.rank;zero=self.zero;parts=len(self.parts)
        # Reuse solved local intervals across aggregate guesses in this pass.
        @lru_cache(maxsize=16384)
        def local(i,h):return self.decode(i,h,None)
        for piv in self.pivotsets():
            stats['pivots']+=1
            targets={zero}
            for i in range(parts):
                opts=[piv[i]] if i in piv else self.ordinary[i]
                possible={o.base for o in opts}
                targets={add(a,b) for a in targets for b in possible}
                stats['max_targets']=max(stats['max_targets'],len(targets))
            stats['aggregate_guesses']+=len(targets)
            for active,rows,rhs,flags in self.charts(piv):
                stats['charts']+=1
                for target in sorted(targets):
                    stats['systems']+=1
                    if piv:
                        z=solve(rows,[w-dot(self.U[i],target)for i,w in zip(active,rhs)])
                        assert z is not None
                        if any(v<=0 or (o.capped and v>=1)for v,o in zip(z,piv.values())):continue
                        yy=dict(zip(piv,z))
                        D=tuple(t+sum(v*o.vector[j] for v,o in zip(z,piv.values()))for j,t in enumerate(target))
                    else:D=target;yy={}
                    effect=multiply(self.U,D)
                    if any(effect[i]!=o.charge for i,o in piv.items()):continue
                    cand=[]
                    for i in range(parts):
                        if i in piv:l=[(piv[i],yy[i])]
                        else:l=[(o,v) for o,v,tight in local(i,effect[i]if i<self.b else 0)
                                if i not in flags or tight==flags[i]]
                        if not l:break
                        cand.append(l)
                    if len(cand)!=parts:continue
                    dp=[{zero:1}];stats['dp_calls']+=1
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

    def count(self):
        n=sum(dp[-1][target] for target,dp,opts in self.tables())-1
        assert n>=1
        return n

    def lattice_certificate(self):
        """A sufficient global nondegeneracy test for disjoint rank <= 1.
        No assertion of degeneracy is made if this test is inconclusive.
        """
        if self.rank>1 or getattr(self,'overlap',0):return False
        def contains(x,basis):
            xs=list(map(F,basis));x=F(x)
            a=math.lcm(x.denominator,*(y.denominator for y in xs))
            c=math.gcd(*(int(y*a)for y in xs))
            return not x if not c else int(x*a)%c==0
        steps=[g[0]for g in self.gamma if any(g)]
        G=math.gcd(*steps) if steps and all(isinstance(v,int)for v in steps) else None
        if G:steps=[G]
        seen=[]
        for i in range(self.b):
            z=F(self.U[i][0]) if self.rank else F(0)
            # Only positions with an incoming cap can be binary non-free masses.
            vals=set(self.alpha[j] for j in self.parts[i][1:] if self.alpha[j])
            if contains(1,[*vals,*(z*v for v in steps)]):return False
            if z:
                curr=[v/z for v in vals]
                for off,old in seen:
                    if contains(1/z-off,curr+old):return False
                seen.append((1/z,curr))
        return True

    def select(self,indices):
        """Select zero-based extreme pairs directly from the DP, omitting the origin."""
        todo=sorted(set(indices));ans={};start=0
        if todo and todo[0]<0:raise IndexError('negative pair index')
        for target,dp,opts in self.tables():
            remove=int(not any(target) and all(t and t[0][0].at==len(p) for t,p in zip(opts,self.parts)))
            stop=start+dp[-1][target]-remove
            while todo and todo[0]<stop:
                k=todo.pop(0);pos=k-start+remove
                x=[F(0)]*(2*self.d);state=target
                for i in reversed(range(len(opts))):
                    for o,v in opts[i]:
                        prev=sub(state,o.base);size=dp[i].get(prev,0)
                        if pos>=size:pos-=size;continue
                        p=self.parts[i];state=prev
                        if o.at!=len(p):
                            j=p[o.at];x[j]=self.unit[j]*v
                            for j in p[o.at+1:]:x[j]=self.unit[j]
                        break
                    else:raise ArithmeticError('broken aggregate index')
                assert pos==0 and not any(state)
                ans[k]=norm(x[:self.d]),norm(x[self.d:])
            start=stop
        return start,ans

    def pairs(self):
        def generate(i,target,dp,opts,l):
            if not i:
                d=self.d;x=[F(0)]*(2*d)
                for p,(o,v) in zip(self.parts,reversed(l)):
                    if o.at==len(p):continue
                    j=p[o.at];x[j]=self.unit[j]*v
                    for j in p[o.at+1:]:x[j]=self.unit[j]
                if any(x):
                    assert any(x[:d])and any(x[d:])
                    yield norm(x[:d]),norm(x[d:])
                return
            for o,v in opts[i-1]:
                new=sub(target,o.base)
                if new in dp[i-1]:
                    l.append((o,v));yield from generate(i-1,new,dp,opts,l);l.pop()
        for target,dp,opts in self.tables():
            yield from generate(len(opts),target,dp,opts,[])

def full_count(A,B,baseP=None,baseQ=None):
    return Aggregates(*pair(A,B,baseP,baseQ))
def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    parser.add_argument('--count',action='store_true',help='count only; output cost differs from full enumeration')
    parser.add_argument('--max-rank',type=int,default=None)
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    z=full_count(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None)
    if args.max_rank is not None and z.rank>args.max_rank:raise ValueError('supplied rank limit exceeded')
    print(f'a={z.a} b={z.b} rank={z.rank} W={z.height} patterns={z.space}',file=sys.stderr)
    if args.count:n=z.count()
    else:
        n=0
        for x,y in z.pairs():
            u,v=verify_solution(A,B,x,y)
            print(2,*y,u);print(1,*x,v);n+=1
    print('*Number of equilibria found:',n)
    print(dict(z.stats),file=sys.stderr)
if __name__=='__main__':main()
