"""Exact extreme pairs by closed supports and small residual faces.
No vertex deletion, index of the 2^(m+n) label universe, or floating point.
All row labels precede all column labels. Side objects store local indices.
Matrices are positive. Fraction calculations permit rational coefficients.
"""
from common import *
from dataclasses import dataclass
def positive_vector(M):
    """Find nonnegative y with transpose(M)y >= 1 in small dimension, or return None.
    There is a vertex if feasible, since nonnegativity eliminates all lines."""
    e=len(M)
    if not e:return None
    h=len(M[0])
    rows=transpose(M)+[[int(i==j)for j in range(e)]for i in range(e)]
    rhs=[1]*h+[0]*e
    for ids in it.combinations(range(h+e),e):
        x=solve([rows[i] for i in ids],[rhs[i]for i in ids])
        if x is not None and all(dot(row,x)>=b for row,b in zip(rows,rhs)):return x
    return None

@dataclass
class Side:
    M:list
    c:list
    def __post_init__(self):
        d=len(self.c)
        assert d and len(self.M)==d and all(len(r)==d and min(r)>0 for r in self.M) and min(self.c)>0
        self.d=d; self.arc=[None]*d; self.w=[None]*d
        self.pred=[None]*d; self.err={};self.inv={}
        for i,row in enumerate(self.M):
            diff=[x-y for x,y in zip(row,self.c)]
            nz=[j for j,z in enumerate(diff)if z]
            if len(nz)==1 and diff[nz[0]]>0 and self.pred[nz[0]] is None:
                j=nz[0];self.arc[i]=j;self.w[i]=diff[j];self.inv[i]=F(1,diff[j]);self.pred[j]=i
            else:self.err[i]=diff
        self.reg=[i for i in range(d) if self.arc[i] is not None]
        self.cert=self.certify()
    def certify(self):
        if not self.reg:return []  # no obligations on this side
        d=self.d
        if min(mean_test(self.M,self.c))>0:return [F(1)]*d
        missing=[j for j,i in enumerate(self.pred) if i is None]
        from duality import alternative
        cert,coeff,_=alternative([[r[j]for j in missing] for r in self.err.values()])
        if not cert:raise ValueError('baseline has no simultaneous strict mixture certificate')
        weights=[F(0)]*d
        for i,y in zip(self.err,coeff):weights[i]=y
        for i in self.reg:
            j=self.arc[i];loss=sum(weights[h]*r[j]for h,r in self.err.items())
            weights[i]=max(F(1),F(1-loss,self.w[i]))
        assert min(weights)>=0 and min(dot(col,weights)-c*sum(weights)for col,c in zip(zip(*self.M),self.c))>0
        return weights
    def face(self,own,other):
        """Vertices with exact own support, imposing the opponent's payoff ties.
        x=sum(u_i e_i)+g*p, with g=(1-c_F.u)/(1+c.p). Written in slack coordinates."""
        pinned=[];targets=0
        for i in self.reg:
            if other>>i&1:
                j=self.arc[i]
                if not own>>j&1:return []
                targets|=1<<j;pinned.append((j,self.inv[i]))
        free=list(bits(own&~targets));k=len(free)
        cc=[self.c[j] for j in free]
        h=1+sum(self.c[j]*z for j,z in pinned)
        needs=[];rest=[]
        # Row pairs encode a·u <= b after multiplying by h.
        for i,r in self.err.items():
            b=1-sum(r[j]*z for j,z in pinned)
            a=tuple(b*x+h*r[j] for x,j in zip(cc,free))
            (needs if other>>i&1 else rest).append((a,b))
        for l,j in enumerate(free):
            i=self.pred[j]
            if i is not None:
                a=cc.copy();a[l]+=h*self.w[i];rest.append((tuple(a),1))
        if any(not own>>self.arc[i]&1 for i in self.reg):rest.append((tuple(cc),1))
        if any(all(x==0 for x in a)and b!=0 for a,b in needs):return []
        if any(all(x>=0 for x in a)and b<0 for a,b in rest):return []
        # At a required vertex all free coordinates and the pinned coordinates
        # are positive. No nonnegativity row inside the support can be needed.
        out=set()
        L=list(dict.fromkeys(needs+rest))
        for basis in it.combinations(L,k):
            u=solve([a for a,_ in basis],[b for _,b in basis])
            if u is None or any(v<=0 for v in u):continue
            if any(dot(a,u)!=b for a,b in needs)or any(dot(a,u)>b for a,b in rest):continue
            g=F(1-dot(cc,u),h)
            if pinned and g<=0:continue
            x=[F(0)]*self.d
            for j,t in zip(free,u):x[j]=t
            for j,t in pinned:x[j]=t*g
            out.add(norm(x))
        return sorted(out)

def bits(z):
    while z:
        a=z&-z; yield a.bit_length()-1;z^=a
def components(P,Q):
    d=P.d
    successor=[None if j is None else d+j for j in Q.arc]+P.arc
    roots=set(range(2*d))-{i for i in successor if i is not None}
    seen=set()
    for i in sorted(roots)+list(range(2*d)):
        if i in seen:continue
        path=[];j=i
        while j is not None and j not in seen:
            path.append(j);seen.add(j);j=successor[j]
        assert j in (None,i)
        yield path,j==i
    assert len(seen)==2*d

def supports(P,Q):
    choices=[]
    for path,closed in components(P,Q):
        m=[0]
        if closed:m.append(sum(1<<j for j in path))
        else:
            for j in reversed(path):m.append(m[-1]|1<<j)
        choices.append(m)
    for c in it.product(*choices):
        m=sum(c);own=m&((1<<P.d)-1);other=m>>P.d
        yield own,other

def equilibria(P,Q,stats=None):
    if stats is None:stats=Counter()
    for R,C in supports(P,Q):
        stats['patterns']+=1
        if not R or not C:continue
        stats['both']+=1
        X=P.face(R,C)
        if not X:continue
        stats['P_face']+=1
        Y=Q.face(C,R)
        if not Y:continue
        stats['survivors']+=1
        for x in X:
            for y in Y:
                stats['pairs']+=1
                yield x,y

def detect(M):
    """Minimize the number of unclassified rows among certified common baselines.
    If no candidate has a certificate, the fallback deletes all arcs on that side."""
    d=len(M)
    threshold=1+max(max(r)for r in M)
    # Any better template would have two common regular rows with this one.
    # Their coordinatewise minimum determines the baseline uniquely.
    common=[Counter(col).most_common(1)[0][0]for col in zip(*M)]
    if min(mean_test(M,common))>0:
        side=Side(M,common)
        if 2*len(side.reg)>=d+2:return side
    candidates={tuple(min(x,y) for x,y in zip(a,b))for a,b in it.combinations(M,2)}
    # Single regular candidates. Failure of sufficient certificates just weakens the search.
    for row in M:
        for i in range(d):
            c=list(row);c[i]=F(c[i],2);candidates.add(tuple(c))
    def score(c):
        targets=set()
        for row in M:
            zz=[j for j,v in enumerate(row)if v!=c[j]]
            if len(zz)==1 and row[zz[0]]>c[zz[0]]:targets.add(zz[0])
        return len(targets)
    for c in sorted(candidates,key=lambda c:(-score(c),c)):
        if score(c)==0:break
        try:return Side(M,list(c))
        except ValueError:pass
    return Side(M,[threshold]*d)
def pair(A,B,baseP=None,baseQ=None):
    if len(A)!=len(A[0]) or len(A)!=len(B):raise ValueError('requires a square game')
    return (Side(transpose(B),baseP)if baseP is not None else detect(transpose(B)),
            Side(A,baseQ)if baseQ is not None else detect(A))

def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--baseP',type=int)
    parser.add_argument('--baseQ',type=int)
    parser.add_argument('--limit',type=int,default=None,help='optional maximum number of support patterns')
    args=parser.parse_args()
    A,B=game_read(args.game);d=len(A)
    P,Q=pair(A,B,[args.baseP]*d if args.baseP else None,[args.baseQ]*d if args.baseQ else None)
    cc=list(components(P,Q));a=sum(c for _,c in cc);b=len(cc)-a
    work=math.prod(2 if cyc else len(g)+1 for g,cyc in cc)
    print(f'a={a} b={b} support_patterns={work}',file=sys.stderr)
    if args.limit is not None and work>args.limit:raise ValueError('support limit')
    c=Counter()
    for x,y in equilibria(P,Q,c):
        u,v=verify_solution(A,B,x,y)
        print(2,*y,u);print(1,*x,v)
    print('*Number of equilibria found:',c['pairs'])
    print(dict(c),file=sys.stderr)
if __name__=='__main__':main()
