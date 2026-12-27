"""Exact enumeration with one replaced payoff vector and arbitrary intact cycles.

stream() uses only signed suffix minima and a polynomial-space depth-first walk.
count(), select() and the geometric statistics use sparse sums on two halves.
Indexing uses the same order as the polynomial-space generator.
"""
from common import *
from functools import cached_property
from shared import unit_system
from paths import pair
from bisect import bisect_left,bisect_right

class OneException:
    def __init__(self,P,Q):
        if not P.reg or not Q.reg or len(P.err)+len(Q.err)!=1:raise ValueError('one exception with ordinary rows on each side required')
        paths,self.cycles,self.unit,bounded,owner,E=unit_system(P,Q)
        self.d=P.d;self.a=len(self.cycles);self.b=1
        self.path,=paths;Z,=E
        self.H=self.path[0::2];self.R=self.path[1::2];self.q=len(self.H)
        assert len(self.R)==self.q and all(Z[j]==0 for j in self.R)
        self.alpha=[Z[i]for i in self.H]
        if self.alpha[0]<=0:raise ValueError('this implementation uses the positive full chart')
        self.tail=[F(0)]*(self.q+1)
        for k in reversed(range(self.q)):self.tail[k]=self.tail[k+1]+self.alpha[k]
        self.w=[sum(Z[j]for j in g)for g in self.cycles]
        self.knots=sorted(set(1-v for v in self.tail[1:]))
        self.cap=self.knots[-1]
        self.mins=[F(0)]*(self.a+1)
        for j in reversed(range(self.a)):self.mins[j]=self.mins[j+1]+min(0,self.w[j])
        self.mid=self.a//2
    def patterns(self,s,artificial):
        # (i,j,t) = H-suffix, R-suffix and first H mass, using 0-based indexing.
        q=self.q;keys=[]
        if s<=1 and not artificial:keys.append((q,q,F(0)))
        if s==1:keys.append((q,q-1,F(0)))
        for i in reversed(range(q)):
            value=1-s-self.tail[i+1];c=self.alpha[i]
            if not c:
                if value:continue
                t=F(1)
            else:t=value/c
            if t<=0 or (i>0 and t>1):continue
            keys.append((i,i,t))
            if i>0 and t==1:keys.append((i,i-1,t))
        return keys
    def shape(self,s,artificial):
        words=self.patterns(s,artificial);ids=defaultdict(list)
        for k,(i,j,t)in enumerate(words):ids[0,i].append(k);ids[1,j].append(k)
        assert all(len(L)<=2 for L in ids.values())
        seg=[u for u in ids.values()if len(u)==2]
        shown=set(it.chain.from_iterable(seg))
        alone=[[k]for k in range(len(words))if k not in shown]
        return words,seg,alone
    def construct(self,chosen,word):
        i,j,t=word;z=[F(0)]*(2*self.d)
        for h in chosen:
            for v in self.cycles[h]:z[v]=self.unit[v]
        for v in self.R[j:]:z[v]=self.unit[v]
        for k in range(i,self.q):
            v=self.H[k];z[v]=self.unit[v]*(t if k==i else 1)
        return norm(z[:self.d]),norm(z[self.d:])
    def stream(self):
        # Only subtrees with at least one subset reaching the cap are entered.
        todo=[(0,F(0),())]
        while todo:
            i,s,selected=todo.pop()
            if s+self.mins[i]>self.cap:continue
            if i==self.a:
                for w in self.patterns(s,not selected):yield self.construct(selected,w)
            else:
                todo.append((i+1,s+self.w[i],selected+(i,)))
                todo.append((i+1,s,selected))
    def pairs(self):return self.stream()
    @cached_property
    def sig(self):
        # For each open interval and each exact knot, save K, number of
        # maximal products, number of segments, and isolated points.
        x=self.knots;rep=[x[0]-1]
        for j,v in enumerate(x):
            rep.extend([v,(v+x[j+1])/2 if j+1<len(x) else v+1])
        out=[]
        for r in rep:
            P,S,L=self.shape(r,False)
            out.append((len(P),len(S)+len(L),len(S),len(L)))
        return out
    @cached_property
    def halves(self):
        # tables i<mid hold subset sums for i,...,mid-1; the others go to a-1.
        tables={};rev={}
        for start,end in ((0,self.mid),(self.mid,self.a)):
            c={F(0):1}
            for h in range(end,start-1,-1):
                if h<end:
                    z=c.copy()
                    for v,k in c.items():z[v+self.w[h]]=z.get(v+self.w[h],0)+k
                    c=z
                if h>=self.mid:
                    v=sorted(c);counts=list(it.accumulate((c[x]for x in v),initial=0));rev[h]=(v,counts)
                else:tables[h]=c
        return tables,rev
    def statistics(self,i=0,s=F(0),empty=True):
        left,right=self.halves
        V=left[i] if i<self.mid else {F(0):1}
        W,C=right[max(i,self.mid)];h=self.sig;K=[0,0,0,0]
        for z,count in V.items():
            pos=0
            for j,b in enumerate(self.knots):
                key=b-s-z
                l=bisect_left(W,key,pos);r=bisect_right(W,key,l)
                lo=(C[l]-C[pos])*count;at=(C[r]-C[l])*count
                for a in range(4):K[a]+=lo*h[2*j][a]+at*h[2*j+1][a]
                pos=r
            for a in range(4):K[a]+=(C[-1]-C[pos])*count*h[-1][a]
        if empty:
            assert s==0
            for j in (0,1,3):K[j]-=1
        assert min(K)>=0
        return tuple(K)
    @cached_property
    def overall(self):return self.statistics()
    def count(self):return self.overall[0]
    def product_count(self):return self.overall[1]
    def summary(self):
        k,m,e,i=self.overall
        return dict(extreme_count=k,product_count=m,isolated=i,support_count=k,dimension=int(bool(e)),
                    face_vector=[k,e]if e else [k],face_count=k+e,components=k-e,nontrivial_components=k-e-i,euler=k-e)
    def at(self,index,product=False):
        if not 0<=index<self.overall[int(product)]:raise IndexError(index)
        sel=[];s=F(0)
        for i,w in enumerate(self.w):
            w0=self.statistics(i+1,s,not sel)[int(product)]
            if index>=w0:sel.append(i);s+=w;index-=w0
        P,S,L=self.shape(s,not sel)
        if not product:return self.construct(sel,P[index])
        cells=[self.construct(sel,P[j])for j in (S+L)[index]]
        return tuple(sorted({p for p,q in cells})),tuple(sorted({q for p,q in cells}))
    def select(self,indices):return self.count(),{i:self.at(i)for i in indices if 0<=i<self.count()}
    def product_at(self,index):return self.at(index,True)
def make_one(values,target):
    # positive weights, unbounded integer precision; a matched singleton per item
    n=len(values);d=n+1;w=2*target+1
    A=[[w+int(i==j)*w for j in range(d)]for i in range(d)]
    B=[[1+int(i==j)for j in range(d)]for i in range(d)]
    for j,z in enumerate(values):A[-1][j]+=2*z
    return A,B
def make_two(values,target,split=False):
    v=[*values,-target];n=len(v);d=n+1+(not split);s=2*max(abs(i)for i in v)+1
    A=[[s+int(i==j)for j in range(d)]for i in range(d)];B=[r.copy()for r in A]
    if not split:
        B[-1][-1]-=1;B[-2][-2]-=1;B[-2][-1]+=1;B[-1][-2]+=1
    for j,z in enumerate(v):
        A[n][j]+=2*z
        if split:B[j][n]-=2*z
        else:A[n+1][j]-=2*z
    return A,B
def main():
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('game')
    parser.add_argument('--index',type=int);parser.add_argument('--stream',action='store_true')
    a=parser.parse_args();A,B=game_read(a.game);z=OneException(*pair(A,B))
    if a.stream:
        for i,(x,y)in enumerate(z.stream()):print(json.dumps(dict(x=x,y=y),default=str))
    elif a.index is None:print(json.dumps(z.summary()))
    else:
        x,y=z.at(a.index);print(json.dumps(dict(x=x,y=y),default=str))
if __name__=='__main__':main()
