"""Exact balanced two-block recognition for the signed decomposition.
Boolean membership dependencies are represented as bitsets of prerequisites.
For every anchor choice the admissible sizes are obtained by unit intervals
or subset sums of mutually unconstrained components.
"""
from blocks import Plan

def bits(x):
    while x:
        k=x&-x;yield k.bit_length()-1;x-=k

def graph(A,B,r0,r1,c0,c1):
    m=len(A);n=len(A[0]);L=m+n
    # Alternative constant when one's label lies in group 0, respectively 1.
    a0=A[r1];a1=A[r0];b0=[v[c1]for v in B];b1=[v[c0]for v in B]
    bias=sum(1<<j for j,(u,v)in enumerate(zip(b0+list(a0),b1+list(a1)))if u!=v)
    pre=[1<<i for i in range(L)]
    for i in range(m):
        for j in range(n):
            x=A[i][j];y=B[i][j]
            if x!=a1[j] or y!=b0[i]:pre[i]|=1<<(m+j)   # forbid i=0, j=1
            if x!=a0[j] or y!=b1[i]:pre[m+j]|=1<<i     # forbid i=1, j=0
    z=(1<<r0)|(1<<(m+c0));o=(1<<r1)|(1<<(m+c1))
    for k in range(L):
        b=1<<k;u=pre[k]
        for j in range(L):
            if pre[j]&b:pre[j]|=u
        if (pre[r0]|pre[m+c0])&o:return None
    post=[0]*L
    for i,v in enumerate(pre):
        for j in bits(v):post[j]|=1<<i
    z=pre[r0]|pre[m+c0];o=post[r1]|post[m+c1]
    if z&o:return None
    # Every non-singleton component contains both players because primitive
    # implications, before transitive closure, go between the two action sets.
    S={pre[i]&post[i]:i for i in range(L)if not ((z|o)>>i&1)}
    order=sorted(S.items(),key=lambda x:pre[x[1]].bit_count())
    return pre,post,z,o,bias,order,(a0,a1,b0,b1)

def possible(D):
    pre,post,z,o,bias,order,_=D
    # Return one witness bitmask per attainable size, including fixed labels.
    allowed={}
    for fix_bias in (True,False):
        fixed=[v for u,v in order if (bool(u&bias)if fix_bias else u.bit_count()>1)]
        for t in range(len(fixed)+1):
            on=z;off=o
            for v in fixed[:t]:on|=pre[v]
            for v in fixed[t:]:off|=post[v]
            assert not on&off
            rest=[u for u,v in order if not (on|off)&u]
            if fix_bias:
                # The residual vertices have equal alternative baselines.
                # Any pairwise mismatch is therefore bidirectional.
                dp={on.bit_count():on}
                for u in rest:
                    dp.update({k+u.bit_count():mask|u for k,mask in dp.items()})
                allowed.update(dp)
            else:
                allowed[on.bit_count()]=on
                for u in rest:
                    assert u.bit_count()==1
                    on|=u;allowed[on.bit_count()]=on
    return allowed

def make_plan(A,B,D,S):
    a0,a1,b0,b1=D[-1];m=len(A);n=len(B[0])
    R=[[],[]];C=[[],[]];ca=[];cb=[]
    for j in range(n):
        k=0 if S>>(m+j)&1 else 1
        C[k].append(j);ca.append((a0,a1)[k][j])
    for i in range(m):
        k=0 if S>>i&1 else 1
        R[k].append(i);cb.append((b0,b1)[k][i])
    out=Plan(tuple(ca),tuple(cb),tuple((tuple(r),tuple(c)) for r,c in zip(R,C)))
    out.check(A,B);return out

def two_parts(A,B):
    m=len(A);n=len(A[0]);L=m+n
    # Fix row 0 in the zero class. Both colors must contain both players.
    for r1 in range(1,m):
        for c0 in range(n):
            for c1 in range(n):
                if c0==c1:continue
                D=graph(A,B,0,r1,c0,c1)
                if D is None:continue
                allowed=possible(D)
                s=min(allowed,key=lambda x:abs(L-2*x))
                yield make_plan(A,B,D,allowed[s])
