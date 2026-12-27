"""Exact strict-mixture certificates and separating distributions.
The zero-sum subproblem uses a positive packing LP, a fraction-free dictionary
and Bland pivot selection. The solver checks each returned witness directly.
"""
from common import *

def normalized(z):
    a=math.gcd(*z)
    assert a>0
    return tuple(int(u//a)for u in z)

def alternative(C):
    """Either nonnegative p with p^T C > 0 everywhere, or q>=0, Cq<=0.
    Return positive-certificate flag, a nonzero integer vector and pivot count.
    The input is a nonempty rectangular rational matrix.
    """
    m=len(C);n=len(C[0])
    if not m or not n or any(len(x)!=n for x in C):raise ValueError('nonempty rectangular matrix required')
    h=math.lcm(*(x.denominator for row in C for x in row))
    X=[[int(h*v)for v in row]for row in C]
    if all(sum(j)>0 for j in zip(*X)):return True,(1,)*m,0
    for j,w in enumerate(zip(*X)):
        if max(w)<=0:return False,tuple(int(i==j) for i in range(n)),0
    for i,w in enumerate(X):
        if min(w)>0:return True,tuple(int(i==j) for j in range(m)),0
    # Maximize the sum of u_i subject to (a-C)^T u <= 1, u >= 0.
    a=max(1,max(map(max,X))+1)
    # basic_i = (D[i][0] + D[i][1:] nonbasic)/den. Last row is the objective.
    D=[[1]+[x-a for x in row]for row in zip(*X)]+[[0]+[1]*m]
    basic=list(range(m,m+n));free=[-1]+list(range(m));den=1;pivots=0
    while True:
        if a*D[-1][0]>den:
            p=[0]*m
            for i,r in enumerate(basic):
                if r<m:p[r]=D[i][0]
            p=normalized(p)
            assert min(p)>=0 and min(dot(col,p)for col in zip(*C))>0
            return True,p,pivots
        entering=min((free[j],j)for j in range(1,m+1)if D[-1][j]>0)if any(t>0 for t in D[-1][1:])else None
        if entering is None:
            q=[0]*n
            for j in range(1,m+1):
                if free[j]>=m:q[free[j]-m]=-D[-1][j]
            q=normalized(q)
            assert min(q)>=0 and max(dot(row,q)for row in C)<=0
            return False,q,pivots
        j=entering[1];t=None
        for i in range(n):
            if D[i][j]>=0:continue
            if t is None:t=i;continue
            diff=D[i][0]*(-D[t][j])-D[t][0]*(-D[i][j])
            if diff<0 or (diff==0 and basic[i]<basic[t]):t=i
        assert t is not None
        row=D[t];pivot=-row[j]
        for i in range(n+1):
            if i==t:continue
            v=D[i];b=v[j]
            for k in range(m+1):
                if k!=j:
                    nn=v[k]*pivot+b*row[k]
                    assert nn%den==0
                    v[k]=nn//den
            v[j]=-b
        row[j]=-den
        den=pivot;basic[t],free[j]=free[j],basic[t];pivots+=1
        assert all(v[0]>=0 for v in D)

def universal_arcs(M):
    """Complete universal best-response graph on one player's actions.
    For a missing edge return a support witness using no such coordinate.
    """
    n=len(M[0]);rows=[]
    for i,row in enumerate(M):
        X=[[u-v for u,v in zip(r,row)]for r in M]
        impossible,p,work=alternative(X)
        data=dict(action=i,impossible=impossible,arcs=[],proofs={},witnesses=[],pivots=work)
        if impossible:data['dominator']=p
        else:
            data['witnesses'].append(p)
            for j in range(n):
                if not all(q[j] for q in data['witnesses']):continue
                if n==1:
                    data['arcs'].append(j);data['proofs'][j]=None;continue
                yes,a,k=alternative([v[:j]+v[j+1:] for v in X])
                data['pivots']+=k
                if yes:
                    data['arcs'].append(j);data['proofs'][j]=a
                else:data['witnesses'].append(a[:j]+(0,)+a[j:])
        rows.append(data)
    return rows

def check(M,report):
    if len(M)!=len(report):raise ValueError('action count')
    n=len(M[0]);k=len(M)
    for i,s in enumerate(report):
        def probability(z,length):return len(z)==length and min(z)>=0 and sum(z)>0
        def dominates(p,j):
            return probability(p,k) and all(t==j or dot(col,p)>sum(p)*col[i]for t,col in enumerate(zip(*M)))
        if s['action']!=i:raise ValueError('action index')
        if s['impossible']:
            if not dominates(s['dominator'],None):raise ValueError('domination witness')
            continue
        if not s['witnesses']:raise ValueError('missing best response witness')
        for q in s['witnesses']:
            if not probability(q,n)or dot(M[i],q)!=max(dot(r,q)for r in M):raise ValueError('witness invalid')
        if [j for j in range(n)if all(v[j]for v in s['witnesses'])]!=s['arcs']:raise ValueError('arc completeness')
        for j in s['arcs']:
            p=s['proofs'].get(j,s['proofs'].get(str(j)))
            if n>1 and not dominates(p,j):raise ValueError('arc proof')
    return True
