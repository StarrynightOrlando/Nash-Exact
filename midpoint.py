"""Exact polynomial test of degeneracy and cycle enumeration for the midpoint alphabet.
Input grammar: positive integers as in common.py. Each player's set is binary
or contained in a three-term arithmetic progression. Digraphs use local indices.
"""
from common import *

def levels(M):
    distinct=sorted({x for row in M for x in row})
    if len(distinct)>3 or (len(distinct)==3 and 2*distinct[1]!=distinct[0]+distinct[2]):
        raise ValueError('not a subset of a three-term arithmetic progression')
    lookup={x:v for v,x in enumerate(distinct)}
    return [[lookup[x]for x in r]for r in M]

def classify(M):
    X=levels(M);a=len(M);n=len(M[0])
    W=[]
    for j in range(n):
        best=max(X[i][j]for i in range(a))
        L=[i for i in range(a)if X[i][j]==best]
        if len(L)>1:return None,([j],L)
        W.append(L[0])
    # Find a shortest cycle in any violating domain by breadth-first search.
    # This constructive variant also returns a uniform witness. Acyclicity alone suffices.
    from collections import deque
    for i in range(a):
        pool=[j for j in range(n)if W[j]!=i and X[i][j]==1]
        children={j:[k for k in pool if X[W[j]][k]==0]for j in pool}
        cert=None
        for start in pool:
            q=deque([start]);paths={start:[start]}
            while q:
                j=q.popleft()
                if cert is not None and len(paths[j])>=len(cert):continue
                for k in children[j]:
                    if k==start:
                        cert=paths[j];break
                    if k not in paths:paths[k]=paths[j]+[k];q.append(k)
        if cert:
            z=[sum(M[h][j]for j in cert) for h in range(a)]
            replies=[i for i,v in enumerate(z)if v==max(z)]
            assert len(replies)>len(cert)
            return None,(cert,replies)
    return W,None

def cycles(A,B):
    R,x=classify(A);C,y=classify(transpose(B))
    if x or y:raise ValueError(('degenerate',x,y))
    m=len(A);n=len(A[0])
    # Arcs point from a pure opponent action to its unique pure winner.
    perm=[m+j for j in C]+list(R)
    used=set();out=[]
    for j in range(m+n):
        if j in used:continue
        pos={};path=[]
        while j not in used:
            used.add(j);path.append(j);pos[j]=len(path)-1;j=perm[j]
        if j in pos:out.append(path[pos[j]:])
    return out

def equilibrium_for(A,B,S):
    m=len(A);n=len(A[0])
    I=sorted(j for j in S if j<m);J=sorted(j-m for j in S if j>=m)
    assert len(I)==len(J)>0
    def equalize(M,H,K):
        from blocks import integer_solve
        mat=[[M[i][j]for j in K]for i in H]
        solver=integer_solve if all(isinstance(z,int) for r in mat for z in r) else solve
        v=solver(mat,[1]*len(H))
        assert v is not None and min(v)>0
        z=[F(0)]*len(M[0])
        for j,t in zip(K,v):z[j]=t
        return norm(z)
    x=equalize(transpose(B),J,I);y=equalize(A,I,J)
    verify_solution(A,B,x,y)
    return x,y

def enumerate_cycles(A,B):
    cc=cycles(A,B)
    for k in range(1,len(cc)+1):
        for chosen in it.combinations(cc,k):
            yield equilibrium_for(A,B,[j for a in chosen for j in a])

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    args=parser.parse_args()
    A,B=game_read(args.game)
    if min(min(r)for r in A+B)<1:raise ValueError('positive entries required')
    count=0
    for x,y in enumerate_cycles(A,B):
        u,v=verify_solution(A,B,x,y);print(2,*y,u);print(1,*x,v);count+=1
    print('*Number of equilibria found:',count)
