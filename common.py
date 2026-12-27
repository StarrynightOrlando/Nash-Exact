"""Shared exact arithmetic and input/output utilities for Nash-Exact."""
import itertools as it, math, sys, os, re, hashlib, subprocess, json
from fractions import Fraction as F
from pathlib import Path
from collections import Counter, defaultdict
HERE=Path(__file__).resolve().parent
def game_read(p):
    m,n,*x=map(int,Path(p).read_text().split())
    assert len(x)==2*m*n
    return tuple([x[j*n:(j+1)*n]for j in range(k*m,(k+1)*m)]for k in range(2))
def game_write(p,A,B):
    Path(p).write_text(f'{len(A)} {len(A[0])}\n'+''.join(' '.join(map(str,row))+'\n' for M in [A,B] for row in M),newline='\n')
def norm(v):
    s=sum(v);assert s>0;return tuple(F(x,s)for x in v)
def transpose(M):return list(map(list,zip(*M)))
def dot(a,b):return sum(i*j for i,j in zip(a,b))
def verify_solution(A,B,x,y):
    assert len(x)==len(A) and len(y)==len(A[0]) and min(x+y)>=0 and sum(x)==sum(y)==1
    ax=[dot(row,y) for row in A]; by=[dot(col,x) for col in zip(*B)]
    u=max(ax);v=max(by)
    assert dot(x,ax)==u and dot(y,by)==v
    return u,v
def digest(ans):
    return hashlib.sha256('\n'.join(' '.join(map(str,x+y))for x,y in sorted(ans)).encode('ascii')).hexdigest()
def parse(text,A,B):
    # lrsNash can print several strategies of player 2 for one of player 1.
    ans=set();pending=[];k=None
    for line in text.splitlines():
        p=line.split()
        if not p:continue
        if p[0]=='2':pending.append((tuple(map(F,p[1:-1])),F(p[-1])))
        if p[0]=='1':
            x=tuple(map(F,p[1:-1]));v=F(p[-1]);assert pending
            for y,u in pending:
                assert (x,y) not in ans and verify_solution(A,B,x,y)==(u,v)
                ans.add((x,y))
            pending=[]
        if line.startswith('*Number of equilibria found:'):
            assert k is None;k=int(p[-1])
    assert not pending and k==len(ans) and k>0 and not re.search('error|overflow|warning',text,re.I)
    return ans
def mean_test(M,c):
    return [sum(col)-len(M)*b for col,b in zip(zip(*M),c)]
def solve(M,rhs):
    """Gauss-Jordan on a small exact square system. Return None if singular."""
    n=len(rhs); assert len(M)==n and all(len(r)==n for r in M)
    A=[[F(v) for v in r]+[F(z)]for r,z in zip(M,rhs)]
    for i in range(n):
        k=next((k for k in range(i,n)if A[k][i]),None)
        if k is None:return
        A[i],A[k]=A[k],A[i]
        p=A[i][i];A[i]=[x/p for x in A[i]]
        for j in range(n):
            if j!=i and A[j][i]:
                p=A[j][i];A[j]=[x-p*y for x,y in zip(A[j],A[i])]
    return [r[-1] for r in A]
