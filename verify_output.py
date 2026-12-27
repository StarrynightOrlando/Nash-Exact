"""Independent exact tests for rational output of solve.py.
Verify a JSON/JSONL response against the original matrix. A local rank test
proves extremality of each expanded pair. Completeness needs --compare or a
separate mathematical certificate. No floating tolerances.
"""
from solve import read_rational,Engine,METHODS
from common import *
import argparse,gzip
from duality import check
from rectangles import products

def full_rank(M,n):
    if n==0 or len(M)<n:return False
    # A full set of pivots modulo a prime certifies a nonzero integer minor.
    # A modular deficiency is inconclusive, so continue over the rationals.
    p=1000003
    assert all(p%q for q in range(2,math.isqrt(p)+1))
    if n>=10:
        # Add a common column and row. The Schur complement of the bottom
        # right 1 in [M - 1*c, 1 ; -c, 1] is exactly M, over every field.
        # This lets highly repeated columns use sparse modular elimination.
        c=[Counter(x).most_common(1)[0][0]for x in zip(*M)]
        if sum(x==v for row in M for x,v in zip(row,c))>len(M)*n//2:
            piv={}
            for row in it.chain(M,[[0]*n]):
                u={i:(z-w)%p for i,(z,w)in enumerate(zip(row,c))if (z-w)%p}
                u[n]=1
                while u:
                    j=min(u);v=u[j]
                    if j not in piv:
                        w=pow(v,-1,p)
                        piv[j]={k:t*w%p for k,t in u.items()}
                        break
                    for k,t in piv[j].items():
                        a=(u.get(k,0)-v*t)%p
                        if a:u[k]=a
                        else:u.pop(k,None)
            if len(piv)==n+1:return True
    for mod in (p,0):
        piv={}
        for row in M:
            v=[a%mod for a in row]if mod else list(map(F,row))
            for j,a in enumerate(v):
                if not a:continue
                if j not in piv:
                    if mod:
                        inv=pow(a,-1,p)
                        piv[j]=[z*inv%p for z in v]
                    else:piv[j]=[z/a for z in v]
                    break
                r=piv[j]
                if mod:
                    for k in range(j,n):v[k]=(v[k]-a*r[k])%p
                else:
                    for k in range(j,n):v[k]-=a*r[k]
            if len(piv)==n:return True
    return False

def verify_side(M,other,own,orig,affine):
    if len(other)!=len(M[0]) or len(own)!=len(M) or min(other)<0 or sum(other)!=1:
        raise ArithmeticError('invalid probability vector')
    d=math.lcm(*(x.denominator for x in other));s=[i for i,x in enumerate(other)if x]
    w=[int(other[i]*d)for i in s]
    reduced=[[r[i]for i in s]for r in M]
    val=[dot(r,w)for r in reduced];v=max(val)
    if any(x and z!=v for x,z in zip(own,val)):raise ArithmeticError('profitable deviation')
    g,off,den=affine
    if F(g*v+d*off,d*den)!=F(orig):raise ArithmeticError('payoff mismatch')
    tight=[r for r,z in zip(reduced,val)if z==v]
    if not full_rank(tight,len(s)):raise ArithmeticError('point is not extreme')
    return len(s),len(tight)

def verify_pair(A,T,inv,row):
    x=tuple(map(F,row['x']));y=tuple(map(F,row['y']))
    verify_side(A,y,x,row['row_payoff'],inv[0]);verify_side(T,x,y,row['column_payoff'],inv[1])
    return x,y
def read_result(p):
    p=Path(p)
    with (gzip.open(p,'rt',encoding='utf-8-sig') if p.suffix=='.gz' else p.open(encoding='utf-8-sig'))as f:
        if '.jsonl'in p.suffixes:return dict(extreme_pairs=[json.loads(line)for line in f if line.strip()])
        return json.load(f)
def validate(game,result,compare=None):
    A,B,inv=read_rational(game);T=transpose(B);r=read_result(result)
    if 'verified'in r and 'rows'in r:
        check(A,r['rows']);check(T,r['columns'])
        return dict(complete_universal_arc_certificates=True)
    records=r.get('extreme_pairs',[])
    if 'example'in r:records=[r['example']]
    if 'dimensions'in r and r['dimensions']!=[len(A),len(T)]:raise ValueError('bad dimensions')
    if 'returned'in r and r['returned']!=len(records):raise ValueError('partial length')
    E=set()
    for i,item in enumerate(records):
        x,y=verify_pair(A,T,inv,item)
        if (x,y) in E:raise ValueError('duplicate')
        E.add((x,y))
        if 'index'in item and item['index']!=r.get('start',0)+i:raise ValueError('index sequence')
    whole='extreme_pairs'in r and 'returned' not in r
    if whole and 'extreme_count'in r and len(E)!=r['extreme_count']:raise ValueError('pair count')
    report=dict(probabilities_payoffs_and_extremality_verified=len(E),full_set_compared=False)
    if 'maximal_products'in r:
        def unpack(V):return tuple(sorted(tuple(map(F,x))for x in V))
        S=[(unpack(v['X']),unpack(v['Y']))for v in r['maximal_products']]
        if set(S)!=set(products(E))or len(S)!=len(set(S))or len(S)!=r['product_count']:
            raise ValueError('products disagree with the output graph')
        report['maximal_products_verified_in_listed_graph']=len(S)
    if compare:
        e=Engine(A,B,compare)
        if 'subset'in r or not whole:
            if 'extreme_count'in r and e.count()!=r['extreme_count']:raise ValueError('count mismatch')
            if 'product_count'in r and e.subset_counts()[1]!=r['product_count']:raise ValueError('subset count mismatch')
            report['count_recomputed_with']=e.name
        else:
            V=list(e.pairs())
            if set(V)!=E or len(V)!=len(E):raise ValueError('comparison failed')
            report.update(full_set_compared=True,comparison=e.name,sha256=digest(E))
    if not E and not compare:raise ValueError('no expanded pairs to verify, specify --compare to recompute counts')
    return report

if __name__=='__main__':
    if not __debug__:raise SystemExit('run without optimization')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game');parser.add_argument('result')
    parser.add_argument('--compare',choices=METHODS)
    a=parser.parse_args()
    print(json.dumps(validate(a.game,a.result,a.compare),indent=2))
