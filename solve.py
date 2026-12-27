"""Exact bimatrix games. Input: m n, A and B row-major, integers or rationals.
--count counts only extreme pairs.  --products outputs all maximal Nash subsets.
--inspect reports the automatic route without running the enumeration.
--subset-count counts maximal Nash subsets, without expanding them on signed blocks.
--slice START:STOP and --subset-index use zero-based, method-specific ordering.
"""
from common import *
import argparse,tempfile
from paths import Side,pair,components,equilibria
from aggregate import Aggregates
from scalar import Scalar
from rankone import RankOne
from join import enumerate_pairs
from midpoint import cycles as midpoint_cycles, equilibrium_for
from blocks import Blocks,propose,direct
from rectangles import products
from shared import Shared
from thresholds import OneException
from opposite import Opposite

def binary(name):
    p=name+('.exe' if os.name=='nt' else '')
    return HERE/'bin'/p

def read_rational(path):
    t=Path(path).read_text(encoding='utf-8-sig').split()
    if len(t)<2:raise ValueError('missing dimensions')
    m,n=map(int,t[:2])
    if not (m>=1 and n>=1 and len(t)==2+m*n*2):raise ValueError('input dimensions or payoff count')
    sides=[];inv=[]
    for i in [0,1]:
        v=t[2+i*m*n:2+(i+1)*m*n]
        try:z=list(map(int,v));den=1
        except ValueError:
            f=list(map(F,v));den=math.lcm(*(x.denominator for x in f));z=[int(x*den)for x in f]
        a=min(z)
        if a>0 and max(z)<=2147483647:
            g=1;s=0
        else:
            g=math.gcd(*(x-a for x in z)) or 1;s=a-g
            z=[(x-s)//g for x in z]
        inv.append((g,s,den))
        sides.append([z[j*n:j*n+n] for j in range(m)])
    return sides[0],sides[1],inv
def payoff(T,own,other,trans):
    d=math.lcm(*(x.denominator for x in other));w=[(i,int(z*d))for i,z in enumerate(other)if z]
    assert sum(z for _,z in w)==d
    u=[sum(row[i]*z for i,z in w)for row in T];mx=max(u)
    if any(v and m!=mx for v,m in zip(own,u)):raise ArithmeticError('not a best response')
    g,s,c=trans
    return F(g*mx+s*d,c*d)
def run_compiled(A,B,name):
    exe=binary(name)
    args={'lrs':['-s'],'frontier':['adaptive']}.get(name,[])
    if not exe.exists():raise FileNotFoundError(f'compile {exe.name} first')
    if max(max(r)for r in A+B)>2147483647:raise ValueError('the compiled interface needs positive 31-bit transformed entries')
    with tempfile.TemporaryDirectory()as d:
        game_write(Path(d)/'game',A,B)
        env={k:v for k,v in os.environ.items()if k not in ('STATS','TRACE','PLAN','CHAIN_LIMIT','CHAIN_WEIGHTS')}
        z=subprocess.run([exe,*args,'game'],text=True,cwd=d,capture_output=True,env=env,
                         creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        if z.returncode:raise ValueError(z.stderr[-500:])
        return sorted(parse(z.stdout,A,B))
def perfect(A,B):
    # A pure winner can have only its matched coordinate outside strict
    # domination by the uniform strategy.
    n=len(A)
    if n!=len(A[0]):return None
    arcs=[]
    for rows in [A,transpose(B)]:
        ss=list(map(sum,zip(*rows)))
        out=[]
        for row in rows:
            js=[i for i,v in enumerate(row)if n*v>=ss[i]]
            if len(js)!=1:return None
            out.append(js[0])
        if len(set(out))!=n:return None
        arcs.append(out)
    g=[j+n for j in arcs[0]]+arcs[1];seen=set();loops=[]
    for i in range(2*n):
        if i in seen:continue
        L=[];j=i
        while j not in seen:seen.add(j);L.append(j);j=g[j]
        assert j==i;loops.append(L)
    return loops
def detect_common(A,B):
    if len(A)!=len(A[0]):return None
    sides=[]
    for M in [transpose(B),A]:
        c=[Counter(col).most_common(1)[0][0] for col in zip(*M)]
        candidates=[c,[min(map(min,M))]*len(M),list(map(min,zip(*M)))]
        chosen=None;used=set()
        for g in candidates:
            if tuple(g)in used:continue
            used.add(tuple(g))
            try:X=Side(M,g)
            except ValueError:continue
            if X.reg and (chosen is None or len(X.reg)>len(chosen.reg)):chosen=X
            if chosen and 2*len(chosen.reg)>=len(M)+2:break
        if chosen is None:return None
        sides.append(chosen)
    return sides
class Engine:
    def __init__(self,A,B,name='auto',*,optimal_blocks=False,shared_rank=2,nonlocal_rows=1,max_block=8):
        self.A=A;self.B=B;self.d=len(A);self.info={'dimensions':[len(A),len(A[0])]}
        self.optimal_blocks=optimal_blocks;self.shared_rank=shared_rank
        self.nonlocal_rows=nonlocal_rows;self.max_block=max_block
        self.nondegenerate=False
        self.routes(name)
    def use(self,name,**extra):self.name=name;self.info.update(method=name,**extra)
    def try_coupled(self,auto):
        from mixed_blocks import discover,certificate,CoupledBlocks
        if self.nonlocal_rows<0 or self.max_block<2:raise ValueError('invalid block parameters')
        f=certificate if self.optimal_blocks and not auto else discover
        p=f(self.A,self.B,self.nonlocal_rows,self.max_block)
        if not p:
            if not auto:raise ValueError('no certified split for this row budget and these baselines')
            return False
        model=CoupledBlocks(self.A,self.B,p)
        if auto and len(model.types)>3:return False
        self.obj=model
        self.use('coupled',block_width=p.width,blocks=len(p.parts),block_types=len(model.types),
                 global_rows=list(p.R),global_columns=list(p.C),optimal_block_width=False)
        return True
    def routes(self,name):
        A,B=self.A,self.B;n=len(A)+len(A[0])
        if name=='coupled':self.try_coupled(False);return
        if name in ('auto','blocks'):
            P=propose(A,B,exhaustive=self.optimal_blocks)
            self.info['block_width']=P.width
            self.info['optimal_block_width']=self.optimal_blocks or 2*(P.width-1)<min(len(A),len(A[0])) or min(len(A),len(A[0]))==1
            if name=='blocks' or (len(P.blocks)>1 and P.width<=10):
                self.obj=Blocks(A,B,P)
                self.use('blocks',blocks=len(P.blocks));return
        if name in ('auto','midpoint'):
            try:self.loops=midpoint_cycles(A,B)
            except ValueError:
                if name=='midpoint':raise
            else:
                self.nondegenerate=True;self.use('midpoint',cycles=len(self.loops));return
        if name in ('auto','perfect'):
            loops=perfect(A,B)
            if loops is not None:
                self.loops=loops;self.nondegenerate=True;self.use('perfect',cycles=len(loops));return
            if name=='perfect':raise ValueError('uniform comparison does not certify a perfect matching')
        if name in ('auto','threshold','opposite','scalar','rankone','aggregate','paths','join','shared'):
            sides=detect_common(A,B)
            if sides is None and name!='auto':sides=pair(A,B)
            if sides is not None:
                self.sides=sides;P,Q=sides
                parts=list(components(P,Q));b=len(P.err)+len(Q.err)
                self.info.update(paths=b,cycles=len(parts)-b,patterns=math.prod(2 if cycle else len(p)+1 for p,cycle in parts),
                                 uniform_baselines=all(min(mean_test(X.M,X.c))>0 for X in (P,Q)))
                if name=='threshold' or (name=='auto' and b==1 and P.reg and Q.reg):
                    self.obj=OneException(P,Q);self.use('threshold',breakpoints=len(self.obj.knots))
                    return
                if name=='opposite' or (name=='auto' and b==2):
                    try:self.obj=Opposite(P,Q)
                    except ValueError:
                        if name=='opposite':raise
                    else:
                        self.nondegenerate=self.obj.global_simple
                        self.use('opposite',zero_selections=len(self.obj.choices),zero_cycles=len(self.obj.free))
                        return
                if name=='auto' and 3<=b<=6 and len(parts)-b>=5 and self.try_coupled(True):return
                if name=='auto' and b>=12 and max(len(P.err),len(Q.err))*3>2*self.d and any(len(X.reg)<max(2,self.d//5) for X in (P,Q)):
                    # Scarce matches make the structural methods expensive even during preparation.
                    self.general_route();return
                if name=='shared':
                    self.obj=Shared(P,Q,rank_bound=self.shared_rank)
                    self.info['local_exclusions']=self.obj.prune_constant_rows()
                    self.nondegenerate=self.obj.lattice_certificate()
                    self.use('shared',rank=self.obj.rank,overlap=self.obj.overlap,height=self.obj.height)
                    return
                if name in ('auto','scalar','aggregate')and P.reg and Q.reg:
                    obj=Scalar(P,Q) if name!='aggregate'else Aggregates(P,Q)
                    if name!='auto' or obj.rank<=1:
                        self.obj=obj
                        self.info['local_exclusions']=obj.prune_constant_rows()
                        self.nondegenerate=obj.lattice_certificate()
                        self.use('aggregate' if name=='aggregate'or obj.rank>1 else 'scalar',rank=obj.rank,height=obj.height)
                        return
                if name in ('auto','rankone')and P.reg and Q.reg:
                    try:self.obj=RankOne(P,Q)
                    except ValueError:
                        if name=='rankone':raise
                    else:
                        self.use('rankone',overlap=self.obj.overlap);return
                if name=='join' or (name=='auto' and b<=5):
                    self.use('join');return
                if name!='auto':
                    if name!='paths':raise ValueError('specified method requires ordinary matches on both sides')
                    self.use('paths');return
        if name!='auto':self.use(name);return
        self.general_route()
    def general_route(self):
        A,B=self.A,self.B;n=len(A)+len(A[0])
        if max(max(r)for r in A+B)<=2147483647:
            if n<=62 and binary('frontier').exists():self.use('frontier');return
            if binary('lrs').exists():self.use('lrs');return
            if binary('eee').exists() and n<=1000:self.use('eee');return
        self.use('bases')
    def count(self):
        if self.name in ['midpoint','perfect']:return 2**len(self.loops)-1
        if self.name in ['scalar','rankone','aggregate','shared','blocks','threshold','opposite','coupled']:return self.obj.count()
        return sum(1 for _ in self.pairs())
    def pairs(self):
        if self.name in ('midpoint','perfect'):
            for h in range(1,2**len(self.loops)):
                yield self.cycle_pair(h-1)
        elif self.name in ('scalar','rankone','aggregate','shared','blocks','threshold','opposite','coupled'):yield from self.obj.pairs()
        elif self.name=='paths':yield from equilibria(*self.sides)
        elif self.name=='join':yield from enumerate_pairs(*self.sides)
        elif self.name=='bases':yield from direct(self.A,self.B)
        else:yield from run_compiled(self.A,self.B,self.name)
    def cycle_pair(self,index):
        if not 0<=index<2**len(self.loops)-1:raise IndexError('cycle index')
        return equilibrium_for(self.A,self.B,[j for h,g in enumerate(self.loops) if (index+1)>>h&1 for j in g])
    def sample(self,start,stop):
        if start<0 or stop<start:raise ValueError('expected 0 <= start <= stop')
        if self.name=='blocks':
            return self.obj.count(),dict(enumerate(self.obj.pairs(start,stop),start))
        if self.name in ('scalar','shared','aggregate','threshold','opposite','coupled'):
            return self.obj.select(range(start,stop))
        if self.name in ('midpoint','perfect'):
            n=self.count()
            return n,{i:self.cycle_pair(i)for i in range(start,min(n,stop))}
        n=0;ans={}
        for i,p in enumerate(self.pairs()):
            if start<=i<stop:ans[i]=p
            n+=1
        return n,ans
    def subset_counts(self):
        if self.nondegenerate or self.name=='opposite':
            k=self.count();return k,k
        if self.name in ('blocks','threshold'):return self.obj.count(),self.obj.product_count()
        if self.name=='coupled':
            k=self.count()
            if not self.obj.stats['duplicate_labels']:return k,k
        edges=set(self.pairs());return len(edges),sum(1 for _ in products(edges))
    def subset_index(self,index,row=0,col=0):
        if min(index,row,col)<0:raise ValueError('indices start at zero')
        if self.name=='blocks':
            k,n=self.obj.count(),self.obj.product_count()
            if index>=n:raise IndexError('maximal product out of range')
            d=self.obj.compact(index)
            x=self.obj.strategy_at(index,False,row);y=self.obj.strategy_at(index,True,col)
            meta={t:d[t]for t in ('index','rows','columns','X_sizes','Y_sizes')}
        else:
            if self.name=='threshold':
                k,n=self.subset_counts()
                X,Y=self.obj.product_at(index)
            elif self.nondegenerate or self.name=='opposite' or (self.name=='coupled' and self.count() and not self.obj.stats['duplicate_labels']):
                k,part=self.sample(index,index+1);n=k
                if index not in part:raise IndexError('maximal product out of range')
                l,r=part[index];X,Y=[l],[r]
            else:
                edges=set(self.pairs());k=len(edges);X=Y=None;n=0
                for i,(l,r)in enumerate(products(edges)):
                    if i==index:X,Y=l,r
                    n+=1
                if X is None:raise IndexError('maximal product out of range')
            def supp(L):return [i for i,v in enumerate(zip(*L))if any(v)]
            meta=dict(index=index,rows=supp(X),columns=supp(Y),X_sizes=len(X),Y_sizes=len(Y))
            x=X[row];y=Y[col]
        meta.update(X_index=row,Y_index=col)
        return k,n,meta,x,y
METHODS='auto blocks coupled threshold opposite scalar rankone aggregate shared paths join midpoint perfect chain eee lrs frontier bases'.split()

def describe(engine):
    info=dict(engine.info)
    info.update(nondegeneracy_certified=engine.nondegenerate,
                supports_direct_index=engine.name in ('scalar','aggregate','shared','blocks','midpoint','perfect','threshold','opposite','coupled'),
                subset_count_without_expansion=engine.nondegenerate or engine.name in ('blocks','threshold','opposite'))
    return info

def make_record(A,T,inv,x,y):
    if len(x)!=len(A)or len(y)!=len(T)or min(x+y)<0 or sum(x)!=1 or sum(y)!=1:
        raise ArithmeticError('malformed probabilities')
    u=payoff(A,x,y,inv[0]);v=payoff(T,y,x,inv[1])
    return dict(x=x,y=y,row_payoff=u,column_payoff=v)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('game')
    parser.add_argument('--method',choices=METHODS,default='auto')
    parser.add_argument('--optimal-blocks',action='store_true',help='run exact polynomial block-size minimization')
    parser.add_argument('--shared-rank',type=int,default=2)
    parser.add_argument('--nonlocal-rows',type=int,default=1,help='coupled method: maximum nonlocal payoff rows')
    parser.add_argument('--max-block',type=int,default=8,help='coupled method: maximum local number of labels')
    parser.add_argument('--row-index',type=int,default=0,help='zero-based extreme row strategy inside the chosen subset')
    parser.add_argument('--col-index',type=int,default=0,help='zero-based extreme column strategy inside the chosen subset')
    parser.add_argument('--cross-check',choices=METHODS,help='compare complete sets of rational pairs, including for counts')
    fmt=parser.add_mutually_exclusive_group()
    fmt.add_argument('--inspect',action='store_true')
    fmt.add_argument('--arcs',action='store_true',help='certify all universal best-response implications by exact LP')
    fmt.add_argument('--count',action='store_true')
    fmt.add_argument('--subset-count',action='store_true')
    fmt.add_argument('--geometry',action='store_true',help='counts, connected components, isolated points, supports and face vector')
    fmt.add_argument('--products',action='store_true',help='expand every pair and maximal product')
    fmt.add_argument('--subset-index',type=int,help='zero-based maximal product, output carriers and one extreme pair')
    fmt.add_argument('--slice',metavar='START:STOP',help='zero-based range, excludes the upper endpoint')
    fmt.add_argument('--factors',action='store_true',help='signed-block local tables and both exact counts')
    fmt.add_argument('--jsonl',action='store_true',help='one rational pair per line with totals on stderr')
    args=parser.parse_args()
    if args.factors and args.method not in ('auto','blocks'):parser.error('factors requires the blocks method')
    if args.cross_check and (args.jsonl or args.inspect or args.factors):parser.error('use --cross-check with count, slice, subset or full output')
    A,B,inv=read_rational(args.game);T=transpose(B)
    if args.arcs:
        from duality import universal_arcs,check
        r=universal_arcs(A);c=universal_arcs(T)
        check(A,r);check(T,c)
        print(json.dumps(dict(rows=r,columns=c,verified=True,zero_based=True),indent=2))
        return
    engine=Engine(A,B,'blocks'if args.factors else args.method,optimal_blocks=args.optimal_blocks,
                  shared_rank=args.shared_rank,nonlocal_rows=args.nonlocal_rows,max_block=args.max_block)
    doc=describe(engine)
    if args.cross_check:
        other=Engine(A,B,args.cross_check,optimal_blocks=args.optimal_blocks,shared_rank=args.shared_rank)
        if engine.name==other.name:raise ValueError('select a different cross-check method')
        first=list(engine.pairs());second=list(other.pairs())
        if len(first)!=len(set(first))or len(second)!=len(set(second))or set(first)!=set(second):
            raise ArithmeticError('pair sets disagree or contain duplicates')
        for x,y in first:make_record(A,T,inv,x,y)
        doc['cross_check']=dict(method=other.name,pairs=len(first),sha256=digest(first))
    def record(x,y):return make_record(A,T,inv,x,y)
    if args.inspect:pass
    elif args.factors:
        doc.update(engine.obj.document(),affine_inverse=inv)
    elif args.count:
        doc.update(extreme_count=engine.count())
    elif args.subset_count:
        k,n=engine.subset_counts()
        doc.update(extreme_count=k,product_count=n)
    elif args.geometry:
        from geometry import geometry
        doc.update(geometry(engine))
    elif args.subset_index is not None:
        k,n,meta,x,y=engine.subset_index(args.subset_index,args.row_index,args.col_index)
        doc.update(extreme_count=k,product_count=n,subset=meta,example=record(x,y))
    elif args.slice is not None:
        l,r=map(int,args.slice.split(':'))
        k,ans=engine.sample(l,r)
        doc.update(extreme_count=k,start=l,returned=len(ans),extreme_pairs=[dict(index=i,**record(x,y))for i,(x,y)in ans.items()])
    else:
        sols={};k=0
        for x,y in engine.pairs():
            item=record(x,y);k+=1
            if args.jsonl:print(json.dumps(dict(index=k-1,**item),default=str))
            else:
                if (x,y)in sols:raise ArithmeticError('duplicate')
                sols[x,y]=item
        if not k:raise ArithmeticError('empty output')
        doc['extreme_count']=k
        if args.jsonl:print(json.dumps(doc),file=sys.stderr);return
        doc['extreme_pairs']=[dict(index=i,**v)for i,v in enumerate(sols.values())]
        if args.products:
            out=[dict(X=X,Y=Y)for X,Y in (engine.obj.products() if engine.name=='blocks' else products(sols))]
            doc.update(maximal_products=out,product_count=len(out))
    if args.cross_check and doc.get('extreme_count')!=len(first):
        raise ArithmeticError('count differs from cross-check')
    print(json.dumps(doc,default=str,indent=2))

if __name__=='__main__':
    if not __debug__:raise SystemExit('run without -O')
    try:main()
    except (ValueError,ArithmeticError,IndexError,OSError)as e:raise SystemExit(f'error: {e}')
