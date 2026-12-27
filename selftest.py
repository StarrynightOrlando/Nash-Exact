"""Test the solver. Use --check-manifest to also verify an unmodified release."""
from solve import *
from duality import universal_arcs,check
from verify_output import verify_pair
import time
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true')
    parser.add_argument('--check-manifest', action='store_true',
                        help='verify the original portable bundle before testing')
    a=parser.parse_args();os.chdir(HERE)
    start=time.perf_counter()
    if a.check_manifest:
        manifest=Path('SHA256SUMS.txt')
        if not manifest.is_file():
            parser.error('SHA256SUMS.txt is missing. Omit --check-manifest for a source build.')
        checkfiles=0
        for line in manifest.read_text('utf-8-sig').splitlines():
            h,n=line.split('  ',1)
            if not Path(n).is_file() or hashlib.sha256(Path(n).read_bytes()).hexdigest()!=h:
                raise SystemExit(f'File missing or changed: {n}')
            checkfiles+=1
        if not checkfiles:
            parser.error('SHA256SUMS.txt is empty')
        print('SHA256 OK',checkfiles,'files',flush=True)
    ready=[k for k in ['frontier','lrs','eee','chain']if binary(k).is_file()]
    def get(n,*args):
        p=subprocess.run([sys.executable,'-B','solve.py','cases/'+n,*args],text=True,encoding='utf-8',
                         capture_output=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0))
        if p.returncode:raise ValueError((n,p.stderr))
        return json.loads(p.stdout)
    for name,k in [('rational',1),('g-2x4-0',8),('w-1-2-15',4),('paper39',39),('paper75',75),('shared-rank2',3)]:
        A,B,inv=read_rational('cases/'+name)
        ref=set(Engine(A,B,'bases').pairs());assert len(ref)==k
        for method in ['auto']+ready:
            pairs=list(Engine(A,B,method).pairs())
            assert set(pairs)==ref and len(pairs)==k,method
        for x,y in ref:
            item=make_record(A,transpose(B),inv,x,y)
            assert verify_pair(A,transpose(B),inv,item)==(x,y)
        print(name,k,'pairs OK',flush=True)
    x=get('w-1-2-15','--products');assert x['product_count']==1
    c=get('w-1-2-15','--geometry');assert c['face_vector']==[4,6,4,1] and c['components']==1
    c=get('avoid-128','--geometry');assert c['components']==2 and c['isolated']==1 and c['euler']==3
    c=get('cover-scale-64','--geometry');assert c['extreme_count']==85 and c['method']=='opposite'
    c=get('cycle-a64-t1','--count');assert c['extreme_count']==129 and c['method']=='threshold'
    c=get('threshold-128','--count');assert c['extreme_count']==364233512962866546329510195208148763205
    x=get('rational','--slice','0:1');v=x['extreme_pairs'][0]
    assert v['row_payoff']=='1/12'and v['column_payoff']=='-9/14'
    x=get('shared-rank2','--method','shared','--count')
    assert x['rank']==2 and x['extreme_count']==3
    x=get('attachment-b4-m4','--subset-count');assert x['extreme_count']==x['product_count']==255
    v=get('attachment-b4-m4','--arcs');A,B,_=read_rational('cases/attachment-b4-m4')
    assert check(A,v['rows']) and check(transpose(B),v['columns'])
    print('rational payoffs, products, rank two and arc certificates OK',flush=True)
    for name,k,n in [('flat-8',64,1),('hide-128',1,1),('avoid-128',128*127+1,2**128-1),('twin-128',5**128-1,2**128-1)]:
        r=get(name,'--subset-index',str(n-1));assert r['extreme_count']==k and r['product_count']==n
        A,B,inv=read_rational('cases/'+name);verify_pair(A,transpose(B),inv,r['example'])
        print(name,'non-expanded subset query OK',flush=True)
    if a.full:
        x=get('nonlocal-128','--count')
        assert x['method']=='coupled'and x['extreme_count']==1+2*math.comb(128,64)
        print('coupled block count OK',flush=True)
        for name,k in [('facts-b15-n1-t10',4924375901),('balanced-b24-n5-s1',287),('balanced-b24-n5-s2',1)]:
            v=get(name,'--slice',f'{k-1}:{k}')
            assert v['returned']==1 and v['extreme_count']==k and v['nondegeneracy_certified']
            A,B,inv=read_rational('cases/'+name);verify_pair(A,transpose(B),inv,v['extreme_pairs'][0])
            print(name,'direct last index OK',flush=True)
    print('PASS native=',','.join(ready) or 'none','elapsed',round(time.perf_counter()-start,3),'s')
if __name__=='__main__':
    if not __debug__:raise SystemExit('run without optimization')
    main()
