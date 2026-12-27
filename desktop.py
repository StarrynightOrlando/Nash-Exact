"""Local-only user interface for solve.py. No installation or network service.
Run on the same machine as the browser. Closing the terminal ends the session.
"""
from pathlib import Path
from http.server import BaseHTTPRequestHandler,ThreadingHTTPServer
import os,json,sys,tempfile,secrets,threading,webbrowser,subprocess,time,shutil,argparse,re
from solve import METHODS,binary

BASE=Path(__file__).absolute().parent
EXAMPLES=[
    ('rational','有理收益  ·  2 × 2','分数和负收益。原始收益精确回代。'),
    ('paper75','六阶  ·  75 个均衡','6 × 6 高输出实例。可用 lrsNash 复核全部概率对。'),
    ('paper39','五行  ·  39 个均衡','5 × 6 非方阵。可检查两侧不同长度的概率向量。'),
    ('w-1-2-15','退化  ·  2 × 4','比较极端均衡对和极大均衡子集的数量。'),
    ('g-2x4-0','全同收益  ·  2 × 4','整个策略空间都是均衡。'),
    ('flat-8','常数基线  ·  8 × 8','每一方的收益只取决于对手。适合检查零松弛区块。'),
    ('attachment-b4-m4','例外行反例  ·  16 × 16','四个区块，每块四个行动。'),
    ('open-30','扰动匹配  ·  30 × 30','稠密扰动，单个完全混合均衡。'),
    ('two-18','双次级目标  ·  18 × 18','测试必需祖先与直接求解的区别。'),
    ('balanced-b24-n5-s1','单共享项  ·  768 × 768','24 条路径。可用计数和抽查，不建议对大矩阵强制全基枚举。'),
    ('balanced-b24-n5-s2','唯一均衡  ·  792 × 792','同一族的双终端版本。'),
    ('facts-b15-n1-t10','多事实  ·  375 × 375','约 49 亿个极端均衡对。推荐抽查，避免完整展开。'),
    ('threshold-128','单例外  ·  129 × 129','一个断口与 128 个完整环。推荐计数或按编号抽查。'),
    ('cycle-a64-t1','交替标号  ·  129 × 129','单例外、小输出，比较阈值剪枝与局部蕴含。'),
    ('cover-scale-64','覆盖码  ·  173 × 173','两条例外收益行，自动检验可解码的相反信号。'),
    ('nonlocal-128','跨块行  ·  132 × 132','一条收益行跨越区块。重复块按类型计数。'),
    ('avoid-128','相斥博弈  ·  128 × 128','极大均衡子集数巨大。可按编号直接定位。'),
    ('twin-128','双副本  ·  256 × 256','极端均衡对和极大子集都非常多。'),
    ('hide-128','正负匹配  ·  128 × 128','两个符号方向相反，唯一均衡为完全混合。'),
    ('shared-rank2','共享秩二  ·  6 × 6','可手动选择共享分解并使用秩二补全。')]
MODES={'inspect':['--inspect'],'count':['--count'],'subsets':['--subset-count'],'geometry':['--geometry'],
       'slice':[],'subset':[],'arcs':['--arcs'],'all':[],'products':['--products'],
       'stream':['--jsonl'],'factors':['--factors']}
def positive(v,allowzero=False):
    if not re.fullmatch('[0-9]{1,2048}',str(v)):raise ValueError('请填写整数编号')
    a=int(v)
    if a<1 and not allowzero:raise ValueError('编号从 1 开始')
    return a
def exact_json(raw):
    return json.loads(raw,parse_int=lambda v: int(v) if abs(int(v))<=9007199254740991 else v)

class Process:
    def __init__(self,cmd,stdout,stderr):
        self.job=None
        env={k:v for k,v in os.environ.items()if k not in ('PYTHONOPTIMIZE','PLAN','STATS','TRACE')}
        env['PYTHONUTF8']='1'
        self.p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,stdin=subprocess.DEVNULL,cwd=BASE,
                    creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),start_new_session=os.name!='nt',env=env)
        if os.name=='nt':
            import ctypes as c
            k=self.kernel=c.WinDLL('kernel32',use_last_error=True)
            k.CreateJobObjectW.restype=c.c_void_p
            k.AssignProcessToJobObject.argtypes=[c.c_void_p,c.c_void_p]
            k.TerminateJobObject.argtypes=[c.c_void_p,c.c_uint]
            k.CloseHandle.argtypes=[c.c_void_p]
            job=k.CreateJobObjectW(None,None)
            if job:
                if k.AssignProcessToJobObject(job,int(self.p._handle)):self.job=job
                else:k.CloseHandle(job)
    def cancel(self):
        if self.p.poll()is not None:return
        if self.job:self.kernel.TerminateJobObject(self.job,2)
        elif os.name!='nt':
            import signal
            try:os.killpg(self.p.pid,signal.SIGTERM)
            except ProcessLookupError:pass
        else:self.p.terminate()
    def close(self):
        if self.job:self.kernel.CloseHandle(self.job);self.job=None

class Session:
    def __init__(self,tmp):
        self.root=Path(tmp);self.jobs={};self.lock=threading.RLock()
        self.examples={k:(a,b)for k,a,b in EXAMPLES if (BASE/'cases'/k).is_file()}
        self.methods=[s for s in METHODS if s not in ('chain','eee','frontier','lrs') or binary(s).is_file()]
    def start(self,a):
        with self.lock:
            if any(j['state']=='running'for j in self.jobs.values()):raise ValueError('已有计算在运行，可以先停止它')
            mode=a.get('mode');method=a.get('method');check=a.get('check')
            if mode not in MODES or method not in self.methods:raise ValueError('未知计算方式')
            if check and check not in self.methods:raise ValueError('未知复核方法')
            opt=['--method',method]+MODES[mode]
            if mode=='slice':
                l=positive(a.get('index'))-1;n=positive(a.get('length'))
                if n>1000:raise ValueError('界面每次抽查最多 1000 对，完整记录可用逐行导出')
                opt+=['--slice',f'{l}:{l+n}']
            if mode=='subset':
                opt+=['--subset-index',str(positive(a.get('index'))-1),'--row-index',str(positive(a.get('row'))-1),
                      '--col-index',str(positive(a.get('col'))-1)]
            if a.get('optimal'):opt.append('--optimal-blocks')
            if check:opt+=['--cross-check',check]
            name=a.get('example','')
            token=secrets.token_hex(10)
            target=self.root/token;target.mkdir()
            path=target/'matrix.txt'
            if name:
                if name not in self.examples:raise ValueError('未知样例')
                path=BASE/'cases'/name
            else:
                text=a.get('text','')
                if not isinstance(text,str)or not text.strip():raise ValueError('请填入博弈矩阵或选择示例')
                path.write_text(text,encoding='utf-8')
            tail='jsonl' if mode=='stream' else 'json'
            file=target/('result.'+tail);err=target/'status.txt'
            job={'state':'running','mode':mode,'file':file,'err':err,'time':time.perf_counter(),'id':token}
            with open(file,'wb')as out,open(err,'wb')as log:
                job['proc']=Process([sys.executable,'-B',str(BASE/'solve.py'),str(path),*opt],out,log)
            self.jobs[token]=job
            threading.Thread(target=self.wait,args=(job,),daemon=True).start()
            return dict(id=token)
    def wait(self,j):
        code=j['proc'].p.wait();elapsed=time.perf_counter()-j['time']
        with self.lock:
            j['proc'].close()
            j['elapsed']=round(elapsed,3)
            if j.get('cancelled'):j['state']='cancelled';return
            err=j['err'].read_text('utf-8',errors='replace')[-1600:].strip()
            if code:
                j.update(state='error',message=err or f'计算异常，退出码 {code}')
                return
            try:
                if j['mode']=='stream':
                    j['result']=exact_json(err)
                elif j['file'].stat().st_size<=5*1024*1024:
                    j['result']=exact_json(j['file'].read_text(encoding='utf-8'))
                else:j['result']=dict(large=True)
                j['state']='done'
            except Exception as e:j.update(state='error',message=str(e))
    def status(self,token):
        with self.lock:
            j=self.jobs[token]
            out={k:v for k,v in j.items()if k in ('id','state','mode','result','message','elapsed')}
            out['size']=j['file'].stat().st_size
            return out
    def cancel(self,token):
        with self.lock:
            job=self.jobs[token]
            if job['state']=='running':job['cancelled']=True;job['proc'].cancel()
    def close(self):
        with self.lock:
            items=list(self.jobs.items())
            for key,j in items:self.cancel(key)
        for _,j in items:j['proc'].p.wait();j['proc'].close()

class Handler(BaseHTTPRequestHandler):
    def log_message(self,*a):pass
    def reply(self,x=None,mime='application/json',file=None,name=None,status=200):
        if file is None:
            data=json.dumps(x,ensure_ascii=False).encode() if mime=='application/json'else x.encode()
            size=len(data)
        else:size=file.stat().st_size
        self.send_response(status)
        self.send_header('Content-Type',mime+'; charset=utf-8')
        self.send_header('Cache-Control','no-store')
        self.send_header('X-Content-Type-Options','nosniff')
        self.send_header('X-Frame-Options','DENY')
        self.send_header('Content-Security-Policy',"default-src 'self'; style-src 'self' 'unsafe-inline'; script-src 'self' 'unsafe-inline'; object-src 'none'; base-uri 'none'; frame-ancestors 'none'; form-action 'none'")
        self.send_header('Referrer-Policy','no-referrer')
        if name:self.send_header('Content-Disposition',f'attachment; filename="{name}"')
        self.send_header('Content-Length',str(size));self.end_headers()
        if file is None:self.wfile.write(data)
        else:
            with file.open('rb') as f:shutil.copyfileobj(f,self.wfile)
    def route(self,post):
        context=self.server
        if self.headers.get('Host')!=context.host or not self.path.startswith(context.prefix):return self.reply({},status=404)
        key=self.path[len(context.prefix):]
        if post and (self.headers.get('Origin')!='http://'+context.host or self.headers.get('X-Local')!='1'):
            return self.reply({},status=403)
        if not post and self.headers.get('Sec-Fetch-Site')in ('cross-site','same-site'):return self.reply({},status=403)
        z=context.work
        if post:
            n=int(self.headers.get('Content-Length','0'))
            if not 0<=n<=64*1024*1024:raise ValueError('编辑器输入超过 64 MiB，请用命令行')
            a=json.loads(self.rfile.read(n)) if n else {}
            if key=='run':return self.reply(z.start(a))
            if key=='cancel':z.cancel(a['id']);return self.reply({})
            if key=='close':
                self.reply({});threading.Thread(target=context.shutdown,daemon=True).start();return
        else:
            if key=='':return self.reply((BASE/'workbench.html').read_text('utf-8'),'text/html')
            if key=='meta':
                return self.reply(dict(examples=[dict(name=k,label=w,description=d,bytes=(BASE/'cases'/k).stat().st_size)
                   for k,(w,d) in z.examples.items()],methods=z.methods))
            if key.startswith('case/')and key[5:]in z.examples:
                return self.reply(mime='text/plain',file=BASE/'cases'/key[5:])
            if key.startswith('status/'):return self.reply(z.status(key[7:]))
            if key.startswith('file/'):
                j=z.jobs[key[5:]]
                if j['state']=='done':
                    return self.reply(mime='application/octet-stream',file=j['file'],name='nash-'+j['mode']+'-'+j['id'][:6]+j['file'].suffix)
        self.reply({},status=404)
    def handle_path(self,post):
        try:self.route(post)
        except (BrokenPipeError,ConnectionResetError,ConnectionAbortedError):pass
        except (KeyError,ValueError,TypeError,OSError)as e:self.reply(dict(message=str(e)),status=400)
    def do_GET(self):self.handle_path(False)
    def do_POST(self):self.handle_path(True)

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--no-browser',action='store_true')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='nash-')as tmp,ThreadingHTTPServer(('127.0.0.1',0),Handler)as http:
        http.work=Session(tmp);http.host='127.0.0.1:'+str(http.server_port)
        http.prefix='/'+secrets.token_urlsafe(24)+'/'
        url='http://'+http.host+http.prefix
        print(url,flush=True)
        if not args.no_browser:webbrowser.open(url)
        try:http.serve_forever(poll_interval=.25)
        except KeyboardInterrupt:pass
        finally:http.work.close()
if __name__=='__main__':main()
