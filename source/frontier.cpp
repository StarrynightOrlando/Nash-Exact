// Geometric, exact, two-sided incremental enumeration, 2026-12-27.
// Compile with -std=c++17 -O3 -march=native -lgmpxx -lgmp. Optional -DAUDIT.
#include <gmpxx.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <stdexcept>
#include <numeric>
#include <limits>
#include <cstdint>
#include <utility>
using namespace std;
using Z=mpz_class;
using M=uint64_t;
using Clock=chrono::steady_clock;
using Tick=Clock::time_point;
static M ns(Tick a){return chrono::duration_cast<chrono::nanoseconds>(Clock::now()-a).count();}
static int idx(M x){return __builtin_ctzll(x);}
static int pop(M x){return __builtin_popcountll(x);}
static M low(M x){return x&-x;}
static M bit(int i){return M(1)<<i;}
static void require(bool b,const char* s){if(!b)throw runtime_error(s);}
constexpr int MAXL=62;
struct Stat {
    M cross[2]{},tested=0,rejected=0,discards=0,back=0,degtests=0,primitive=0;
    M dots=0,ties=0,queries=0,words=0,ridges=0,pk_hash=0,pk_index=0,width[2]{};
    M build_ns=0,orderdots=0,implications=0;
#ifdef PROFILE
    M query_ns=0,coord_ns=0,dot_ns=0;
#endif
};
struct Vertex {
    vector<Z> x; Z h;
    M u=0,mask=0;
    bool det=true;
    explicit Vertex(int d):x(d){}
};
using V=vector<Vertex>;
struct Side {
    int d,base,pay,k,t=0;
    M used=0,axes=0;
    vector<vector<unsigned long>> rows;
    V v;
    Side(int n,int b,int p,int r):d(n),base(b),pay(p),k(r),rows(k,vector<unsigned long>(d)) {
        used=axes=(bit(d)-1)<<base;
    }
    void seed(int j){
        require(j>=0&&j<k,"seed");
        for(int i=0;i<=d;i++){
            v.emplace_back(d);auto &a=v.back();
            if(i==d){a.h=1;a.u=bit(j+pay);}
            else{a.x[i]=1;a.h=rows[j][i];a.u=bit(base+i);}
            a.mask=a.u;
        }
        used|=bit(j+pay); t=1;
    }
};
// Keys in the hash are never zero. No allocation proportional to 2^(m+n).
struct Ridges {
    struct Slot { M key=0; size_t value=0; };
    vector<Slot> tab;
    void reset(size_t n,Stat& st){
        size_t z=8;while(z<2*n)z*=2;
        tab.clear();tab.resize(z);st.pk_hash=max(st.pk_hash,M(tab.capacity()*sizeof(Slot)));
    }
    Slot& find(M key){
        size_t i=((key*0x9e3779b97f4a7c15ULL) >> __builtin_clzll(tab.size()-1));
        while(tab[i].key && tab[i].key!=key)i=(i+1)&(tab.size()-1);
        return tab[i];
    }
};
// Store the complement of incidence in blocks of 64 vertices.
struct Index {
    vector<M> bits;
    size_t w=0;
    M last=0;
    void build(const V& v,int labels,Stat& st){
        auto t=Clock::now();
        w=(v.size()+63)/64;last=v.size()%64?bit(v.size()%64)-1:~M(0);
        bits.assign(w*labels,~M(0));
        for(size_t i=0;i<v.size();i++)for(M z=v[i].mask;z;z&=z-1)
            bits[w*idx(z)+i/64]&=~bit(i%64);
        st.build_ns+=ns(t);
        st.pk_index=max(st.pk_index,M(bits.capacity()*sizeof(M)));
    }
    template<bool first,class Emit> bool query(M mask,Stat& st,Emit emit) const{
#ifdef PROFILE
        auto start=Clock::now();
#endif
        ++st.queries;
        const M* rows[MAXL];int n=0;
        for(M k=mask;k;k&=k-1)rows[n++]=bits.data()+w*idx(k);
        bool any=false;
        for(size_t j=0;j<w;j++){
            M b=(j+1==w?last:~M(0));++st.words;
            for(int i=0;i<n&&b;i++)b&=rows[i][j];
            if(b){
                any=true;
                if constexpr(first)break;
                for(;b;b&=b-1)emit(j*64+idx(b));
            }
        }
#ifdef PROFILE
        st.query_ns+=ns(start);
#endif
        return any;
    }
    bool has(M mask,Stat& st)const{return query<true>(mask,st,[](size_t){});}
};
struct Game {
    int m,n,L;
    Side a[2];Stat st; Ridges table;Index ix;
    bool useimp=false,trace=false;
    M reach[MAXL]{},blocked=0;
    string plan;
    Game(int m_,int n_):m(m_),n(n_),L(m+n),a{Side(m,0,m,n),Side(n,m,0,m)}{}
    void read(FILE* f){
        for(int t=0;t<2;t++)for(int i=0;i<m;i++)for(int j=0;j<n;j++){
            long long x=0;require(fscanf(f,"%lld",&x)==1&&x>0&&x<=2147483647,"positive int32 only");
            if(t)a[0].rows[j][i]=x;else a[1].rows[i][j]=x;
        }
        char c;require(fscanf(f," %c",&c)!=1,"extra input");
    }
    // A pure comparator or the uniform mixture strictly dominates outside a singleton.
    void implications(){
        for(int i=0;i<L;i++)reach[i]=bit(i);
        for(auto& o:a){
            for(int i=0;i<o.k;i++){
                for(int l=0;l<=o.k;l++){
                    if(i==l)continue;
                    M possible=0;
                    for(int j=0;j<o.d;j++){
                        M z=0;
                        if(l==o.k){for(auto& r:o.rows)z+=r[j];}
                        else z=M(o.k)*o.rows[l][j];
                        if(M(o.k)*o.rows[i][j]>=z)possible|=bit(j+o.base);
                    }
                    if(!possible)blocked|=bit(o.pay+i);
                    else if(!(possible&(possible-1)))reach[o.pay+i]|=possible;
                }
            }
        }
        for(int j=0;j<L;j++)for(int i=0;i<L;i++)if(reach[i]&bit(j))reach[i]|=reach[j];
        for(int i=0;i<L;i++)st.implications+=pop(reach[i])-1;
        useimp=st.implications||blocked;
    }
    // Positive coordinates force a closed set of support labels. Only expand
    // own-side positives in the join key; test own conflicts separately.
    bool local(const Side& s,M u,M& key)const{
        key=u;
        if(!useimp)return true;
        M forced=0;
        for(M z=u&s.axes;z;z&=z-1)forced|=reach[idx(z)];
        if(forced&(blocked|(u&~s.axes)))return false;
        key|=forced&s.axes;return true;
    }
    static void dot(Z& z,const Vertex& v,const vector<unsigned long>& r){
        z=v.h;
        for(int j=0;j<(int)r.size();j++)if(v.x[j]!=0)
            mpz_submul_ui(z.get_mpz_t(),v.x[j].get_mpz_t(),r[j]);
    }
    void slack(Z& z,const Vertex& v,const vector<unsigned long>& r){
#ifdef PROFILE
        auto t=Clock::now();
#endif
        dot(z,v,r);st.dots++;
#ifdef PROFILE
        st.dot_ns+=ns(t);
#endif
    }
    void point(Side& s,Vertex& v,const Vertex& x,const Vertex& y,const Z& sx,const Z& sy){
#ifdef PROFILE
        auto t=Clock::now();
#endif
        // At least one simple endpoint suffices. The scale of the other endpoint cancels.
        const bool xs=x.det&&pop(x.u)==s.t,ys=y.det&&pop(y.u)==s.t;
        v.det=xs||ys;
        Z d;
        if(xs||ys){
            const auto& b=xs?y:x;
            M g=b.u&~(xs?x.u:y.u);
            require(pop(g)==1,"ridge difference");
            int j=idx(g);
            if(g&s.axes)d=b.x[j-s.base];else slack(d,b,s.rows[j-s.pay]);
            require(d>0,"pivot divisor");
        }else ++st.primitive;
        auto coord=[&](Z& z,const Z& r,const Z& w){
            if(!r&&!w){z=0;return;}
            mpz_mul(z.get_mpz_t(),sx.get_mpz_t(),w.get_mpz_t());
            mpz_submul(z.get_mpz_t(),sy.get_mpz_t(),r.get_mpz_t());
            if(xs||ys){
#ifdef AUDIT
                require(mpz_divisible_p(z.get_mpz_t(),d.get_mpz_t()),"inexact division");
#endif
                mpz_divexact(z.get_mpz_t(),z.get_mpz_t(),d.get_mpz_t());
            }else mpz_gcd(d.get_mpz_t(),d.get_mpz_t(),z.get_mpz_t());
        };
        coord(v.h,x.h,y.h);
        for(int j=0;j<s.d;j++)coord(v.x[j],x.x[j],y.x[j]);
        if(!xs&&!ys&&d!=1){
            auto div=[&](Z& z){mpz_divexact(z.get_mpz_t(),z.get_mpz_t(),d.get_mpz_t());};
            div(v.h);for(auto& z:v.x)div(z);
        }
#ifdef PROFILE
        st.coord_ns+=ns(t);
#endif
    }

    void filter(Side& s,const Side& o){
        ix.build(o.v,L,st);
        size_t k=0;
        for(size_t i=0;i<s.v.size();i++){
            auto& x=s.v[i]; M key;
            if(local(s,x.u,key)&&ix.has(key,st)){
                x.mask=key;if(k!=i)s.v[k]=move(x);k++;
            }else ++st.back;
        }
        s.v.erase(s.v.begin()+k,s.v.end());
    }
    void cut(int side,int j,bool prune,bool back){
        auto& s=a[side];auto& o=a[1-side];
        require(j>=0&&j<s.k&&!(s.used&bit(j+s.pay)),"bad order");
        M fresh=bit(j+s.pay); auto& v=s.v;
        if(prune)ix.build(o.v,L,st);
        vector<Z> sl(v.size());vector<size_t> pos,neg,negdeg;
        V next;next.reserve(v.size());
        for(size_t i=0;i<v.size();i++){
            slack(sl[i],v[i],s.rows[j]);
            if(sl[i]>0)pos.push_back(i);
            else if(sl[i]<0){
                neg.push_back(i);
                if(pop(v[i].u)<s.t)negdeg.push_back(i);
            }else ++st.ties;
        }
        auto accept=[&](M u,M& key){
            return local(s,u,key)&&(!prune||ix.has(key,st));
        };
        // No endpoint may be moved until all intersections have been computed.
        if(!neg.empty()&&!pos.empty()){
            table.reset((neg.size()-negdeg.size())*s.d,st);
            for(size_t b:neg)if(pop(v[b].u)==s.t){
                M u=v[b].u;
                for(M k=s.used^u;k;k&=k-1){
                    auto& slot=table.find(u|low(k));
                    slot={u|low(k),b};++st.ridges;
                }
            }
            auto tryedge=[&](size_t i,size_t b,bool bothdeg){
                M u=v[i].u|v[b].u,key;
                if(!bothdeg&&pop(u)!=s.t+1)return;
                // Query first. For compatible unions every third vertex of the
                // common face is still present, by hereditary compatibility.
                ++st.tested;
                if(!accept(u,key)){++st.rejected;return;}
                if(bothdeg){
                    ++st.degtests;
                    for(size_t l=0;l<v.size();l++)
                        if(l!=i&&l!=b&&!(v[l].u&~u))return;
                }
                next.emplace_back(s.d);auto& z=next.back();
                z.u=u;z.mask=key;
                point(s,z,v[i],v[b],sl[i],sl[b]);st.cross[side]++;
            };
            for(size_t i:pos){
                M u=v[i].u;
                if(pop(u)==s.t){
                    for(M k=s.used^u;k;k&=k-1){
                        auto& entry=table.find(u|low(k));++st.ridges;
                        if(entry.key)tryedge(i,entry.value,false);
                    }
                    for(auto b:negdeg)tryedge(i,b,false);
                }else for(auto b:neg)tryedge(i,b,pop(v[b].u)<s.t);
            }
        }
        for(size_t i=0;i<v.size();i++)if(sl[i]>=0){
            M u=v[i].u|(sl[i]>0?fresh:0),key;
            if(!accept(u,key)){++st.discards;continue;}
            next.push_back(move(v[i]));next.back().u=u;next.back().mask=key;
        }
        s.used|=fresh;++s.t;v.swap(next);
        if(back)filter(o,s);
#ifdef AUDIT
        for(auto& x:v){
            M u=0;require(x.h>0,"height");
            for(int i=0;i<s.d;i++){
                require(x.x[i]>=0,"negative");if(x.x[i]>0)u|=bit(i+s.base);
            }
            for(int r=0;r<s.k;r++)if(s.used&bit(s.pay+r)){
                Z z;dot(z,x,s.rows[r]);require(z>=0,"slack");if(z>0)u|=bit(s.pay+r);
            }
            require(u==x.u&&pop(u)<=s.t,"mask");
        }
#endif
    }
    int choose(Side& s,bool adaptive){
        long long score=numeric_limits<long long>::max();int best=-1;
        for(int j=0;j<s.k;j++)if(!(s.used&bit(s.pay+j))){
            if(!adaptive)return j;
            long long bad=0,good=0;Z z;
            size_t stride=max(size_t(1),s.v.size()/64);
            for(size_t i=0;i<s.v.size();i+=stride){
                dot(z,s.v[i],s.rows[j]);++st.orderdots;
                bad+=z<0;good+=z>0;
            }
            // Prefer a small minority and cuts that discard many old vertices.
            long long cost=min(good,bad)*s.d-bad;
            if(cost<score){score=cost;best=j;}
        }
        return best;
    }
    static void emit(int who,const Vertex& v){
        Z sum=0;for(auto& x:v.x)sum+=x;
        require(sum>0,"origin");printf("%d",who);mpq_class q;
        for(size_t i=0;i<=v.x.size();i++){
            const Z& x=i<v.x.size()?v.x[i]:v.h;
            if(!x){fputs(" 0",stdout);continue;}
            q.get_num()=x;q.get_den()=sum;q.canonicalize();
            putchar(' ');mpq_out_str(stdout,10,q.get_mpq_t());
        }
        putchar('\n');
    }
    void record(int lab){
        if(!plan.empty())plan+='.';
        plan+=to_string(lab);
        for(int b:{0,1})st.width[b]=max(st.width[b],M(a[b].v.size()));
        if(trace)fprintf(stderr,"step,%d,%d,%zu,%zu,%llu,%llu,%d\n",a[0].t,a[1].t,
            a[0].v.size(),a[1].v.size(),(unsigned long long)st.cross[0],(unsigned long long)st.cross[1],lab);
    }
    void solve(const string& mode,const char* path,Tick start){
        bool one=mode=="one",tail=mode=="tail",full=mode=="full",lazy=mode=="lazy";
        bool alt=!(one||tail||full);
        bool adaptive=mode=="adaptive";
        require(!alt||mode=="duo"||mode=="imp"||adaptive||lazy,"mode");
        auto init=Clock::now();
        if(mode=="imp"||adaptive)implications();
        trace=getenv("TRACE")!=nullptr;
        vector<int> order;
        if(const char* x=getenv("PLAN")){
            string p=x;
            for(size_t i=0;i<p.size();){
                size_t len=0;int t=stoi(p.substr(i),&len);
                require(t>=0&&t<L,"label");order.push_back(t);i+=len+1;
            }
            require(alt&&(int)order.size()==L&&order[0]>=m&&order[1]<m,"plan expects P seed, Q seed, remaining labels");
        }
        int p0=order.empty()?m:order[0],q0=order.empty()?0:order[1];
        a[0].seed(p0-m);a[1].seed(q0);
        plan=to_string(p0);
        if(alt){
            for(auto& s:a){
                auto& v=s.v;
                v.erase(remove_if(v.begin(),v.end(),[&](Vertex& x){return !local(s,x.u,x.mask);}),v.end());
            }
            filter(a[0],a[1]);filter(a[1],a[0]);
        }
        record(q0);
        if(one&&n==1)filter(a[1],a[0]);
        for(int h=2;h<L;h++){
            int b;
            if(!order.empty())b=order[h]<m;
            else if(a[0].t==n)b=1;
            else if(a[1].t==m||!alt)b=0;
            else b=(a[0].t*m>a[1].t*n);
            auto& s=a[b];
            int j=order.empty()?choose(s,adaptive):order[h]-s.pay;
            bool prune=alt||(b&&(one||(tail&&s.k-s.t<=2)));
            cut(b,j,prune,alt&&!lazy);
            if(one&&!b&&s.t==s.k)filter(a[1],a[0]);
            record(j+s.pay);
        }
        auto finished=Clock::now();
        M ne=0;
        ix.build(a[0].v,L,st);
        for(auto& y:a[1].v)if(y.u&a[1].axes){
            ix.query<false>(y.mask,st,[&](size_t i){
                auto& x=a[0].v[i];
                require((x.u&a[0].axes)&&!(x.u&y.u),"nonmatching output");
                emit(2,y);emit(1,x);++ne;
            });
        }
        printf("*Number of equilibria found: %llu\n",(unsigned long long)ne);
        if(getenv("STATS")){
            auto end=Clock::now();
            auto duration=[](Tick x,Tick y)->M{return chrono::duration_cast<chrono::nanoseconds>(y-x).count();};
            fprintf(stderr,"%s,%s,%s",path,mode.c_str(),plan.c_str());
            M z[]={ne,st.cross[0],st.cross[1],st.width[0],st.width[1],M(a[0].v.size()),M(a[1].v.size()),
                st.dots,st.ties,st.tested,st.rejected,st.discards,st.back,st.degtests,st.primitive,st.ridges,
                st.queries,st.words,st.pk_hash,st.pk_index,st.orderdots,st.implications,
                duration(start,init),duration(init,finished),duration(finished,end),st.build_ns
#ifdef PROFILE
                ,st.query_ns,st.coord_ns,st.dot_ns
#endif
            };
            for(M k:z)fprintf(stderr,",%llu",(unsigned long long)k);
            fputc('\n',stderr);
        }
    }
};
int main(int argc,char** argv){
    if(argc<3){fprintf(stderr,"frontier full|tail|one|duo|lazy|imp|adaptive file ...\n");return 2;}
    for(int i=2;i<argc;i++)try{
        auto start=Clock::now();FILE* f=fopen(argv[i],"r");require(f,"open");
        int m,n;require(fscanf(f,"%d%d",&m,&n)==2&&m>0&&n>0&&m<MAXL&&n<=MAXL-m,"m+n <= 62");
        Game g(m,n);g.read(f);fclose(f);g.solve(argv[1],argv[i],start);
    }catch(const exception& e){fprintf(stderr,"error %s: %s\n",argv[i],e.what());return 2;}
    return 0;
}
