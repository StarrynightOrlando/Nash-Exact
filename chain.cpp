// Exact Nash extreme pairs by alternating support/tightness words.
// Build: g++ -std=c++17 -O3 -march=native chain.cpp -lgmpxx -lgmp -o bin/chain
// No assumption of nondegeneracy. Primary certificate = uniform mixture;
// optional weights (one vector per player) are rechecked against input coefficients.
#include <gmpxx.h>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <limits>
#include <algorithm>
#include <chrono>
#include <vector>
#include <stdexcept>
#include <string>
#include <cstdint>
using namespace std;
using Z=mpz_class;
using M=vector<vector<unsigned long>>;
using C=chrono::steady_clock;
using Tick=C::time_point;
static long long nanos(Tick a,Tick b){return chrono::duration_cast<chrono::nanoseconds>(b-a).count();}
static void demand(bool b,const char* s){if(!b)throw runtime_error(s);}
static void exact(Z& a,const Z& b){
#ifdef AUDIT
    demand(b!=0&&mpz_divisible_p(a.get_mpz_t(),b.get_mpz_t()),"inexact division");
#endif
    mpz_divexact(a.get_mpz_t(),a.get_mpz_t(),b.get_mpz_t());
}
struct Profile {vector<Z> x;Z height,sum;};
struct System {
    vector<Z> table;
    vector<int> columns;
    uint64_t solved=0,rankdef=0,invalid=0;
    bool solve(const M& payoff, const vector<unsigned char>& used,const vector<unsigned char>& tight,
               int own,int opp, Profile& v){
        int m=int(payoff.size()),n=int(payoff[0].size());
        columns.clear();
        for(int j=0;j<n;j++)if(used[own+j])columns.push_back(j);
        int k=int(columns.size());if(!k)return false;
        int nr=0;for(int i=0;i<m;i++)nr+=tight[opp+i];
        if(nr<k)return false;
        ++solved;
        size_t stride=k+1;
        if(table.size()<stride*nr)table.resize(stride*nr);
        auto at=[&](int i,int j)->Z&{return table[i*stride+j];};
        int r=0;
        for(int i=0;i<m;i++)if(tight[opp+i]){
            for(int j=0;j<k;j++)at(r,j)=payoff[i][columns[j]];
            at(r,k)=1;++r;
        }
        // Rectangular fraction-free elimination. Later verification checks every row again.
        Z pivot=1,s,t;
        for(int j=0;j<k;j++){
            int h=j;
            while(h<nr&&!at(h,j))++h;
            if(h==nr){++rankdef;return false;}
            if(h!=j)for(int col=j;col<=k;col++)swap(at(h,col),at(j,col));
            for(int i=j+1;i<nr;i++)for(int col=j+1;col<=k;col++){
                auto& w=at(i,col);
                mpz_mul(w.get_mpz_t(),w.get_mpz_t(),at(j,j).get_mpz_t());
                mpz_submul(w.get_mpz_t(),at(i,j).get_mpz_t(),at(j,col).get_mpz_t());
                if(j)exact(w,pivot);
            }
            pivot=at(j,j);
        }
        v.height=abs(pivot);v.sum=0;v.x.resize(n);
        for(auto& u:v.x)u=0;
        for(int i=k-1;i>=0;i--){
            s=at(i,k)*v.height;
            for(int j=i+1;j<k;j++)mpz_submul(s.get_mpz_t(),at(i,j).get_mpz_t(),v.x[columns[j]].get_mpz_t());
            exact(s,at(i,i));if(s<=0){++invalid;return false;}
            v.x[columns[i]]=s;v.sum+=s;
        }
        for(int i=0;i<m;i++){
            s=v.height;
            for(int j:columns)mpz_submul_ui(s.get_mpz_t(),v.x[j].get_mpz_t(),payoff[i][j]);
            if(s<0||(!s)!=bool(tight[opp+i])){++invalid;return false;}
        }
        return true;
    }
};
static void emit(int who,const Profile& v){
    printf("%d",who);mpq_class y;
    for(size_t j=0;j<=v.x.size();j++){
        const Z& x=j==v.x.size()?v.height:v.x[j];
        if(!x){fputs(" 0",stdout);continue;}
        y.get_num()=x;y.get_den()=v.sum;y.canonicalize();
        putchar(' ');mpq_out_str(stdout,10,y.get_mpq_t());
    }
    putchar('\n');
}
struct Chain {
    M A,Bt;
    int m,n,N;
    vector<int> suc,indeg;
    vector<unsigned char> used,tight,absent;
    struct Part { vector<int> order;bool cycle=false; };
    vector<Part> parts;
    int cycles=0,paths=0;
    Z estimate=1;
    uint64_t visits=0,outputs=0,rankcut=0;
    Profile X,Y;System P,Q;
    long long printns=0;
    vector<Z> wa,wb;
    void read(const char* path){
        ifstream f(path);demand(bool(f>>m>>n)&&m>0&&n>0&&m<=100000&&n<=100000&&int64_t(m)*n<=100000000,"dimensions");
        N=m+n;A.assign(m,vector<unsigned long>(n));Bt.assign(n,vector<unsigned long>(m));
        for(int k=0;k<2;k++)for(int i=0;i<m;i++)for(int j=0;j<n;j++){
            long long x;demand(bool(f>>x)&&x>0&&x<=2147483647,"positive 31-bit entries required");
            (k?Bt[j][i]:A[i][j])=static_cast<unsigned long>(x);
        }
        string spare;demand(!(f>>spare),"extra data");
        suc.assign(N,-1);indeg.assign(N,0);absent.assign(N,0);used.assign(N,0);tight.assign(N,0);
        wa.assign(m,1);wb.assign(n,1);
        if(const char* weights=getenv("CHAIN_WEIGHTS")){
            ifstream g(weights);
            for(auto p:{&wa,&wb})for(auto& x:*p)demand(bool(g>>x)&&x>=0,"weights");
            demand(!(g>>spare),"trailing weights");
        }
    }
    void certify(const M& Mx,int start,int target,const vector<Z>& w){
        size_t k=Mx.size(),d=Mx[0].size();vector<Z> avg(d);Z z=0;
        for(size_t i=0;i<k;i++){
            z+=w[i];for(size_t j=0;j<d;j++)mpz_addmul_ui(avg[j].get_mpz_t(),w[i].get_mpz_t(),Mx[i][j]);
        }
        demand(z>0,"empty mixture");
        for(size_t i=0;i<k;i++){
            int u=-1;
            for(size_t j=0;j<d;j++)if(z*Mx[i][j]>=avg[j]){
                if(u!=-1){u=-2;break;}u=target+int(j);
            }
            if(u==-1)absent[start+i]=1;
            else if(u>=0&&!indeg[u]){suc[start+i]=u;indeg[u]=1;}
        }
    }
    void decompose(){
        certify(A,0,m,wa);certify(Bt,m,0,wb);
        vector<unsigned char> seen(N,0);
        for(int phase=0;phase<=1;phase++)for(int i=0;i<N;i++)if(!seen[i]&&indeg[i]==phase){
            parts.emplace_back();auto& c=parts.back();
            int j=i;
            while(j>=0&&!seen[j]){c.order.push_back(j);seen[j]=1;j=suc[j];}
            demand(j<0||j==i,"arc decomposition");
            c.cycle=(j==i);
            if(c.cycle){estimate*=2;cycles++;}
            else{estimate*=static_cast<unsigned long>(2*c.order.size()+1);paths++;}
        }
        if(const char* val=getenv("CHAIN_LIMIT")){
            Z lim(val);demand(lim>0&&estimate<=lim,"user word limit");
        }
    }
    // A word has 0...01...1 on p_i,t_i,p_{i+1},t_{i+1}... .
    // p_i means positive own probability, t_i means the opposing payoff bound is tight.
    void visit(int p,int nr,int nc,int tr,int tc){
        if(p==int(parts.size())){
            ++visits;
            if(nr==0||nc==0||tc<nr||tr<nc){++rankcut;return;}
            if(!P.solve(Bt,used,tight,0,m,X)||!Q.solve(A,used,tight,m,0,Y))return;
            ++outputs;
            auto time=C::now();emit(2,Y);emit(1,X);printns+=nanos(time,C::now());return;
        }
        const auto& g=parts[p];const int h=int(g.order.size());
        for(int split=0;split<=2*h;split+=(g.cycle?2*h:1)){
            int r=nr,c=nc,a=tr,b=tc;bool ok=true;
            for(int j=0;j<h;j++){
                int t=g.order[j];
                used[t]=2*j>=split;tight[t]=2*j+1>=split;
                if(absent[t]&&tight[t]){ok=false;break;}
                if(t<m){r+=used[t];a+=tight[t];}else{c+=used[t];b+=tight[t];}
            }
            if(ok)visit(p+1,r,c,a,b);
        }
    }
    void run(const char* path){
        auto t=C::now();read(path);auto r=C::now();decompose();auto s=C::now();
        visit(0,0,0,0,0);auto e=C::now();
        demand(outputs>0,"no output");
        printf("*Number of equilibria found: %llu\n",(unsigned long long)outputs);
        if(getenv("STATS"))fprintf(stderr,"%s,%d,%d,%d,%d,%s,%llu,%llu,%llu,%llu,%llu,%lld,%lld,%lld,%lld\n",
            path,m,n,cycles,paths,estimate.get_str().c_str(),(unsigned long long)visits,(unsigned long long)rankcut,
            (unsigned long long)P.solved,(unsigned long long)Q.solved,(unsigned long long)outputs,
            nanos(t,r),nanos(r,s),nanos(s,e)-printns,printns);
    }
};
int main(int argc,char** argv){
    if(argc<2){fprintf(stderr,"usage: chain file ...\n");return 2;}
    for(int i=1;i<argc;i++)try{Chain g;g.run(argv[i]);}
    catch(const exception& e){fprintf(stderr,"%s: %s\n",argv[i],e.what());return 2;}
    return 0;
}
