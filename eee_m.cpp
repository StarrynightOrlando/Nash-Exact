// Independent EEE-m implementation (Avis et al. 2010, Algorithm 5).
// Standard probability/payoff-slack dictionaries, common determinant denominator.
// Bland tie-breaking when minimizing a forced slack. Extra reduced-face bases for degeneracy.
// No discovery of competitor arcs, in order to retain a separate EEE-m control.
#include <gmpxx.h>
#include <algorithm>
#include <vector>
#include <set>
#include <string>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <numeric>
using namespace std;
using Z=mpz_class;
using Q=mpq_class;
using M=vector<vector<unsigned long>>;
using C=chrono::steady_clock;
using Tick=C::time_point;
static long long nanos(Tick a,Tick b){return chrono::duration_cast<chrono::nanoseconds>(b-a).count();}
static void demand(bool ok,const char* s){if(!ok)throw runtime_error(s);}
static void exact(Z& x,const Z& y){
#ifdef AUDIT
    demand(y>0&&mpz_divisible_p(x.get_mpz_t(),y.get_mpz_t()),"dictionary denominator");
#endif
    mpz_divexact(x.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
struct Stats{
    unsigned long long nodes=0,pivots=0,forced=0,bases=0,candidate=0,out=0,shortcuts=0;
    long long printns=0;
};
struct Point {vector<Z> x;Z d;};
struct Dict {
    int labels,cols;
    vector<int> freeLabels;
    vector<Z> cell;
    Z d=1;
    Z& at(int i,int j){return cell[size_t(i)*cols+j];}
    const Z& at(int i,int j)const{return cell[size_t(i)*cols+j];}
    Dict(const M& rows,int base,int pay):labels(int(rows.size()+rows[0].size())),cols(int(rows[0].size())+1),
                cell(size_t(labels)*cols){
        int best=0;
        for(int i=1;i<int(rows.size());i++)if(rows[i][0]>rows[best][0])best=i;
        at(base,0)=1;
        for(int j=1;j<cols-1;j++){
            freeLabels.push_back(base+j);at(base,j)=-1;at(base+j,j)=1;
        }
        freeLabels.push_back(pay+best);
        for(int i=0;i<int(rows.size());i++){
            Z delta=Z(rows[best][0])-rows[i][0];
            at(pay+i,0)=delta;
            for(int j=1;j<cols-1;j++)at(pay+i,j)=Z(rows[best][j])-rows[i][j]-delta;
            at(pay+i,cols-1)=1;
        }
    }
    void pivot(int leave,int j,Stats& st){
        // z_i=(b_i + A_i u)/d.  Replace u_j by z_leave.
        ++st.pivots;Z p=-at(leave,j),mult;
        demand(p>0,"pivot");
        for(int i=0;i<labels;i++)if(i!=leave){
            mult=at(i,j);
            for(int c=0;c<cols;c++)if(c!=j){
                Z& a=at(i,c);
                if(!a&&(!mult||!at(leave,c)))continue;
                mpz_mul(a.get_mpz_t(),a.get_mpz_t(),p.get_mpz_t());
                mpz_addmul(a.get_mpz_t(),at(leave,c).get_mpz_t(),mult.get_mpz_t());
                exact(a,d);
            }
            at(i,j)=-mult;
        }
        for(int c=0;c<cols;c++)if(c!=j)at(leave,c)=0;
        at(leave,j)=p;d=p;freeLabels[j-1]=leave;
#ifdef AUDIT
        for(int i=0;i<labels;i++)demand(at(i,0)>=0,"lost feasibility");
        for(int l=1;l<cols;l++)for(int k=0;k<cols;k++)
            demand(at(freeLabels[l-1],k)==(k==l?d:Z(0)),"nonbasic identity");
#endif
    }
    void omit(int j){
        // The nonbasic variable u_j is now set equal to zero.
        int last=cols-1;
        for(int i=0;i<labels;i++)for(int k=0;k<last;k++){
            size_t dst=size_t(i)*last+k,src=size_t(i)*cols+(k<j?k:k+1);
            if(src!=dst)cell[dst]=move(cell[src]);
        }
        freeLabels.erase(freeLabels.begin()+(j-1));--cols;cell.resize(size_t(labels)*cols);
    }
    bool force(int h,Stats& st){
        ++st.forced;
        while(at(h,0)>0){
            int j=0;
            for(int k=1;k<cols;k++)if(at(h,k)<0&&(!j||freeLabels[k-1]<freeLabels[j-1]))j=k;
            if(!j)return false;   // minimal value is positive
            int q=-1;
            for(int i=0;i<labels;i++)if(at(i,j)<0){
                // smallest ratio b_i/(-A_ij); rows increase by label
                if(q<0||at(i,0)*at(q,j)>at(q,0)*at(i,j))q=i;
            }
            demand(q>=0,"unbounded nonnegative slack");pivot(q,j,st);
        }
        demand(at(h,0)==0,"minimum");
        for(int j=1;j<cols;j++)if(at(h,j)<0){pivot(h,j,st);omit(j);return true;}
        // All coefficients are nonnegative, so each positive one must vanish.
        for(int j=cols-1;j>0;j--)if(at(h,j)>0)omit(j);
        return true;
    }
    Point point()const{
        Point p;p.d=d;p.x.resize(labels);
        for(int i=0;i<labels;i++)p.x[i]=at(i,0);
        return p;
    }
    bool basis(const vector<int>& ids,Point& p,Stats& st)const{
        ++st.bases;int n=cols-1;
        vector<vector<Q>> rows(n,vector<Q>(n+1));
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++)rows[i][j]=at(ids[i],j+1);
            rows[i][n]=-at(ids[i],0);
        }
        for(int j=0;j<n;j++){
            int h=j;while(h<n&&!rows[h][j])++h;if(h==n)return false;
            if(j!=h)swap(rows[j],rows[h]);
            Q t=rows[j][j];
            for(int k=j;k<=n;k++)rows[j][k]/=t;
            for(int i=0;i<n;i++)if(i!=j&&rows[i][j]){
                t=rows[i][j];for(int k=j;k<=n;k++)rows[i][k]-=t*rows[j][k];
            }
        }
        vector<Q> y(labels);p.d=1;p.x.resize(labels);
        for(int i=0;i<labels;i++){
            y[i]=at(i,0);
            for(int j=0;j<n;j++)y[i]+=at(i,j+1)*rows[j][n];
            y[i]/=d;if(y[i]<0)return false;
            mpz_lcm(p.d.get_mpz_t(),p.d.get_mpz_t(),y[i].get_den_mpz_t());
        }
        for(int i=0;i<labels;i++)p.x[i]=y[i].get_num()*(p.d/y[i].get_den());
        return true;
    }
    vector<Point> vertices(Stats& st)const{
        if(cols==1)return {point()};
        vector<int> pool;
        for(int i=0;i<labels;i++)for(int j=1;j<cols;j++)if(at(i,j)!=0){pool.push_back(i);break;}
        vector<int> ids;vector<Point> out;set<vector<Z>> seen;
        auto rec=[&](auto&& self,int start)->void{
            if(int(ids.size())==cols-1){
                Point p;
                if(basis(ids,p,st)&&seen.insert(p.x).second)out.push_back(move(p));
                return;
            }
            for(int k=start;k+cols-1-int(ids.size())<=int(pool.size());k++){
                ids.push_back(pool[k]);self(self,k+1);ids.pop_back();
            }
        };
        rec(rec,0);demand(!out.empty(),"empty reduced face");return out;
    }
};

static void print_side(int who,const Point& p,int base,int pay,const M& rows){
    int n=int(rows[0].size());
    Z z=p.x[pay];
    for(int j=0;j<n;j++)mpz_addmul_ui(z.get_mpz_t(),p.x[base+j].get_mpz_t(),rows[0][j]);
    Q q;printf("%d",who);
    for(int j=0;j<=n;j++){
        const Z& x=j==n?z:p.x[base+j];
        if(!x){fputs(" 0",stdout);continue;}
        q.get_num()=x;q.get_den()=p.d;q.canonicalize();
        putchar(' ');mpq_out_str(stdout,10,q.get_mpq_t());
    }
    putchar('\n');
}
struct Game{
    M A,B;
    int m,n,N;
    Stats st;
    vector<unsigned char> used;
    set<vector<Q>> dup;
    void read(const char* path){
        ifstream f(path);demand(bool(f>>m>>n)&&m>0&&n>0&&m+n<=1000,"dimensions");
        N=m+n;A.assign(m,vector<unsigned long>(n));B.assign(n,vector<unsigned long>(m));
        for(int k=0;k<2;k++)for(int i=0;i<m;i++)for(int j=0;j<n;j++){
            long long z;demand(bool(f>>z)&&z>0&&z<=2147483647,"positive 31-bit integers required");
            (k?B[j][i]:A[i][j])=static_cast<unsigned long>(z);
        }
        string spare;demand(!(f>>spare),"extra data");used.assign(N,0);
    }
    void output(const Point& p,const Point& q){
        ++st.candidate;bool extra=false;
        for(int i=0;i<N;i++){
            demand(!p.x[i]||!q.x[i],"uncovered label");
            if(!p.x[i]&&!q.x[i])extra=true;
        }
        // With disjoint tight sets, the only path to this pair is forced by its labels.
        if(extra){
            vector<Q> k(N);
            for(int i=0;i<N;i++){
                auto& v=i<m?p:q;k[i]=Q(v.x[i],v.d);k[i].canonicalize();
            }
            if(!dup.insert(k).second)return;
        }
        ++st.out;auto t=C::now();print_side(2,q,m,0,A);print_side(1,p,0,m,B);st.printns+=nanos(t,C::now());
    }
    void visit(const Dict& p,const Dict& q,int a,int b){
        ++st.nodes;
        if(a+b==N){
            auto X=p.vertices(st),Y=q.vertices(st);
            for(auto& u:X)for(auto& v:Y)output(u,v);
            return;
        }
        int h=-1;Z best=-1,prod;
        // Largest complementarity discrepancy, smallest unassigned label on equality.
        for(int j=0;j<N;j++)if(!used[j]){
            prod=p.at(j,0)*q.at(j,0);
            if(prod>best){h=j;best=prod;}
        }
        demand(h>=0,"remaining labels");
        used[h]=1;
        if(a<m){
            if(p.cols==1){++st.shortcuts;if(!p.at(h,0))visit(p,q,a+1,b);}
            else{Dict r=p;if(r.force(h,st))visit(r,q,a+1,b);}
        }
        if(b<n){
            if(q.cols==1){++st.shortcuts;if(!q.at(h,0))visit(p,q,a,b+1);}
            else{Dict r=q;if(r.force(h,st))visit(p,r,a,b+1);}
        }
        used[h]=0;
    }
    void run(const char* path){
        auto t=C::now();read(path);auto r=C::now();
        Dict p(B,0,m),q(A,m,0);visit(p,q,0,0);
        auto e=C::now();demand(st.out,"no output");
        printf("*Number of equilibria found: %llu\n",st.out);
        if(getenv("STATS"))fprintf(stderr,"%s,%d,%d,%llu,%llu,%llu,%llu,%llu,%llu,%llu,%lld,%lld,%lld\n",
              path,m,n,st.nodes,st.pivots,st.forced,st.bases,st.candidate,st.out,st.shortcuts,
              nanos(t,r),nanos(r,e)-st.printns,st.printns);
    }
};
int main(int argc,char** argv){
    if(argc<2){fprintf(stderr,"usage: eee file ...\n");return 2;}
    for(int i=1;i<argc;i++)try{Game g;g.run(argv[i]);}
    catch(const exception& e){fprintf(stderr,"%s: %s\n",argv[i],e.what());return 2;}
    return 0;
}
