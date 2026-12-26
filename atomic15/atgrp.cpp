// Atomic Latin squares of order n invariant under a given group G of autoparatopisms (roles may be exchanged).
// atgrp file.grp search out.txt [i P SD] | est D sec seed [out.txt]      (P1F=1: only the row cycles; NOBAN=1: all Latin squares, no cycle condition)
// file.grp: n, number of generators of G, generators, number of generators of the centraliser, generators.
// Generator: roles p0 p1 p2, then 3 permutations q0 q1 q2 of 0..n-1; triple t -> u with u[p_i] = q_i[t_i].
// Option = G-orbit of triples; item = G-orbit of pairs (row,col), (row,sym), (col,sym). Exact cover, smallest item first,
// orbital branching with the stabiliser of the chosen options in the centraliser (random generators; fewer generators = only less pruning).
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <set>
#include <string>
#include <random>
#include <algorithm>
#include <chrono>
#include <intrin.h>
using namespace std; typedef unsigned long long u64; typedef vector<int> V;
const int MW=54,MN=15; int n,W,no,ni; bool noban;int NV=3;
struct G3{int p[3];int q[3][MN];};
int T(int a,int b,int c){return (a*n+b)*n+c;}
int app(const G3&g,int t){int x[3]={t/(n*n),t/n%n,t%n},u[3];for(int i=0;i<3;i++)u[g.p[i]]=g.q[i][x[i]];return T(u[0],u[1],u[2]);}
vector<G3> gg,cg; vector<V> tri; int opt[3375]; struct B{u64 w[MW];}; vector<B> comp,item;
signed char L[3][3][MN][MN]; // L[a][b][x][y] = value in the third role of the triple with x in role a, y in role b; -1 free
void put(int t,bool on){int x[3]={t/(n*n),t/n%n,t%n};for(int a=0;a<3;a++)for(int b=0;b<3;b++)if(a!=b)L[a][b][x[a]][x[b]]=on?x[3-a-b]:-1;}
bool ban(int t,B&al){ // cycles through t for all pairs of lines; false: short cycle. Removes options that would close a short one
  int x[3]={t/(n*n),t/n%n,t%n};
  for(int a=0;a<NV;a++){int b=(a+1)%3,c=(a+2)%3,r=x[a];
    for(int r2=0;r2<n;r2++)if(r2!=r){int e=1,who[2]={r2,r},k=0;int s=x[c],cc=x[b];bool cyc=false;
      // walk from the c-end
      int cur=s,role=c,line;for(;;){line=who[k];int o=role==c?b:c;int y=L[a][role][line][cur];if(y<0)break;e++;cur=y;role=o;k^=1;if(cur==x[b]&&role==b&&k==1){cyc=true;break;}}
      if(cyc){if(e+0<2*n)return false;continue;}
      int end1=cur,ro1=role,ln1=line; cur=cc;role=b;k=0;
      for(;;){line=who[k];int o=role==c?b:c;int y=L[a][role][line][cur];if(y<0)break;e++;cur=y;role=o;k^=1;}
      if(ro1!=role&&ln1==line&&e+1<2*n){int z[3];z[a]=line;z[ro1]=end1;z[role]=cur;int o=opt[T(z[0],z[1],z[2])];if(o>=0)al.w[o>>6]&=~(1ull<<(o&63));}
    }}
  return true;}
u64 nodes,sols; set<string> cls; FILE*fo; int I0,P0=1,SD=-1; u64 cnt; chrono::steady_clock::time_point t0; mt19937_64 rng(1);
double el(){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();}
bool place(int o,B&al){for(int t:tri[o])put(t,1);for(int w=0;w<W;w++)al.w[w]&=comp[o].w[w];return noban||ban(tri[o][0],al);}
void unplace(int o){for(int t:tri[o])put(t,0);}
void sol(){sols++;string s;for(int r=0;r<n;r++)for(int c=0;c<n;c++)s+=char('A'+L[0][1][r][c]);if(fo){fprintf(fo,"%s\n",s.c_str());fflush(fo);}}
typedef vector<V> Gen;
// classes of options under the group of gens; id = smallest member
void orb(const Gen&g,V&id){id.assign(no,-1);V q;for(int i=0;i<no;i++)if(id[i]<0){id[i]=i;q.assign(1,i);while(q.size()){int x=q.back();q.pop_back();for(auto&h:g)if(id[h[x]]<0){id[h[x]]=i;q.push_back(h[x]);}}}}
Gen stab(const Gen&g,int r){ // random stabiliser elements of option r
  Gen R;if(g.empty())return R;bool fx=true;for(auto&h:g)if(h[r]!=r)fx=false;if(fx)return g;mt19937_64 rng(r*1000003ull+g.size());V from(no,-1),q(1,r);vector<V> tr(no);V idn(no);for(int i=0;i<no;i++)idn[i]=i;tr[r]=idn;from[r]=0;
  for(size_t i=0;i<q.size();i++)for(auto&h:g){int y=h[q[i]];if(from[y]<0){from[y]=0;tr[y].resize(no);for(int j=0;j<no;j++)tr[y][j]=h[tr[q[i]][j]];q.push_back(y);}}
  Gen pool=g;while(pool.size()<12)pool.push_back(g[rng()%g.size()]);V acc=idn;auto step=[&](){int a=rng()%pool.size(),b;do b=rng()%pool.size();while(b==a);V z(no);for(int j=0;j<no;j++)z[j]=pool[b][pool[a][j]];pool[a]=z;for(int j=0;j<no;j++)acc[j]=z[acc[j]];};
  for(int i=0;i<60;i++)step();
  set<V> S;for(int i=0;i<24;i++){step();const V&t=tr[acc[r]];V inv(no),z(no);for(int j=0;j<no;j++)inv[t[j]]=j;for(int j=0;j<no;j++)z[j]=inv[acc[j]];if(z!=idn)S.insert(z);}
  R.assign(S.begin(),S.end());return R;}
struct Br{int o;B al;};
// returns item or -1 (dead) or -2 (complete); br = branches
int choose(const B&al,const B&done,const Gen&g,vector<Br>&br){
  int best=1<<30,bi=-2,bc=0;V id;bool sy=!g.empty();if(sy)orb(g,id);
  for(int i=0;i<ni;i++){if(done.w[i>>6]>>(i&63)&1)continue;int c=0;for(int w=0;w<W;w++)c+=(int)__popcnt64(al.w[w]&item[i].w[w]);if(!c)return -1;
    int k=c;if(sy){V s;for(int w=0;w<W;w++)for(u64 m=al.w[w]&item[i].w[w];m;m&=m-1)s.push_back(id[w*64+(int)_tzcnt_u64(m)]);sort(s.begin(),s.end());k=int(unique(s.begin(),s.end())-s.begin());}
    if(k<best||(k==best&&c<bc)){best=k;bc=c;bi=i;if(!sy&&c==1)break;}}
  if(bi<0)return bi;
  B a=al;V seen;for(int w=0;w<W;w++)for(u64 m=al.w[w]&item[bi].w[w];m;m&=m-1){int o=w*64+(int)_tzcnt_u64(m);
    if(sy){if(find(seen.begin(),seen.end(),id[o])!=seen.end())continue;seen.push_back(id[o]);}
    br.push_back({o,a});if(sy){for(int j=0;j<no;j++)if(id[j]==id[o])a.w[j>>6]&=~(1ull<<(j&63));}}
  return bi;}
vector<V> itOf; // items covered by an option
void mark(B&d,int o){for(int i:itOf[o])d.w[i>>6]|=1ull<<(i&63);}
void rec(int d,const B&al,const B&done,const Gen&g){
  if(d==SD&&(int)(cnt++%P0)!=I0)return; if(d>=SD||I0==0)nodes++;
  vector<Br> br;int r=choose(al,done,g,br);if(r==-1)return;if(r==-2){if(d>=SD||I0==0)sol();return;}
  for(auto&b:br){B a=b.al;if(place(b.o,a)){B dn=done;mark(dn,b.o);rec(d+1,a,dn,stab(g,b.o));}unplace(b.o);}}
int main(int c,char**v){
  FILE*f=fopen(v[1],"r");if(!f)return 1;noban=getenv("NOBAN")!=0;if(getenv("P1F"))NV=1;auto rd=[&](){int x;if(fscanf(f,"%d",&x)!=1)exit(9);return x;};n=rd();
  for(auto*g:{&gg,&cg}){int k=rd();while(k--){G3 x;for(int&i:x.p)i=rd();for(auto&q:x.q)for(int j=0;j<n;j++)q[j]=rd();g->push_back(x);}}
  int N=n*n*n;memset(L,-1,sizeof L);memset(opt,-1,sizeof opt);vector<char> seen(N);
  for(int t=0;t<N;t++)if(!seen[t]){V q(1,t);seen[t]=1;for(size_t i=0;i<q.size();i++)for(auto&g:gg){int y=app(g,q[i]);if(!seen[y])seen[y]=1,q.push_back(y);}
    bool ok=true;for(int a:q)for(int b:q)if(a!=b){int m=(a/(n*n)==b/(n*n))+(a/n%n==b/n%n)+(a%n==b%n);if(m>1)ok=false;}
    if(ok){for(int a:q)opt[a]=(int)tri.size();tri.push_back(q);}}
  no=(int)tri.size();W=(no+63)/64;if(W>MW)return 2;
  // items
  vector<int> pid(3*n*n,-1);auto pr=[&](int t,int k){int x[3]={t/(n*n),t/n%n,t%n};int a=k==2?1:0,b=k==0?1:2;return k*n*n+x[a]*n+x[b];};
  {V uf(3*n*n);for(int i=0;i<3*n*n;i++)uf[i]=i;auto fd=[&](int x){while(uf[x]!=x)x=uf[x]=uf[uf[x]];return x;};
   for(int t=0;t<N;t++)for(auto&g:gg){int y=app(g,t);for(int k=0;k<3;k++){int a=k==2?1:0,b=k==0?1:2,pa=g.p[a],pb=g.p[b];int s=pa+pb,k2=s==1?0:s==2?1:2;uf[fd(pr(t,k))]=fd(pr(y,k2));}}
   for(int i=0;i<3*n*n;i++){int r=fd(i);if(pid[r]<0)pid[r]=ni++;pid[i]=pid[r];}}
  if(ni>MW*64)return 3;item.assign(ni,B{});itOf.resize(no);vector<vector<int>> opsOf(3*n*n);
  for(int o=0;o<no;o++){set<int> S;for(int t:tri[o])for(int k=0;k<3;k++){S.insert(pid[pr(t,k)]);opsOf[pr(t,k)].push_back(o);}itOf[o].assign(S.begin(),S.end());for(int i:S)item[i].w[o>>6]|=1ull<<(o&63);}
  B all{};comp.resize(no);for(int o=0;o<no;o++){B b{};for(int j=0;j<no;j++)b.w[j>>6]|=1ull<<(j&63);for(int t:tri[o])for(int k=0;k<3;k++)for(int j:opsOf[pr(t,k)])b.w[j>>6]&=~(1ull<<(j&63));comp[o]=b;}
  for(int o=0;o<no;o++){B b;for(auto&w:b.w)w=~0ull;if(place(o,b))all.w[o>>6]|=1ull<<(o&63);unplace(o);}
  Gen g;for(auto&x:cg){V p(no);for(int o=0;o<no;o++){int y=opt[app(x,tri[o][0])];if(y<0){puts("centraliser generator is wrong");return 4;}p[o]=y;for(int t:tri[o])if(opt[app(x,t)]!=y){puts("generator does not normalise G");return 5;}}g.push_back(p);}
  B z{};t0=chrono::steady_clock::now();
  if(!strcmp(v[2],"est")){if(c>6)fo=fopen(v[6],"w");int D=atoi(v[3]);double sec=atof(v[4]);rng.seed(atoi(v[5]));double S=0,S2=0,WS=0,TT=0;u64 CN=0;u64 pr=0; // random descent to depth D, below it full count
    vector<int> st;while(el()<sec&&(pr<3||true)){B al=all,dn=z;Gen h=g;double w=1,tot=1;st.clear();int d=0;for(;;){
        if(d==D){SD=-1;I0=0;P0=1;nodes=0;u64 s0=sols;double tt=el();rec(0,al,dn,h);tot+=w*(double)(nodes-1);CN+=nodes;TT+=el()-tt;if(sols>s0)WS+=w*(double)(sols-s0);break;}
        vector<Br> br;int r=choose(al,dn,h,br);if(r==-2)WS+=w,sol();if(r<0)break;w*=(double)br.size();tot+=w;auto&b=br[rng()%br.size()];al=b.al;bool ok=place(b.o,al);st.push_back(b.o);if(!ok)break;mark(dn,b.o);h=stab(h,b.o);d++;}
      while(st.size())unplace(st.back()),st.pop_back();S+=tot;S2+=tot*tot;pr++;}
    double m=S/pr;printf("%s: options %d, items %d, probes %llu, nodes %.2e +- %.1e, solutions seen %llu, estimated %.2e\n",v[1],no,ni,pr,m,sqrt(max(0.,S2/pr-m*m)/pr),sols,WS/pr);if(CN)printf("   depth %d: subtrees %llu nodes, %.0f nodes/s\n",D,CN,CN/TT);return 0;}
  fo=fopen(v[3],"w");if(c>6){I0=atoi(v[4]);P0=atoi(v[5]);SD=atoi(v[6]);}
  rec(0,all,z,g);printf("%s part %d/%d: options %d, nodes %llu, solutions %llu, %.1f s\n",v[1],I0,P0,no,nodes,sols,el());}
