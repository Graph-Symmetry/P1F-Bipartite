// canon n < squares (letters) : canonical form of atomic squares under paratopism, one line each
#include <cstdio>
#include <cstdlib>
#include <string>
#include <iostream>
using namespace std;
int main(int c,char**v){int n=atoi(v[1]);string s;int P[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
 while(cin>>s){string best;for(auto&p:P){int M[16][16],I[16][16];for(int r=0;r<n;r++)for(int k=0;k<n;k++){int t[3]={r,k,s[r*n+k]-65},u[3];for(int i=0;i<3;i++)u[p[i]]=t[i];M[u[0]][u[1]]=u[2];I[u[0]][u[2]]=u[1];}
  for(int a=0;a<n;a++)for(int b=0;b<n;b++)if(a!=b){int y[32];y[0]=0;for(int i=1;i<2*n;i++)y[i]=I[a][M[b][y[i-1]]];
   for(int o=0;o<n;o++){int sy[16];for(int i=0;i<n;i++)sy[M[a][y[o+i]]]=i;string q(n*n,'A');for(int r=0;r<n;r++){int h=sy[M[r][y[o]]];for(int i=0;i<n;i++)q[h*n+i]=char(65+sy[M[r][y[o+i]]]);}if(best.empty()||q<best)best=q;}}}
  puts(best.c_str());}}
