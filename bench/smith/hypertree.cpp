#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; const u P=2147483647;
u pw(u a,u e){u r=1;for(;e;e>>=1,a=a*a%P)if(e&1)r=r*a%P;return r;}
int main(int c,char**v){int n=atoi(v[1]);mt19937_64 g(atoi(v[2]));vector<vector<int>>E(n,vector<int>(n,-1));int N=0;for(int a=1;a<n;a++)for(int b=a+1;b<n;b++)E[a][b]=N++;
 vector<array<int,3>>T;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int d=b+1;d<n;d++)T.push_back({a,b,d});shuffle(T.begin(),T.end(),g);
 vector<vector<unsigned>>pv(N);vector<u>x(N);int got=0;
 for(auto&t:T){fill(x.begin(),x.end(),0);auto s=[&](int a,int b,u z){if(E[a][b]>=0)x[E[a][b]]=z;};s(t[1],t[2],1);s(t[0],t[2],P-1);s(t[0],t[1],1);
  for(int i=0;i<N;i++){if(!x[i])continue;if(pv[i].empty()){u k=pw(x[i],P-2);pv[i].resize(N);for(int j=i;j<N;j++)pv[i][j]=x[j]*k%P;got++;printf("%d %d %d\n",t[0],t[1],t[2]);break;}
   u k=P-x[i];auto&q=pv[i];for(int j=i;j<N;j++){u y=x[j]+k*q[j];y=(y&P)+(y>>31);x[j]=y>=P?y-P:y;}}
  if(got==N)break;}}
