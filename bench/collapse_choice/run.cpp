// usage: run part parts   (in the folder made by gen.py). Per case: seconds without collapse, seconds with collapse on demand;
// with "auto" instead of "od" in main, seconds with the collapse up front, as before 26 Dec 2026.
#include <bits/stdc++.h>
#include <unistd.h>
#include <sys/wait.h>
#define private public
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/rips_sparse.hpp"
#include "perseus/collapse.hpp"
#include "perseus/rips_components.hpp"
#undef private
using namespace perseus; double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
static RipsInput load(const std::string&f,double th){ FILE*F=fopen(("d/"+f+".bin").c_str(),"rb"); fseek(F,0,SEEK_END); size_t m=ftell(F)/4; rewind(F); std::vector<float> x(m); if(fread(x.data(),4,m,F)!=m) abort(); fclose(F); RipsInput R; R.n=(int)std::lround((1+std::sqrt(1+8.0*m))/2); R.lower.assign(x.begin(),x.end()); double e=enclosing_radius(R); R.threshold=th>0?std::min(th,e):e; return R; }
static bool OD=false;
template<class Ring> static uint64_t eng(const RipsInput&R,int k,const Ring&ring){ RipsBackend B(R,k); if(OD) B.collapse_on_demand(); auto r=B.run(ring,0,k,nullptr); uint64_t h=7; for(auto&d:r.bars){ std::sort(d.begin(),d.end(),[](auto&a,auto&b){return a.birth!=b.birth?a.birth<b.birth:a.death<b.death;}); h=h*1000003+d.size(); for(auto&x:d){ uint64_t u,v; std::memcpy(&u,&x.birth,8); std::memcpy(&v,&x.death,8); h=(h^u)*1099511628211ULL; h=(h^v)*1099511628211ULL; } } return h; }
// one phase in a child with a time limit; returns seconds, hash, collapse seconds, used, edges after
struct Out{double t,c; uint64_t h; int used; size_t e2;};
template<class Ring> static Out phase(const RipsInput&R0,int k,const Ring&ring,const char*mode,int limit){ int p[2]; if(pipe(p)) abort(); pid_t q=fork(); if(!q){ alarm(limit); Out o{1e9,0,0,0,0}; double T0=now(); int it=0; do{ RipsInput R=R0; double a=now(); double c=0; int used=0; size_t e2=0;
      if(!strcmp(mode,"od")) OD=true; else if(mode[0]!='o'||mode[1]!='f'){ CollapseStats cs; bool au=!strcmp(mode,"auto"); if(R.n>=32){ RipsInput S=edge_collapse(R,32,cs,0.02,au?0.10:0.0); if(cs.used) R.lower.swap(S.lower); used=cs.used; e2=cs.edges_after; } c=now()-a; }
      uint64_t h=eng(R,k,ring); double t=now()-a; if(t<o.t) o=Out{t,c,h,used,e2}; ++it; } while((it<2&&o.t<3)||(now()-T0<0.15&&it<15)); if(write(p[1],&o,sizeof o)!=sizeof o) _exit(1); _exit(0);} close(p[1]); Out o; ssize_t r=read(p[0],&o,sizeof o); close(p[0]); waitpid(q,0,0); if(r!=(ssize_t)sizeof o) o=Out{(double)limit,0,0,-1,0}; return o; }
int main(int c,char**v){ int me=atoi(v[1]),of=atoi(v[2]); std::ifstream in("cases.txt"); std::string l; int i=0; while(std::getline(in,l)){ if(i++%of!=me) continue; std::istringstream s(l); std::string f,fam; int k; double th,cq; s>>f>>k>>th>>cq>>fam; RipsInput R=load(f,th); double K=0; size_t E=0,cones=0; { RipsBackend B(R,k); E=B.NE; cones=B.ncone; }
   Out a=phase(R,k,GF2(),"off",25),b=phase(R,k,GF2(),"od",25); Out qa{0,0,0,0,0},qb=qa; if(false){ qa=phase(R,k,Q64(),"off",25); qb=phase(R,k,Q64(),"auto",25); }
   printf("%s %d %g %s %d %zu %zu | %.6f %.6f %.6f %d %zu %d | %.6f %.6f %d\n",f.c_str(),k,cq,fam.c_str(),R.n,E,cones,a.t,b.t,b.c,b.used,b.e2,(a.h==b.h||a.used<0||b.used<0),qa.t,qb.t,qa.h==qb.h||qa.used<0||qb.used<0); fflush(stdout); } }
