// usage: run parts-index parts limit   (in the folder made by one of the generators). Per case, over F_2 and as a certified Q run on one
// thread, in a fresh process each: best time in seconds without collapse (off), with the collapse up front (up), and with the rule of the
// engine (rule); the number of edges reduced, the number of runs (1 + reruns for candidate primes) and a hash of the barcode.
// Build: g++ -std=c++17 -O3 -pthread -I../../include run.cpp -o run.  For Perseus before 31 Dec 2026: -DMAIN and its include folder.
#include <bits/stdc++.h>
#include <unistd.h>
#include <sys/wait.h>
#define private public
#include "perseus/certify.hpp"
#include "perseus/rips_engine.hpp"
#include "perseus/collapse.hpp"
#include "perseus/rips_sparse.hpp"
#undef private
using namespace perseus; double now(){return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();}
static RipsInput load(const std::string&f,double th){ FILE*F=fopen(("d/"+f+".bin").c_str(),"rb"); fseek(F,0,SEEK_END); size_t m=ftell(F)/4; rewind(F); std::vector<float> x(m); if(fread(x.data(),4,m,F)!=m) abort(); fclose(F); RipsInput R; R.n=(int)std::lround((1+std::sqrt(1+8.0*m))/2); R.lower.assign(x.begin(),x.end()); double e=enclosing_radius(R); R.threshold=th>0?std::min(th,e):e; return R; }
static uint64_t hashb(Barcode bars){ uint64_t h=7; for(auto&d:bars){ std::sort(d.begin(),d.end(),[](auto&a,auto&b){return a.birth!=b.birth?a.birth<b.birth:a.death<b.death;}); h=h*1000003+d.size(); for(auto&x:d){ uint64_t u,v; memcpy(&u,&x.birth,8); memcpy(&v,&x.death,8); h=(h^u)*1099511628211ULL; h=(h^v)*1099511628211ULL; } } return h; }

struct Out{double t; uint64_t h; int runs; size_t e2; double rho;};
#ifdef MAIN
static const std::vector<const char*> M={"m_off","m_rule"};
#else
static const std::vector<const char*> M={"off","up","rule"};
#endif
static Out phase(const RipsInput&R0,int k,int Q,int mode,int limit){ int p[2]; if(pipe(p)) abort(); pid_t q=fork(); if(!q){ alarm(limit); Out o{}; o.t=1e9; double T0=now(); int it=0;
  do{ RipsInput R=R0; double a=now(); const std::string m=M[mode];
    if(m=="up"&&R.n>=32){ CollapseStats cs; RipsInput S=edge_collapse(R,32,cs,0.02,0.10); if(cs.used) R=S;
#ifndef MAIN
      lists_if_sparse(R);
#endif
    }
    RipsBackend B(R,k); size_t e2=0; double rho=0;
#ifdef MAIN
    if(m=="m_rule") B.collapse_on_demand();
#else
    if(m!="off"&&m!="up"){ B.collapse_if_worthwhile(); }
   
#endif
    e2=B.NE; uint64_t h; int runs=1;
    if(!Q) h=hashb(B.run(GF2(),0,k,nullptr).bars); else { CertifyOptions co; co.threads=1; auto r=certify(B,co); h=hashb(r.first.bars); for(auto&b:r.second.bad) h=h*31+std::hash<std::string>()(b.str()); runs=1+(int)r.second.candidates.size(); }
    double t=now()-a; o.t=std::min(o.t,t); o.h=h;o.runs=runs;o.e2=e2;o.rho=rho; ++it; }while((it<3&&now()-T0<2)||(now()-T0<0.08&&it<15)); if(write(p[1],&o,sizeof o)!=sizeof o) _exit(1); _exit(0);} close(p[1]); Out o{}; ssize_t r=read(p[0],&o,sizeof o); close(p[0]); int st; waitpid(q,&st,0); if(r!=(ssize_t)sizeof o){ o=Out{}; o.t=limit; o.runs=-1; } return o; }
int main(int c,char**v){ int me=atoi(v[1]),of=atoi(v[2]),lim=atoi(v[3]); std::ifstream in("cases.txt"); std::string l; int i=0; while(std::getline(in,l)){ if(i++%of!=me) continue; std::istringstream s(l); std::string f,fam; int k; double th,cq; s>>f>>k>>th>>cq>>fam; RipsInput R=load(f,th);
  for(int Q=0;Q<2;++Q) for(size_t m=0;m<M.size();++m){ Out o=phase(R,k,Q,(int)m,lim); printf("%s,%d,%g,%s,%s,%s,%d,%zu,%d,%.6f,%llx\n",f.c_str(),k,cq,fam.c_str(),Q?"Q":"F2",M[m],R.n,o.e2,o.runs,o.t,(unsigned long long)o.h); fflush(stdout); } } }
