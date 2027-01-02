'''286 held-out cases, made on 31 Dec 2026 with the code frozen: sizes, degrees and cut-offs are drawn at random, not chosen. Of the 18
kinds of data three (Klein bottle, flat 3-torus, Roessler attractor) also occur in gen_unseen.py. The first scoring decided between two
rules for the change to one pass, fixed beforehand; the engine was changed after it and scored again. Run in an empty folder.'''
import os
H=os.environ.get('CC',os.path.dirname(os.path.abspath(__file__)))
src=open(os.path.join(H,'gen.py')).read().split('def sph(')[0].replace('987654','161803398'); exec(src)
U=lambda n:rng.uniform(0,2*np.pi,n)
unit=lambda x:x/np.linalg.norm(x,axis=1)[:,None]
def klein(n): a,b=U(n),U(n); return np.c_[(2+np.cos(b))*np.cos(a),(2+np.cos(b))*np.sin(a),np.sin(b)*np.cos(a/2),np.sin(b)*np.sin(a/2)]
def rp3(n): q=unit(rng.normal(size=(n,4))); i,j=np.triu_indices(4); return (q[:,i]*q[:,j])*np.where(i==j,1,2**.5)
def gr24(n):
    o=[]
    for _ in range(n): Q,_r=np.linalg.qr(rng.normal(size=(4,2))); o.append((Q@Q.T).ravel())
    return np.array(o)
def s4(n): return unit(rng.normal(size=(n,5)))
def torus3(n): return np.hstack([np.c_[np.cos(t),np.sin(t)] for t in (U(n),U(n),U(n))])
def rose(n): t=U(n); return np.c_[np.cos(5*t)*np.cos(t),np.cos(5*t)*np.sin(t)]+rng.normal(0,.02,(n,2))
def rossler(n):
    p=np.array([1.,1,0]); o=[]
    for i in range(n*15+800):
        x,y,z=p; p=p+.02*np.array([-y-z,x+.2*y,.2+z*(x-5.7)])
        if i>=800 and i%15==0: o.append(p)
    return np.array(o[:n])
def gasket(n):
    V=np.array([[0,0,0],[1,0,0],[.5,.9,0],[.5,.3,.8]]); p=V[0]; o=[]
    for i in range(n+30): p=(p+V[rng.integers(4)])/2; o.append(p)
    return np.array(o[30:])
def heavy(n): return rng.standard_t(2,size=(n,4))
def film(n): return np.c_[rng.random((n,2))*4,rng.normal(0,.05,n)]
def swarm(n): c=rng.normal(size=(n//25+1,3))*3; return c[rng.integers(0,len(c),n)]+rng.normal(size=(n,3))*rng.uniform(.05,.8,(n,1))
def hyper(n):
    r=np.arccosh(1+(np.cosh(6)-1)*rng.random(n)); t=U(n); return np.arccosh(np.maximum(1,np.cosh(r)[:,None]*np.cosh(r)-np.sinh(r)[:,None]*np.sinh(r)*np.cos(t[:,None]-t)))
def tree(n):
    A=np.zeros((n,n))
    for v in range(1,n): u=rng.integers(max(0,v-12),v); A[u,v]=A[v,u]=rng.random()+.1
    D=shortest_path(A); E=np.triu(rng.random((n,n)),1)*.4; return D+E+E.T
def torusgraph(n):
    m=int(round(n**.5)); N=m*m; A=np.zeros((N,N))
    for i in range(m):
        for j in range(m):
            for q in (((i+1)%m)*m+j,i*m+(j+1)%m): A[i*m+j,q]=A[q,i*m+j]=1+.3*rng.random()
    return shortest_path(A)
def evolve(n):
    S=[rng.integers(0,4,300)]
    while len(S)<n: s=S[rng.integers(len(S))].copy(); h=rng.random(300)<.03; s[h]=rng.integers(0,4,h.sum()); S.append(s)
    S=np.array(S); return np.array([(S!=s).mean(1) for s in S])
def text(n): X=rng.poisson(rng.gamma(.15,1,size=(n,200))*1.0)+1e-3*rng.random((n,200)); X=unit(X); return np.sqrt(np.maximum(0,1-X@X.T))
def roads(n):
    X=rng.random((n,2)); D=PD(X); I=np.argsort(D,1)[:,1:6]; A=np.zeros((n,n))
    for i in range(n): A[i,I[i]]=D[i,I[i]]
    A=np.maximum(A,A.T); S=shortest_path(A); f=np.isfinite(S); S[~f]=2*S[f].max(); return S
def ultra(n): 
    x=np.sort(rng.random(n)); g=rng.random(n); D=np.zeros((n,n))
    for i in range(n): D[i,i+1:]=np.maximum.accumulate(g[i+1:])
    E=np.triu(rng.random((n,n)),1)*.2; D=np.triu(D,1)+E; return D+D.T
P=dict(klein=klein,rp3=rp3,gr24=gr24,s4=s4,torus3=torus3,rose=rose,rossler=rossler,gasket=gasket,heavy=heavy,film=film,swarm=swarm)
M=dict(hyper=hyper,tree=tree,torusgraph=torusgraph,evolve=evolve,text=text,roads=roads,ultra=ultra)
R={2:(60,900),3:(45,260),4:(35,95),5:(32,60),6:(32,48)}
for nm,f in list(P.items())+list(M.items()):
    for rep in range(16):
        k=int(rng.choice([2,3,4,5,6],p=[.45,.25,.12,.1,.08])); a,b=R[k]; n=int(round(np.exp(rng.uniform(np.log(a),np.log(b))))); cut=0 if rng.random()<.5 else float(np.round(np.exp(rng.uniform(np.log(.02),np.log(.4))),3))
        X=f(n); put(f'{nm}_{rep}_{n}',PD(X) if nm in P else X,(k,),(cut,),nm)
open('cases.txt','w').write(''.join(f"{a} {k} {t!r} {c} {f}\n" for a,k,t,c,f in cases)); print(len(cases),'cases')
