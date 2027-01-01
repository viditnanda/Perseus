'''A third set, made on 31 Dec 2026 after the engine fixes and with the rule "collapse first iff rho > 3" fixed beforehand; nothing was tuned on it. Run in an empty folder.'''
import os
H=os.environ.get('CC',os.path.dirname(os.path.abspath(__file__)))
src=open(os.path.join(H,'gen.py')).read().split("F=[('S1'")[0].replace('987654','271828182'); exec(src)
U=lambda n:rng.uniform(0,2*np.pi,n)
unit=lambda x:x/np.linalg.norm(x,axis=1)[:,None]
def eight(n): t=U(n); return np.c_[np.sin(t),np.sin(t)*np.cos(t)]+rng.normal(0,.04,(n,2))
def helix(n): t=rng.uniform(0,8*np.pi,n); return np.c_[np.cos(t),np.sin(t),.15*t]+rng.normal(0,.05,(n,3))
def genus2(n):
    X=tor(n); X[:,0]+=np.where(rng.random(n)<.5,-2.6,2.6); return X
def cp1xs1(n): return np.c_[sph(n,2),np.cos(t:=U(n)),np.sin(t)]
def lens(n):                                         # L(3,1) by invariant quadratic and cubic monomials
    z=unit(rng.normal(size=(n,4))); a=z[:,0]+1j*z[:,1]; b=z[:,2]+1j*z[:,3]; M=np.stack([a**3,b**3,a*a*b,a*b*b,a*np.conj(b)],1); return np.c_[M.real,M.imag]
def ball(n,d): return unit(rng.normal(size=(n,d)))*rng.random(n)[:,None]**(1/d)
def shell(n): return unit(rng.normal(size=(n,5)))*rng.uniform(.8,1.2,n)[:,None]
def walk(n): return np.cumsum(rng.normal(size=(n,3)),0)
def gaitlike(n): t=np.arange(n)*.21; return np.c_[np.sin(t),np.sin(2*t+.4),np.cos(t)*np.sin(.031*t),.3*np.cos(3*t)]+rng.normal(0,.04,(n,4))
def lattice(n): m=int(round(n**(1/3))); return np.indices([m]*3).reshape(3,-1).T+rng.normal(0,.02,(m**3,3))
def mixture(n): return np.vstack([ball(n//2,3),sph(n-n//2,2)*3])
def blocks(n):
    g=rng.integers(0,5,n); D=np.where(g[:,None]==g[None],.3,.8)+.2*rng.random((n,n)); D=np.triu(D,1); return D+D.T
def edit(n):
    w=rng.integers(0,4,(n,24)); return (w[:,None]!=w[None]).mean(-1)
def powerlaw(n): D=np.triu(rng.random((n,n))**3,1); return D+D.T
def pref(n):                                          # shortest paths in a preferential attachment graph
    A=np.zeros((n,n)); deg=np.ones(n)
    for v in range(1,n):
        for u in rng.choice(v,size=min(v,3),replace=False,p=deg[:v]/deg[:v].sum()): A[v,u]=A[u,v]=1+.1*rng.random(); deg[u]+=1; deg[v]+=1
    return shortest_path(A)
def arcorr(n):
    X=rng.normal(size=(n,80))
    for j in range(1,80): X[:,j]+=.7*X[:,j-1]
    return np.sqrt(np.maximum(0,2*(1-np.corrcoef(X))))
P=dict(eight=eight,helix=helix,genus2=genus2,cp1xs1=cp1xs1,lens=lens,ball3=lambda n:ball(n,3),ball8=lambda n:ball(n,8),shell=shell,walk=walk,gait=gaitlike,lattice=lattice,mixture=mixture)
M=dict(blocks=blocks,edit=edit,powerlaw=powerlaw,pref=pref,arcorr=arcorr)
for nm,f in P.items():
    for n,ks,cu in ((80,(2,3),(0,.2)),(250,(2,),(0,.1)),(600,(2,),(0,.05)),(1500,(2,),(.03,)),(140,(3,),(0,.1)),(55,(4,5),(0,)),(42,(6,),(0,)),(500,(3,),(.03,))): X=f(n); put(f'{nm}_{n}',PD(X),ks,cu,nm)
for nm,f in M.items():
    for n,ks,cu in ((60,(2,3),(0,.3)),(130,(2,),(0,.2)),(500,(2,),(.05,)),(1200,(2,),(.02,)),(45,(4,),(0,)),(40,(5,),(0,))): put(f'{nm}_{n}',f(n),ks,cu,nm)
open('cases.txt','w').write(''.join(f"{a} {k} {t!r} {c} {f}\n" for a,k,t,c,f in cases)); print(len(cases),'cases')
