'''Inputs for run.cpp: 748 cases (cases.txt) on synthetic and real data. The real data need a clone of
https://github.com/n-otter/PH-roadmap in $ROADMAP (without it they are skipped). Run in an empty folder.'''
import numpy as np, subprocess, io, json, os
os.makedirs('d', exist_ok=True)
from scipy.sparse.csgraph import shortest_path
from sklearn import datasets
from sklearn.metrics.pairwise import pairwise_distances as PD
rng=np.random.default_rng(987654)
cases=[]
def lower(D): return np.asarray(D)[np.tril_indices(len(D),-1)].astype(np.float32)
def put(name,D,ks,cuts,fam):
    D=np.asarray(D,float); D=np.maximum(D,D.T); n=len(D); lower(D).tofile(f'd/{name}.bin'); enc=D.max(1).min(); v=lower(D); v=v[np.isfinite(v)]
    for k in ks:
        for c in cuts:
            th=0 if c==0 else float(np.quantile(v,c))
            if c and th>=enc: continue
            cases.append((name,k,th,c,fam))
def sph(n,d): x=rng.normal(size=(n,d+1)); return x/np.linalg.norm(x,axis=1)[:,None]
def tor(n): a,b=rng.uniform(0,2*np.pi,(2,n)); return np.c_[(2+np.cos(a))*np.cos(b),(2+np.cos(a))*np.sin(b),np.sin(a)]
def cliff(n): a,b=rng.uniform(0,2*np.pi,(2,n)); return np.c_[np.cos(a),np.sin(a),np.cos(b),np.sin(b)]
def swiss(n): t=1.5*np.pi*(1+2*rng.random(n)); return np.c_[t*np.cos(t),21*rng.random(n),t*np.sin(t)]
def loops(n): a=rng.uniform(0,2*np.pi,n); c=rng.integers(0,3,n)*2.5; return np.c_[np.cos(a)+c,np.sin(a)]+rng.normal(0,.1,(n,2))
def clus(n,d): c=rng.normal(size=(6,d))*8; return c[rng.integers(0,6,n)]+rng.normal(size=(n,d))
def delay(n):
    t=np.arange(n+40)*.15; x=np.sin(t)+np.sin(np.sqrt(3)*t)+rng.normal(0,.05,n+40); return np.stack([x[i*10:i*10+n] for i in range(4)],1)
def lorenz(n):
    p=np.array([1.,1,1]); o=[]
    for i in range(n*12+500):
        x,y,z=p; p=p+.008*np.array([10*(y-x),x*(28-z)-y,x*y-8/3*z])
        if i>=500 and i%12==0: o.append(p)
    return np.array(o[:n])
def so3(n): q=sph(n,3); a,b,c,d=q.T; return np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],1)
def noise(n): M=np.triu(rng.random((n,n)),1); return M+M.T
def corr(n): D=1-np.corrcoef(rng.normal(size=(n,40))); np.fill_diagonal(D,0); return np.maximum(D,0)
def corrs(n): L=rng.normal(size=(n,5)); D=1-np.corrcoef(L@rng.normal(size=(5,80))+rng.normal(size=(n,80))); np.fill_diagonal(D,0); return np.maximum(D,0)
def pathm(A):
    D=shortest_path(A,directed=False); f=np.isfinite(D); D[~f]=2*D[f].max(); return D
def wt(n,E): A=np.zeros((n,n)); 
def graph(n,kind):
    A=np.zeros((n,n))
    if kind=='er': E=[(i,j) for i in range(n) for j in range(i) if rng.random()<5/n]
    if kind=='tree': E=[(i,rng.integers(0,i)) for i in range(1,n)]
    if kind=='small': E=[(i,(i+s)%n) for i in range(n) for s in (1,2,3)]+[tuple(rng.integers(0,n,2)) for _ in range(n//5)]
    if kind=='pa':
        E=[(1,0)]; 
        for i in range(2,n): E+= [(i,E[rng.integers(len(E))][rng.integers(2)]) for _ in range(3)]
    if kind=='geo': X=rng.random((n,2)); D=PD(X); E=[(i,j) for i in range(n) for j in range(i) if D[i,j]<1.8/np.sqrt(n)]
    if kind=='grid': m=int(n**.5); E=[(i*m+j,i*m+j+1) for i in range(m) for j in range(m-1)]+[(i*m+j,i*m+m+j) for i in range(m-1) for j in range(m)]
    for i,j in E:
        if i!=j: A[i,j]=A[j,i]=rng.random()+.1
    m=max(max(e) for e in E)+1; return pathm(A[:m,:m])
F=[('S1',lambda n:PD(sph(n,1))),('S2',lambda n:PD(sph(n,2))),('S3',lambda n:PD(sph(n,3))),('S5',lambda n:PD(sph(n,5))),('torus',lambda n:PD(tor(n))),('cliff',lambda n:PD(cliff(n))),('so3',lambda n:PD(so3(n))),
 ('swiss',lambda n:PD(swiss(n))),('loops',lambda n:PD(loops(n))),('clus3',lambda n:PD(clus(n,3))),('clus20',lambda n:PD(clus(n,20))),('delay',lambda n:PD(delay(n))),('lorenz',lambda n:PD(lorenz(n))),
 ('c2',lambda n:PD(rng.random((n,2)))),('c4',lambda n:PD(rng.random((n,4)))),('c8',lambda n:PD(rng.random((n,8)))),('g3',lambda n:PD(rng.normal(size=(n,3)))),('g30',lambda n:PD(rng.normal(size=(n,30)))),
 ('l1c5',lambda n:PD(rng.random((n,5)),metric='manhattan')),('linf',lambda n:PD(rng.random((n,3)),metric='chebyshev')),('ham',lambda n:PD(rng.integers(0,2,(n,14)),metric='manhattan')),('lattice',lambda n:PD(np.array([(i,j,k) for i in range(20) for j in range(6) for k in range(4)],float)[:n]+rng.normal(0,.02,(n,3)))),
 ('corrs',corrs)]+[('gr_'+k,(lambda k:lambda n:graph(n,k))(k)) for k in ('er','tree','small','pa','geo','grid')]
for nm,f in F:
    for n in (60,150,400): put(f'{nm}_{n}',f(n),(2,),(0,.03,.1,.3),nm)
    put(f'{nm}_1000',f(1000 if nm not in('lattice',) else 480),(2,),(.01,.05),nm)
    for n in (40,120): put(f'{nm}_h{n}',f(n),(3,),(0,.2),nm)
    put(f'{nm}_h400',f(400),(3,),(.05,),nm); put(f'{nm}_i50',f(50),(4,),(0,.3),nm); put(f'{nm}_j30',f(30),(5,),(0,),nm)
for nm,f in (('noise',noise),('corr',corr)):
    for n in (40,80,120): put(f'{nm}_{n}',f(n),(2,),(0,.3),nm)
    put(f'{nm}_h35',f(35),(3,),(0,.3),nm); put(f'{nm}_h60',f(60),(3,),(.3,),nm)
# real
for nm,X in (('iris',datasets.load_iris().data),('wine',datasets.load_wine().data),('cancer',datasets.load_breast_cancer().data),('digits',datasets.load_digits().data[:600]),('diabetes',datasets.load_diabetes().data)):
    X=(X-X.mean(0))/np.where(X.std(0)>0,X.std(0),1); put('r_'+nm,PD(X),(2,),(0,.05,.2),'real'); put('r_'+nm+'_s',PD(X[rng.permutation(len(X))[:120]]),(3,),(0,.2),'real')
R=os.environ.get('ROADMAP','')
fs=[] if not R else subprocess.run(['git','-C',R,'ls-tree','-r','--name-only','HEAD'],capture_output=True,text=True).stdout.split('\n')
for f in fs:
    b=f.split('/')[-1]
    if 'distmat/' in f and b.endswith('.txt') and 'dipha' not in f and not b.startswith(('dragon','random_point')) or 'HIV' in b:
        D=np.loadtxt(io.BytesIO(subprocess.run(['git','-C',R,'cat-file','blob','HEAD:'+f],capture_output=True).stdout))
        if 'HIV' in b: D=PD(D)
        nm='p_'+''.join(ch for ch in b[:46] if ch.isalnum()); nm+=str(len([c for c in cases if c[0].startswith(nm)]))
        put(nm,D,(2,),(0,.05,.2),'roadmap'); 
        if len(D)<450: put(nm+'h',D,(3,),(.1,),'roadmap')
json.dump(cases,open('cases.json','w')); open('cases.txt','w').write(''.join(f"{a} {k} {t!r} {c} {f}\n" for a,k,t,c,f in cases)); print(len(cases),len({c[0] for c in cases}),'files'); print(sorted({c[0] for c in cases if c[4] in('real','roadmap')}))
