'''Large sparse graphs in H_2 to H_4, 700 to 4,000 points, 1 Jan 2027: the other sets have none of these in H_3 and above.
python gen_large.py sparse|middle|held, in an empty folder. 'sparse' (72 cases) and 'middle' (48) were used to choose the second condition of
the rule (5 cells per edge); 'held' (77) has other shapes except O(3), and was timed once the code was frozen. Timings: results_large.csv.'''
import numpy as np, os, sys
seed,which,reps,nmax,qlo,qhi,both={'sparse':(1001,'fit',3,4000,.006,.12,False),'middle':(1002,'fit',2,2200,.09,.4,True),'held':(2027,'held',3,3200,.006,.7,False)}[sys.argv[1]]; rng=np.random.default_rng(seed); os.makedirs('d',exist_ok=True); out=open('cases.txt','w')
PD=lambda x: np.sqrt(np.maximum(0,(x*x).sum(1)[:,None]+(x*x).sum(1)[None]-2*x@x.T)); U=lambda n:rng.uniform(0,2*np.pi,n); unit=lambda x:x/np.linalg.norm(x,axis=1)[:,None]; sph=lambda n,d:unit(rng.normal(size=(n,d+1)))
def so3(n): a,b,c,d=sph(n,3).T; return np.stack([1-2*(c*c+d*d),2*(b*c-a*d),2*(b*d+a*c),2*(b*c+a*d),1-2*(b*b+d*d),2*(c*d-a*b),2*(b*d-a*c),2*(c*d+a*b),1-2*(b*b+c*c)],1)
def o3(n): return so3(n)*np.where(rng.random(n)<.5,1,-1)[:,None]
def lens(n): z=sph(n,3); a=z[:,0]+1j*z[:,1]; b=z[:,2]+1j*z[:,3]; M=np.stack([a**3,b**3,a*a*b,a*b*b,a*np.conj(b)],1); return np.c_[M.real,M.imag]
ang=lambda *t: np.hstack([np.c_[np.cos(x),np.sin(x)] for x in t])
def klein(n): a,b=U(n),U(n); return np.c_[(2+np.cos(b))*np.cos(a),(2+np.cos(b))*np.sin(a),np.sin(b)*np.cos(a/2),np.sin(b)*np.sin(a/2)]
def clus(n): c=rng.normal(size=(12,4))*4; return c[rng.integers(0,12,n)]+rng.normal(size=(n,4))
def rp2(n): x=sph(n,2); return np.einsum('ni,nj->nij',x,x).reshape(n,-1)
def gr24(n):
    o=[]
    for _ in range(n): q,_r=np.linalg.qr(rng.normal(size=(4,2))); o.append((q@q.T).ravel())
    return np.array(o)
def cp2(n): z=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3)); z/=np.linalg.norm(z,axis=1)[:,None]; M=np.einsum('ni,nj->nij',z,z.conj()).reshape(n,-1); return np.c_[M.real,M.imag]
def walk(n): return np.cumsum(rng.normal(size=(n,3)),0)
def delay(n): t=np.arange(n+60)*.11; x=np.cos(t)+.6*np.cos(1.618*t)+rng.normal(0,.03,n+60); return np.stack([x[i*7:i*7+n] for i in range(7)],1)
def rossler(n):
    p=np.array([1.,1,0]); o=[]
    for i in range(n*12+800):
        x,y,z=p; p=p+.02*np.array([-y-z,x+.2*y,.2+z*(x-5.7)])
        if i>=800 and i%12==0: o.append(p)
    return np.array(o[:n])
def geograph(n):
    from scipy.sparse.csgraph import shortest_path
    D=PD(rng.random((n,2))); D[D>1.9/np.sqrt(n)]=0; return shortest_path(D)
def pref(n):
    from scipy.sparse.csgraph import shortest_path
    A=np.zeros((n,n)); deg=np.ones(n)
    for v in range(1,n):
        for u in rng.choice(v,size=min(v,3),replace=False,p=deg[:v]/deg[:v].sum()): A[v,u]=A[u,v]=1+.1*rng.random(); deg[u]+=1; deg[v]+=1
    return shortest_path(A)
sets={'fit':dict(so3=so3,o3=o3,S2=lambda n:sph(n,2),S3=lambda n:sph(n,3),T3=lambda n:ang(U(n),U(n),U(n)),T2=lambda n:ang(U(n),U(n)),klein=klein,clus=clus,cube3=lambda n:rng.random((n,3)),cube6=lambda n:rng.random((n,6)),delay=delay,pref=pref),
 'held':dict(lens=lens,rp2=rp2,gr24=gr24,cp2=cp2,S4=lambda n:sph(n,4),S2xS1=lambda n:np.c_[sph(n,2),ang(U(n))],ball5=lambda n:sph(n,4)*rng.random(n)[:,None]**.2,walk=walk,rossler=rossler,geograph=geograph,heavy=lambda n:rng.standard_t(3,size=(n,3)),two=lambda n:np.c_[sph(n,2)*1.,(rng.random(n)<.5)*50.],o3=o3)}[which]
for nm,f in sets.items():
    for rep in range(reps):
        n=int(np.exp(rng.uniform(np.log(700),np.log(nmax)))); X=f(n); D=X if nm in('pref','geograph') else PD(X); D=np.maximum(D,D.T); np.fill_diagonal(D,0); v=D[np.tril_indices(n,-1)].astype(np.float32); v.tofile(f'd/{nm}{rep}.bin'); e=D.max(1).min()
        for k in (3,4) if both else (3,int(rng.choice([2,4]))):
            if k==4 and n>3000: k=2
            q=float(np.exp(rng.uniform(np.log(qlo),np.log(qhi)))); th=float(np.quantile(v,q))
            if th<e: out.write(f'{nm}{rep} {k} {th!r} {q:.4f} {nm}\n')
