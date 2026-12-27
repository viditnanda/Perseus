'''A second set of 294 cases, on other shapes than gen.py. Used to correct the rule, so it counts as fitted. Needs $ROADMAP. Run in an empty folder.'''
import os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gen.py')).read().split("F=[('S1'")[0].replace('987654','20270101'); exec(src)
U=lambda n:rng.uniform(0,2*np.pi,n)
def klein(n): u,v=U(n),U(n); return np.c_[(2+np.cos(v))*np.cos(u),(2+np.cos(v))*np.sin(u),np.sin(v)*np.cos(u/2),np.sin(v)*np.sin(u/2)]
def rp2(n): x,y,z=sph(n,2).T; return np.c_[x*y,x*z,y*y-z*z,2*y*z]
def trefoil(n): t=U(n); return np.c_[np.sin(t)+2*np.sin(2*t),np.cos(t)-2*np.cos(2*t),-np.sin(3*t)]+rng.normal(0,.08,(n,3))
def mobius(n): u=U(n);v=rng.uniform(-.5,.5,n); return np.c_[(1+v*np.cos(u/2))*np.cos(u),(1+v*np.cos(u/2))*np.sin(u),v*np.sin(u/2)]
def t3(n): a,b,c=U(n),U(n),U(n); return np.c_[np.cos(a),np.sin(a),np.cos(b),np.sin(b),np.cos(c),np.sin(c)]
def annuli(n): a=U(n); r=rng.choice([1,2,3],n)+rng.normal(0,.05,n); return np.c_[r*np.cos(a),r*np.sin(a)]
def rossler(n):
    p=np.array([1.,1,1]);o=[]
    for i in range(n*10+2000):
        x,y,z=p;p=p+.02*np.array([-y-z,x+.2*y,.2+z*(x-5.7)])
        if i>=2000 and i%10==0:o.append(p)
    return np.array(o[:n])
def delay2(n): t=np.arange(n+60)*.11; x=np.cos(t)+.6*np.cos(1.618*t)+rng.normal(0,.03,n+60); return np.stack([x[i*7:i*7+n] for i in range(7)],1)
def heavy(n): return rng.standard_t(2,size=(n,4))
def geo(X): D=np.arccos(np.clip(X@X.T,-1,1)); np.fill_diagonal(D,0); return D
def hyp(n): r=rng.uniform(0,5,n);a=U(n); c=np.cosh(r)[:,None]*np.cosh(r)-np.sinh(r)[:,None]*np.sinh(r)*np.cos(a[:,None]-a); D=np.arccosh(np.maximum(c,1)); np.fill_diagonal(D,0); return D
def ultra(n):
    D=np.zeros((n,n)); b=rng.integers(0,2,(n,9))
    for d in range(9): D=np.maximum(D,(b[:,None,d]!=b[None,:,d])*(9-d))
    D=D+sym(rng.random((n,n))*.5); np.fill_diagonal(D,0); return D
sym=lambda M:np.triu(M,1)+np.triu(M,1).T
def kendall(n):
    P=np.array([rng.permutation(7) for _ in range(n)]); I=[(i,j) for i in range(7) for j in range(i)]; S=np.stack([P[:,i]<P[:,j] for i,j in I],1); return PD(S.astype(float),metric='manhattan')
def mutate(n):
    b=[rng.integers(0,4,60)]
    for i in range(n-1): x=b[rng.integers(0,len(b))].copy(); q=rng.integers(0,60,3); x[q]=rng.integers(0,4,3); b.append(x)
    b=np.array(b); return (b[:,None]!=b[None]).sum(-1).astype(float)
def lowrank(n): X=rng.normal(size=(n,3))@rng.normal(size=(3,50))+.3*rng.normal(size=(n,50)); return PD(X,metric='cosine')
def jitgrid(n): m=int(n**.5); G=np.array([(i,j) for i in range(m) for j in range(m)],float); return PD(G+rng.normal(0,.1,G.shape))
P=lambda f:(lambda n:PD(f(n)))
F=[('klein',P(klein)),('rp2',P(rp2)),('trefoil',P(trefoil)),('mobius',P(mobius)),('t3',P(t3)),('annuli',P(annuli)),('rossler',P(rossler)),('delay7',P(delay2)),('student',P(heavy)),('S2geo',lambda n:geo(sph(n,2))),('S4geo',lambda n:geo(sph(n,4))),('hyp',hyp),('ultra',ultra),('kendall',kendall),('mutate',mutate),('lowrank',lowrank),('jitgrid',jitgrid),('c12',lambda n:PD(rng.random((n,12)))),('c6l1',lambda n:PD(rng.random((n,6)),metric='manhattan'))]
for nm,f in F:
    put('y%s_100'%nm,f(100),(2,),(0,.2),nm); put('y%s_300'%nm,f(300),(2,),(0,.08),nm); put('y%s_800'%nm,f(800),(2,),(.02,.12),nm); put('y%s_1600'%nm,f(1600),(2,),(.03,),nm)
    put('y%s_h90'%nm,f(90),(3,),(0,.15),nm); put('y%s_h500'%nm,f(500),(3,),(.06,),nm); put('y%s_i45'%nm,f(45),(4,6),(0,.4),nm); put('y%s_i150'%nm,f(150),(4,),(.2,),nm)
dr=np.loadtxt(io.BytesIO(subprocess.run(['git','-C',os.environ['ROADMAP'],'cat-file','blob','HEAD:data_sets/roadmap_datasets_point_cloud/dragon_vrip.ply.txt_2000_.txt'],capture_output=True).stdout))
put('ydragon1000',PD(dr[rng.permutation(2000)[:1000]]),(2,),(0,.05,.2),'dragon'); put('ydragon300',PD(dr[rng.permutation(2000)[:300]]),(3,),(0,.2),'dragon')
X=datasets.load_digits().data; put('ydig',PD(X[900:1300]),(2,),(0,.1),'digits'); put('ydigc',PD(X[1300:1420],metric='cosine'),(3,),(0,.3),'digits')
open('cases.txt','w').write(''.join(f"{a} {k} {t!r} {c} {f}\n" for a,k,t,c,f in cases)); print(len(cases),'new cases')
