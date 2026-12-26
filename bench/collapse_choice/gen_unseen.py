'''236 cases made after the rule was fixed; nothing was tuned on them. Run in an empty folder.'''
import os
src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gen.py')).read().split("F=[('S1'")[0].replace('987654','31415926'); exec(src)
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

def genus2(n):
    X=tor(3*n); Y=np.r_[X[:n][X[:n,0]<2.2],(-X[n:2*n]+[4.4,0,0])[(-X[n:2*n]+[4.4,0,0])[:,0]>2.2]]; return Y[rng.permutation(len(Y))[:n]]
def link(n): t=U(n); q=rng.random(n)<.5; return np.where(q[:,None],np.c_[np.cos(t),np.sin(t),0*t],np.c_[1+np.cos(t),0*t,np.sin(t)])+rng.normal(0,.04,(n,3))
def bouquet(n): t=U(n); i=rng.integers(0,4,n); r=np.abs(np.cos(t)); Z=np.zeros((n,4)); Z[np.arange(n),i]=np.cos(t); Z[np.arange(n),(i+1)%4]=np.sin(t); return Z
def solenoid(n): t=rng.uniform(0,16*np.pi,n); return np.c_[(2+.6*np.cos(t/4))*np.cos(t),(2+.6*np.cos(t/4))*np.sin(t),.6*np.sin(t/4)]
def ell(n): return sph(n,3)*[1,2,3,4]
def discs(n): c=rng.random((9,2))*6; r=np.sqrt(rng.random(n)); a=U(n); return c[rng.integers(0,9,n)]+np.c_[r*np.cos(a),r*np.sin(a)]
def henon(n):
    x,y=.1,.1;o=[]
    for i in range(n+100): x,y=1-1.4*x*x+y,.3*x; o.append((x,y))
    return np.array(o[100:])
def walk(n): return np.cumsum(rng.normal(size=(n,3)),0)
def walk2(n): return np.cumsum(rng.normal(size=(n,20)),0)
def quasi(n): t=np.sort(rng.uniform(0,300,n)); return np.stack([np.cos(t),np.sin(t),np.cos(np.sqrt(2)*t),np.sin(np.sqrt(2)*t)],1)
def dtwlike(n): t=np.linspace(0,1,40); a,b=rng.random(n),rng.random(n); return np.sin(2*np.pi*(np.outer(1+a,t)+b[:,None]))
def cat(n): return PD(rng.integers(0,3,(n,10)).astype(float),metric='hamming')*10
def lp(n): D=PD(rng.random((n,4)),metric='minkowski',p=.5); return D
def ball(n): x=sph(n,5); return x*rng.random((n,1))**(1/6)
F=[('genus2',P(genus2)),('link',P(link)),('bouquet',P(bouquet)),('solenoid',P(solenoid)),('ell',P(ell)),('discs',P(discs)),('henon',P(henon)),('walk3',P(walk)),('walk20',P(walk2)),('quasi',P(quasi)),('sines',P(dtwlike)),('cat',cat),('lhalf',lp),('ball6',P(ball)),('c5',P(lambda n:rng.random((n,5)))),('c9',P(lambda n:rng.random((n,9)))),('S3',P(lambda n:sph(n,3)))]
for nm,f in F:
    put('z%s_120'%nm,f(120),(2,),(0,.25),nm); put('z%s_350'%nm,f(350),(2,),(0,.1),nm); put('z%s_1200'%nm,f(1200),(2,),(.02,.1),nm)
    if nm not in('S3','cat'): put('z%s_1201'%nm,f(1201),(2,),(0,),nm)
    put('z%s_h110'%nm,f(110),(3,),(0,.2),nm); put('z%s_h700'%nm,f(700),(3,),(.05,),nm); put('z%s_i48'%nm,f(48),(4,5,7),(0,),nm); put('z%s_i200'%nm,f(200),(4,),(.15,),nm)
open('cases.txt','w').write(''.join(f"{a} {k} {t!r} {c} {f}\n" for a,k,t,c,f in cases)); print(len(cases),'new cases')
