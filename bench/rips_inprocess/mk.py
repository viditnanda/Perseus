'''Inputs of the in-process Rips race, written to ./d and ./cases.json. $RIPS_INPUTS: a folder with two files of github.com/n-otter/PH-roadmap
(random_point_cloud_50_16_.txt_distmat.txt, random_point_cloud_1000_8_.txt) and, as float32 lower triangles, sphere_3_192.bin, o3_1024.bin, o3_4096.bin
(github.com/Ripser/ripser), and from PH-roadmap dragon.bin (dragon_vrip.ply.txt_2000_.txt_distmat.txt), fractal_pc.bin (distances of the points in
fractal_9_5_2_random_edge_list.txt_0.19795_point_cloud.txt) and fractal.bin (fractal_9_5_2_random_edge_list.txt_0.19795_distmat.txt).'''
import numpy as np, glob, os
from scipy.spatial.distance import pdist, squareform
S=os.environ['RIPS_INPUTS']+'/'; r=np.random.default_rng(2712); C=[]
def low(f): a=np.fromfile(S+f+'.bin',np.float32).astype(float); n=int(round((1+(1+8*len(a))**.5)/2)); D=np.zeros((n,n)); D[np.tril_indices(n,-1)]=a; return D+D.T
def put(nm,D,dims,thr=None,grp='extra'):
    D=np.asarray(D,np.float32).astype(float); D=np.maximum(D,D.T); np.fill_diagonal(D,0); np.save(f'd/{nm}.npy',D); D[np.tril_indices(len(D),-1)].astype(np.float32).tofile(f'd/{nm}.bin'); t=float(D.max(1).min()) if thr is None else thr
    for q in dims: C.append((nm,q,t,grp))
pd=lambda X:squareform(pdist(X)); sph=lambda n,d,s=0:(lambda x:x/np.linalg.norm(x,axis=1)[:,None])(r.normal(size=(n,d)))+s*r.normal(size=(n,d))
D50=np.loadtxt(S+'random_point_cloud_50_16_.txt_distmat.txt'); assert D50.shape==(50,50)
X8=np.loadtxt(S+'random_point_cloud_1000_8_.txt'); print(X8.shape)
put('sphere192',low('sphere_3_192'),(2,),grp='readme'); put('o3_1024',low('o3_1024'),(3,),1.8,'readme'); put('o3_4096',low('o3_4096'),(1,3),1.4,'readme'); put('random16',D50,(1,7),grp='readme'); put('fractal',low('fractal_pc'),(1,2),grp='readme'); put('dragon',low('dragon'),(1,),grp='readme')
g=np.random.default_rng(180); D=g.random((180,180)); D=np.triu(D,1); put('randdist180',D+D.T,(1,),grp='readme')
def rm(n): D=np.triu(r.random((n,n)),1); return D+D.T
put('randdist450',rm(450),(1,)); put('randdist1000',rm(1000),(1,)); put('randdist100',rm(100),(2,))
put('roadmap1000_8',pd(X8),(1,)); put('fractal_w',low('fractal'),(1,2)); put('dragon_low',low('dragon'),(2,),.03)
put('S2_1000',pd(sph(1000,3)),(1,)); put('S2_400',pd(sph(400,3)),(2,)); put('S2_4000',pd(sph(4000,3)),(1,)); put('S3_120',pd(sph(120,4)),(3,)); put('S2noise_1500',pd(sph(1500,3,.1)),(1,))
a,b=r.uniform(0,2*np.pi,(2,3000)); T=np.c_[np.cos(a),np.sin(a),np.cos(b),np.sin(b)]; put('torus3000',pd(T),(1,)); put('torus400',pd(T[:400]),(2,))
def delay(n,k=3,tau=10): t=np.arange(n+k*tau); x=np.sin(.15*t)+np.sin(3**.5*.15*t)+.05*r.normal(size=len(t)); return pd(np.c_[tuple(x[i*tau:n+i*tau] for i in range(k+1))])
put('delay1500',delay(1500),(1,2)); put('delay4000',delay(4000),(1,))
put('cube3_3000',pd(r.random((3000,3))),(1,)); put('cube3_500',pd(r.random((500,3))),(2,)); put('cube10_1000',pd(r.random((1000,10))),(1,)); put('cube10_150',pd(r.random((150,10))),(2,)); put('cube16_40',pd(r.random((40,16))),(5,))
Y=np.vstack([sph(300,3)+[6*i,0,0] for i in range(5)]); put('clusters1500',pd(Y),(1,2),.9)
Z=r.normal(size=(400,60))+2*r.normal(size=(400,1))@np.ones((1,60)); put('corr400',np.sqrt(np.maximum(0,2*(1-np.corrcoef(Z)))),(1,)); put('corr120',np.sqrt(np.maximum(0,2*(1-np.corrcoef(Z[:120])))),(2,))
A=np.ones((800,800))*9.; 
for i in range(800):
    for j in r.integers(0,800,3): A[i,j]=A[j,i]=1
np.fill_diagonal(A,0); from scipy.sparse.csgraph import shortest_path; A[A>8]=0; H=shortest_path(A,unweighted=True); H[np.isinf(H)]=30; put('graph800',H,(1,)); put('graph250',H[:250,:250],(2,))
put('S2_8000',pd(sph(8000,3)),(1,),.5)
import json; json.dump(C,open('cases.json','w')); print(len(C),'cases')
