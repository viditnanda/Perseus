# one tool, one case, in a fresh process; prints best time, peak memory growth, bars
import sys,time,json,resource,numpy as np,os
tool,nm,q,t=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); D=np.load(f'd/{nm}.npy')
if tool=='gph1' or tool=='gph2' or tool=='gphc': import gph; f=lambda:gph.ripser_parallel(D,maxdim=q,thresh=t,metric='precomputed',n_threads=1 if tool=='gph1' else 2,collapse_edges=tool=='gphc')['dgms']
elif tool=='rpy': import ripser; f=lambda:ripser.ripser(D,maxdim=q,thresh=t,distance_matrix=True)['dgms']
elif tool=='rz': import redzed_tda as rz; f=lambda:rz.rips(D,maxdim=q,threshold=t)
else:
    sys.path.insert(0,os.environ[{'new':'PERSEUS_NEW','old':'PERSEUS_OLD'}[tool[:3]]]); import perseus; kw={'coeff':2} if tool[3:].startswith('2') else {}
    if tool.endswith('x1'): kw['threads']=1
    f=lambda:perseus.rips(distances=D,maxdim=q,threshold=t,**kw)['barcode']
best=9e9; tot=0
for i in range(5):
    a=time.perf_counter(); B=f(); e=time.perf_counter()-a; best=min(best,e); tot+=e
    if tot>2.5: break
B=[np.asarray(b,float).reshape(-1,2) for b in B]; B=[b[b[:,1]-b[:,0]>2e-5*max(1e-9,b[np.isfinite(b)].max() if len(b) else 1)] for b in B]
B=[np.where(b>=1e30,np.inf,b) for b in B]
sig=[[len(b),float(np.isinf(b[:,1]).sum()),float(np.round(np.where(np.isinf(b),0,b).sum(),2))] for b in B[:q+1]]
print(json.dumps([best,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,sig]))
