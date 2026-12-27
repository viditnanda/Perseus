'''Rips persistence raced in process: distance matrix in memory, a fresh process per tool and case, best of up to 5 runs. Run mk.py first.
usage: race.py group tools seconds out.jsonl [inputs]      group: readme | extra | all
tools: new2 newQ (Perseus in $PERSEUS_NEW, F_2 and certified over Q), old2 oldQ ($PERSEUS_OLD), rz (redzed-tda 0.1.1), rpy (ripser.py 0.7.1),
gph1 gph2 gphc (giotto-ph 0.2.4 on 1 and 2 threads, and with edge collapse; $GIOTTO_PYTHON has it). DIFFER on o3_* over Q is 2-torsion.'''
import json,os,subprocess,sys,time
C=json.load(open('cases.json')); grp=sys.argv[1]; tools=sys.argv[2].split(','); lim=float(sys.argv[3]); only=set(sys.argv[5].split(',')) if len(sys.argv)>5 else None
out=open(sys.argv[4],'a')
for nm,q,t,g in C:
    if grp!='all' and g!=grp or only and nm not in only: continue
    row={}
    for T in tools:
        py=os.environ.get('GIOTTO_PYTHON','python3') if T.startswith('gph') else 'python3'
        try: p=subprocess.run([py,'w.py',T,nm,str(q),repr(t)],capture_output=True,text=True,timeout=lim); row[T]=json.loads(p.stdout) if p.returncode==0 else ['fail '+p.stderr[-120:],0,None]
        except subprocess.TimeoutExpired: row[T]=[None,0,None]
    ref=next((v[2] for v in row.values() if v[2]),None); bad=[T for T,v in row.items() if v[2] and any(a[:2]!=b[:2] or abs(a[2]-b[2])>.02+1e-4*abs(b[2]) for a,b in zip(v[2],ref))]
    print(f'{nm} H{q}'.ljust(17),' '.join(f"{T} {('>%g'%lim if v[0] is None else v[0] if isinstance(v[0],str) else '%.3f'%v[0])}" for T,v in row.items()),('DIFFER '+str({T:row[T][2] for T in bad}) + str(ref)) if bad else '',flush=True); out.write(json.dumps([nm,q,t,g,row])+'\n'); out.flush()
