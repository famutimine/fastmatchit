"""One isolated trial. Directory names and labels are supplied by run.py."""
import os,sys,time,json,hashlib,gc,platform
from pathlib import Path
from importlib.metadata import version
from time import perf_counter as clock
import numpy as np, pandas as pd, psutil
from big_data import simulate_big,checksum,FORMULA
from threadpoolctl import threadpool_info
nt,key,lib,tag=sys.argv[1:]
nt=int(nt)
n=nt*11
out=Path(tag)
proc=psutil.Process()
r=dict(treated=nt,method=key,library=lib,python=platform.python_version(),
       versions={k:version(k) for k in ['numpy','pandas','scipy','polars','numba','fastmatchit','match-stream','hdfe-stream','pyarrow']})
assert r['versions']['fastmatchit']=='0.1.11' and r['versions']['match-stream']=='0.1.0'
def put(stage):
 r['stage']=stage
 out.with_suffix('.json').write_text(json.dumps(r,indent=1,allow_nan=False))
def digest(a):return hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()
def col(c):
 a=d[c]
 return a.cat.codes.to_numpy() if isinstance(a.dtype,pd.CategoricalDtype) else a.to_numpy()
t=clock()
if lib=='fm':
 import fastmatchit as fm
else:
 import polars as pl, match_stream as ms
 assert pl.thread_pool_size()==1
r['import_s']=clock()-t
t=clock()
d=simulate_big(nt,10*nt)
r['generate_s']=clock()-t
r['sha256']=checksum(d)
if nt==2000000:assert r['sha256']=='666aaa24575991e6f3403e6892b04222c6e68f896e00d3d94cdd6b61444f9f54'
put('input')
ps=np.load(out.parent/'ps.npy')
reference=json.loads((out.parent/'scores.json').read_text())
assert reference['data']==r['sha256'] and digest(ps)==reference['scores']
r['common_score']=reference['scores']
xs=['x'+str(i) for i in range(1,17)]
def features():
 for c in xs+['b1','b2']:yield c,col(c)
 for c,k in [('cat1',4),('cat2',3)]:
  for i in range(k):yield c+'L'+str(i),(col(c)==i).astype('int8')
t=clock()
if lib=='fm':
 kw={'nn':{},'cal':dict(caliper=.1),'two':dict(ratio=2),'reuse':dict(replace=True),
     'exact':dict(exact=['cat1']),'mah':dict(mahvars=xs[:3]),'cem':dict(method='cem',cutpoints=4),
     'optimal':dict(method='optimal'),'full':dict(method='full'),'quick':dict(method='quick'),
     'strata':dict(method='subclass'),'exact4':dict(method='exact')}[key]
 form='treat ~ b1 + b2 + cat1 + cat2' if key=='exact4' else FORMULA
 def call():return fm.matchit(form,data=d,distance=ps,**kw)
 def extract(m):return np.asarray(m.weights,dtype='float64')
else:
 data={c:a for c,a in features() if not c.endswith('L0')}
 covs=list(data)
 for c in ['treat','cat1','cat2']:data[c]=col(c)
 data['rid']=np.arange(n,dtype=np.int64)
 data['commonps']=ps
 frame=pl.DataFrame(data)
 del data
 form='treat ~ '+' + '.join(covs)
 if lib=='disk':
  parquet=out.with_suffix('.parquet')
  frame.write_parquet(parquet)
  frame=str(parquet)
 kw={'nn':{},'cal':dict(caliper=.1),'two':dict(n_matches=2),'reuse':dict(replace=True),
     'exact':dict(exact='cat1'),'mah':dict(mahalanobis_vars=xs[:3]),'cem':{}}[key]
 def call():
  if key=='cem':
   return ms.match_cem('treat ~ '+' + '.join(xs),frame,id='rid',cutpoints=4,
       exact=['b1','b2','cat1','cat2'],n_threads=1,verbose=False)
  return ms.match_nn(form,frame,score='commonps',id='rid',n_threads=1,verbose=False,**kw)
 def extract(m):
  z=m.weights().collect(engine='streaming')
  ids=z['rid'].to_numpy()
  assert ids.min()>=0 and ids.max()<n
  w=np.zeros(n)
  w[ids]=z['weight'].to_numpy()
  return w
 del d
r['prepare_s']=clock()-t
gc.collect()
r['pools']=[(p['internal_api'],p['num_threads']) for p in threadpool_info()]
r['rss0']=proc.memory_info().rss
r['available0']=psutil.virtual_memory().available
put('matching')
cpu=time.process_time()
t=clock()
m=call()
r['call_s']=clock()-t
w=extract(m)
r['seconds']=clock()-t
r['cpu_s']=time.process_time()-cpu
r['peak_wset']=getattr(proc.memory_info(),'peak_wset',None)
put('verification')
assert w.shape==(n,) and np.isfinite(w).all() and w.min()>=0
r['weights_sha256']=digest(w)
del m
if lib!='fm':
 del frame
 if lib=='disk':parquet.unlink()
 gc.collect()
 d=simulate_big(nt,10*nt)
 assert checksum(d)==r['sha256']
assert w[:nt].sum()>0 and w[nt:].sum()>0
r['matched']=[int(np.count_nonzero(u)) for u in (w[:nt],w[nt:])]
r['ess']=[float(u.sum()**2/np.dot(u,u)) for u in (w[:nt],w[nt:])]
v=w.copy()
for a in (v[:nt],v[nt:]):a/=a.mean()
r['smd']={}
for c,a in features():
 den=a[:nt].std(ddof=1)
 if den>0:r['smd'][c]=float((np.dot(a[:nt],v[:nt])/nt-np.dot(a[nt:],v[nt:])/(10*nt))/den)
r['max_smd']=max(map(abs,r['smd'].values()))
np.save(out.with_suffix('.npy'),w)
put('ok')
print(key,lib,r['matched'],r['seconds'],r['max_smd'])

