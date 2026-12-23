"""Sequential, blocked fresh-process comparison. Run from this directory."""
import json,os,sys,subprocess as sp,time,random,hashlib,platform,datetime
from pathlib import Path
import psutil
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','POLARS_MAX_THREADS','FASTMATCHIT_NUM_THREADS','STREAM_LIMITS_MAX_THREADS','RAYON_NUM_THREADS']:os.environ[k]='1'
import numpy as np
keys='nn cal two reuse exact mah cem'.split()
def trial(nt,key,lib,i,folder):
 tag=folder/f'{i}_{key}_{lib}'
 meta=tag.with_suffix('.run')
 if meta.exists():return
 print(datetime.datetime.now().isoformat(timespec='seconds'),nt,tag,flush=True)
 start=time.monotonic()
 a=dict(started=datetime.datetime.now().isoformat(),available=psutil.virtual_memory().available)
 rss=0
 low=0
 a['system_read0']=psutil.disk_io_counters().read_bytes
 avail=a['available']
 with tag.with_suffix('.log').open('w') as f:
  p=sp.Popen([sys.executable,'worker.py',str(nt),key,lib,str(tag)],stdout=f,stderr=sp.STDOUT)
  proc=psutil.Process(p.pid)
  def stop():
   for child in psutil.Process(p.pid).children(recursive=True)[::-1]:
    try:child.kill()
    except psutil.NoSuchProcess:pass
   p.kill()
  while p.poll() is None:
   try:
    if proc.pid==p.pid and os.name=="nt" and rss<10*2**20:
     proc=next(iter(proc.children()),proc)
    rss=max(rss,proc.memory_info().rss)
    free=psutil.virtual_memory().available
    avail=min(avail,free)
    low=low+1 if free < 256*2**20 else 0
    if low>=100:
     a['memory_stop']=True
     stop()
     break
   except psutil.NoSuchProcess:break
   if time.monotonic()-start>1800:
    stop()
    a['timeout']=True
    break
   time.sleep(.1)
  a.update(exit=p.wait(),peak_rss=rss,min_available=avail,wall_s=time.monotonic()-start)
 a['system_read1']=psutil.disk_io_counters().read_bytes
 meta.write_text(json.dumps(a,indent=1))
 if a['exit']:print('FAILED',tag,tag.with_suffix('.log').read_text()[-430:],flush=True)
def compare(folder,i,key,lib):
 tag=folder/f'{i}_{key}_{lib}'
 ref=folder/f'{i}_{key}_fm'
 if not all(p.with_suffix('.npy').exists() for p in [tag,ref]):return
 a,b=[np.load(p.with_suffix('.npy'),mmap_mode='r') for p in [tag,ref]]
 assert len(a)==len(b)
 assert json.loads(ref.with_suffix('.json').read_text())['sha256']==json.loads(tag.with_suffix('.json').read_text())['sha256']
 result=dict(max_abs=float(np.max(np.abs(a-b))),different_support=int(np.sum((a>0)!=(b>0))),different_weights=int(np.sum(np.abs(a-b)>1e-8)))
 tag.with_suffix('.diff').write_text(json.dumps(result))
 print(key,lib,result,flush=True)
if __name__=='__main__':
 mode=sys.argv[1]
 nt={'pilot':10000,'mid':100000,'check':500000,'large':2000000,'extra':2000000,'disk':2000000}[mode]
 folder=Path(mode)
 folder.mkdir(exist_ok=True)
 rng=random.Random(20261221)
 for i in range(1,4 if mode=='large' else 2):
  order=keys.copy() if mode!='extra' else 'optimal full quick strata exact4'.split()
  if mode in ['disk','mid','check']:order=['nn','mah','cem']
  rng.shuffle(order)
  for key in order:
   libs=['fm','ms']
   if key in keys and (i+keys.index(key))%2==0:libs.reverse()
   if mode=='extra':libs=['fm']
   if mode=='pilot':libs+=['disk'] if key=='nn' else []
   if mode=='disk':libs=['disk']
   for lib in libs:trial(nt,key,lib,i,folder)
   for lib in libs:
    if lib!='fm' and mode!='disk':compare(folder,i,key,lib)

