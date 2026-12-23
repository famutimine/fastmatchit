"""Recheck weight identities using the final library without replacing any timed observation.
Run in benchmark with Python from the main environment; pass the comparison environment's
Python executable, then an empty output directory. Use a short path with at least 10 GB free.
"""
from pathlib import Path
import subprocess,sys,os,csv,hashlib,json,time
import numpy as np
import psutil
import run_benchmark as rb

b=Path(__file__).resolve().parent
out=Path(sys.argv[2]).resolve()
out.mkdir(parents=True,exist_ok=True)
env=rb.thread_env(1)
results=[]
def save(job,n,key,actual,expected):
    results.append(dict(job=job,n=n,method=key,sha256=actual,identical=actual==expected))
    with (out/'check.csv').open('w',newline='') as f:
        wr=csv.DictWriter(f,fieldnames=list(results[-1]))
        wr.writeheader()
        wr.writerows(results)
    print(job,n,key,actual==expected,flush=True)
    if actual!=expected:
        raise ValueError(key)

grid=b/'results_paper/paired'
hashes=json.loads((grid/'environment.json').read_text())['data_sha256']
for f,h in hashes.items():
    if hashlib.sha256((b/'data_v2'/f).read_bytes()).hexdigest()!=h:
        raise ValueError(f)
for row in csv.DictReader((grid/'attempts.csv').open()):
    if row['side']!='py' or row['block']!='3':
        continue
    n,key=row['n'],row['method']
    dest=out/f'{key}_{n}.json'
    if not dest.exists():
        subprocess.run([sys.executable,'bench_py.py',f'data_v2/sim_{n}.csv',key,dest,'0'],
                       cwd=b,check=True,env=env)
    raw=json.loads(dest.read_text())
    digest=hashlib.sha256(np.asarray(raw['weights'],np.float64).tobytes()).hexdigest()
    save('scaling',n,key,digest,row['digest'])
h=b/'head_to_head'
for name in ['POLARS_MAX_THREADS','STREAM_LIMITS_MAX_THREADS','RAYON_NUM_THREADS']:
    env[name]='1'
for key in 'nn cal two reuse exact mah cem'.split():
    dest=out/key
    ref=json.loads((h/'recorded/large'/f'1_{key}_fm.json').read_text())
    for _ in range(240):
        if psutil.virtual_memory().available>9*2**30:
            break
        time.sleep(5)
    else:
        raise RuntimeError("Insufficient memory")
    subprocess.run([sys.argv[1],'worker.py','2000000',key,'fm',dest],cwd=h,env=env,check=True)
    measured=json.loads(dest.with_suffix('.json').read_text())
    if measured['sha256']!=ref['sha256'] or measured['matched']!=ref['matched']:
        raise ValueError(key)
    save('large',22000000,key,measured['weights_sha256'],ref['weights_sha256'])
if len(results)!=87:
    raise RuntimeError("Incomplete check")

