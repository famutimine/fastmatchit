"""Post hoc diagnostic. No timing claims. Run after run.py large."""
from pathlib import Path
import subprocess,sys,json,hashlib
from common_driver import keys,trial,compare
from big_data import simulate_big,checksum,FORMULA
import numpy as np
root=Path('common')
def hasharray(v):return hashlib.sha256(np.ascontiguousarray(v).view(np.uint8)).hexdigest()
def build():
 import fastmatchit as fm
 assert fm.__version__=='0.1.11'
 d=simulate_big()
 m=fm.matchit(FORMULA,data=d,method=None,distance='glm')
 ps=np.asarray(m.distance,dtype=np.float64)
 assert len(ps)==22000000 and np.isfinite(ps).all() and np.ptp(ps)>0
 np.save(root/'ps.npy',ps)
 (root/'scores.json').write_text(json.dumps(dict(version=fm.__version__,data=checksum(d),scores=hasharray(ps))))
def execute():
 root.mkdir(exist_ok=True)
 subprocess.run([sys.executable,__file__,'fit'],check=True)
 for key in ["nn", "cal", "two", "reuse", "exact"]:
  for lib in ['fm','ms']:trial(2000000,key,lib,1,root)
  compare(root,1,key,'ms')
  for lib in ['fm','ms']:
   name=f'1_{key}_{lib}'
   path=root/(name+'.npy')
   if not path.exists():continue
   a=np.load(path,mmap_mode='r')
   b=np.load(Path('large')/path.name,mmap_mode='r')
   (root/(name+'.change')).write_text(json.dumps(dict(support=int(np.sum((a>0)!=(b>0))),weight=int(np.sum(abs(a-b)>1e-8)),max_abs=float(np.max(abs(a-b))))))
if __name__=='__main__':
 if len(sys.argv)>1:build()
 else:execute()
