"""Validate fresh-process observations and build the comparison table.
Run from benchmark/head_to_head after the experiment, or with shipped records.
"""
import json,hashlib,csv,statistics,sys
from pathlib import Path
import numpy as np
from run import keys
def read(p):return json.loads(Path(p).read_text(encoding="utf-8"))
def require(ok,item):
 if not ok:raise ValueError(str(item))
def summary(root):
 records=[]
 seen=set()
 def get(section,i,k,lib):
  tag=root/section/f"{i}_{k}_{lib}"
  a=read(tag.with_suffix('.run'))
  row=dict(section=section,block=i,key=k,package=lib,**a)
  records.append(row)
  if a['exit']!=0:
   row['outcome']='timeout' if a.get('timeout') else 'low memory stop' if a.get('memory_stop') else 'worker error'
   return None
  z=read(tag.with_suffix('.json'))
  require(z['stage']=='ok' and z['method']==k and z['library']==lib,tag)
  require(z['versions']['fastmatchit']=='0.1.11' and z['versions']['match-stream']=='0.1.0',tag)
  require(z['sha256']=='666aaa24575991e6f3403e6892b04222c6e68f896e00d3d94cdd6b61444f9f54' and z['treated']==2000000,tag)
  require(all(t==1 for _,t in z['pools']),tag)
  require(0<z['call_s']<=z['seconds']<=a['wall_s'] and z['cpu_s']>=0,tag)
  require(all(0<v<=s for v,s in zip(z['matched'],[2000000,20000000])) and len(z['smd'])==25,tag)
  require(np.all(np.isfinite(list(z['smd'].values()))) and abs(z['max_smd']-max(map(abs,z['smd'].values())))<1e-12,tag)
  for q,v in zip(z['ess'],z['matched']):require(0<q<=v+.01,tag)
  w=tag.with_suffix('.npy')
  if w.exists():
   v=np.load(w,mmap_mode='r')
   require(len(v)==22000000 and hashlib.sha256(v.view(np.uint8)).hexdigest()==z['weights_sha256'],w)
  row.update({k:v for k,v in z.items() if not isinstance(v,(list,dict))})
  row.update(outcome='ok',treated_matched=z['matched'][0],controls_matched=z['matched'][1],treated_ess=z['ess'][0],control_ess=z['ess'][1],peak_gib=(z['peak_wset'] or a['peak_rss'])/2**30)
  if lib!='fm':
   ref=root/'large'/f'{i}_{k}_fm'
   if read(ref.with_suffix('.run'))['exit']:return row
   diff=tag.with_suffix('.diff')
   if w.exists() and ref.with_suffix('.npy').exists():
    b=np.load(ref.with_suffix('.npy'),mmap_mode='r')
    result=dict(max_abs=float(np.max(np.abs(v-b))),different_support=int(np.sum((v>0)!=(b>0))),different_weights=int(np.sum(np.abs(v-b)>1e-8)))
    if diff.exists():require(result==read(diff),tag)
    elif section=='disk':diff.write_text(json.dumps(result))
   require(diff.exists(),diff)
   report=read(diff)
   require(0<=report['different_support']<=22000000 and 0<=report['different_weights']<=22000000,diff)
   require(np.isfinite(report['max_abs']) and report['max_abs']>=0,diff)
   require((report['max_abs']>1e-8)==(report['different_weights']>0),diff)
   row.update(report)
  return row
 for i in [1,2,3]:
  for k in keys:
   for lib in ['fm','ms']:get('large',i,k,lib)
 for k in ['nn','mah','cem']:get('disk',1,k,'disk')
 for k in keys:
  for lib in ['fm','ms']:
   cells=[a for a in records if a['key']==k and a['package']==lib]
   require(len(cells)==3 and all(a['outcome']=='ok' for a in cells),(k,lib))
   digests={a['weights_sha256'] for a in cells}
   require(len(digests)==1 and len(bytes.fromhex(next(iter(digests))))==32,(k,lib))
  comparisons={(a['different_weights'],a['different_support'],a['max_abs']) for a in cells}
  require(len(comparisons)==1,k)
 require(all(a['outcome']=='ok' for a in records),'incomplete experiment')
 common=root/'common'
 meta=read(common/'scores.json')
 require(meta['version']=='0.1.11' and len(bytes.fromhex(meta['scores']))==32,meta)
 for k in ['nn','cal','two','reuse','exact']:
  for lib in ['fm','ms']:
   tag=common/f'1_{k}_{lib}'
   item=read(tag.with_suffix('.json'))
   require(read(tag.with_suffix('.run'))['exit']==0 and item['stage']=='ok',tag)
   require(item['method']==k and item['library']==lib and item['common_score']==meta['scores'],tag)
   require(item['sha256']==meta['data']==records[0]['sha256'],tag)
   require(item['versions']['fastmatchit']=='0.1.11' and item['versions']['match-stream']=='0.1.0',tag)
   require(len(bytes.fromhex(item['weights_sha256']))==32,tag)
   change=read(tag.with_suffix('.change'))
   require(0<=change['support']<=22000000 and 0<=change['weight']<=22000000,tag)
  report=read(tag.with_suffix('.diff'))
  require(report['different_support']==report['different_weights']==0 and 0<=report['max_abs']<=1e-8,tag)
 with open('trials.csv' ,'w',newline='') as f:
  c=csv.DictWriter(f,sorted(set().union(*(r.keys() for r in records))))
  c.writeheader()
  c.writerows(records)
 return records
def table(records):
 label=['Nearest 1:1','Caliper 0.1','Two controls','Replacement','Exact strata','Mahalanobis','Coarsened exact']
 lines=[]
 for k,name in zip(keys,label):
  row=[name]
  for lib in ['fm','ms']:
   obs=[z for z in records if z['key']==k and z['package']==lib and z['outcome']=='ok']
   require(len(obs)==3,(k,lib))
   t=[z['seconds'] for z in obs]
   row=[name if lib=='fm' else '', r'\pkg{fastmatchit}' if lib=='fm' else r'\pkg{match-stream}',
        f'{statistics.median(t):.1f}', f'{min(t):.1f}--{max(t):.1f}',
        f"{max(z['peak_gib'] for z in obs):.1f}", f"{statistics.median(z['max_smd'] for z in obs):.3f}"]
   lines.append(' & '.join(row)+r' \\')
  if k!=keys[-1]:lines.append(r'\addlinespace[3pt]')
 s=r'''\begin{table}[t!]
\centering
\footnotesize
\setlength{\tabcolsep}{3pt}
\begin{tabular}{llrrrr}
\toprule
Design & Package & Median (s) & Range (s) & Peak (GiB) & Max.\ $|\text{SMD}|$ \\
\midrule
'''+'\n'.join(lines)+r'''
\bottomrule
\end{tabular}
\caption{\label{tab:head}Matching 2 million treated units to 20 million controls on one
thread. We report medians and ranges over three fresh processes, from a prepared
frame through extraction of unit weights. GiB is the largest process working set through
extraction, including input preparation. SMD is the median of the largest absolute
standardized mean difference over the original covariates and all factor indicators,
using the original treated standard deviations.}
\end{table}
'''
 Path('table10_direct.tex').write_text(s,encoding='utf8')
if __name__=='__main__':
 table(summary(Path(sys.argv[1] if len(sys.argv)>1 else '.')))

