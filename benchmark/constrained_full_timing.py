"""Timing of constrained full matching quoted in Section 3.4: 22,000 units (2,000 treated),
six normal covariates shifted by 0.3 in the treated group, max_controls = 3.
Usage: python benchmark/constrained_full_timing.py"""
import numpy as np, pandas as pd, time, fastmatchit as fm
rng=np.random.default_rng(2026); nt,nc=2000,20000
X=rng.normal(size=(nt+nc,6)); t=np.r_[np.ones(nt),np.zeros(nc)]
X[:nt]+=0.3
d=pd.DataFrame(X,columns=[f'x{i}' for i in range(6)]); d['t']=t.astype(int)
t0=time.perf_counter(); m=fm.matchit('t ~ '+' + '.join(f'x{i}' for i in range(6)),data=d,method='full',max_controls=3)
print('seconds',round(time.perf_counter()-t0,1), m.solver_info[0].get('status'), fm.__version__)
