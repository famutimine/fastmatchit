from pathlib import Path
import numpy as np,pandas as pd
import subprocess,tempfile,sys
from fastmatchit._glm import glm_binomial,glm_binomial_blocked
rows=[]
with tempfile.TemporaryDirectory() as td:
 out=subprocess.check_output([sys.argv[1],'--vanilla','stress.R',td],text=True)
 for line in out.splitlines():
  i,it,conv=line.split()
  mat=np.fromfile(Path(td)/(i+'.bin'),dtype='<f8').reshape(7,800).T
  x=mat[:,:4]
  class Design:
   n,ncol=x.shape
   columns=['one','x','a','b']
   def block(self,start,stop,buf):return x[start:stop]
  for path,model in [('dense',glm_binomial(x,mat[:,4],mat[:,5],link='cauchit')),('blocks',glm_binomial_blocked(Design(),mat[:,4],mat[:,5],link='cauchit',block=127))]:
   rows.append(dict(case=int(i),route=path,weights=int(i)>20,iterations=model.iter,R_iterations=int(it),converged=model.converged,R_converged=conv=='TRUE',separation=model.separating_indicator,max_abs=max(abs(model.fitted_values-mat[:,6]))))
d=pd.DataFrame(rows)
d.to_csv("stress.csv",index=False)
print(d.groupby(['route','separation']).max_abs.agg(['count','max']))
assert d.max_abs.max()<1e-8 and (d.converged==d.R_converged).all()

