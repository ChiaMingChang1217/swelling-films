import pandas as pd,numpy as np
from scipy.optimize import brentq
d=pd.read_csv('data/summary.csv')
d['px']=[brentq(lambda p:(2**p-(4/3)**p)/((4/3)**p-1)-a/b,.01,8) for a,b in zip(d.dx1,d.dx2)]
d['pt']=np.log2(d.dt1/d.dt2)
d['xlim']=d.space2-d.dx2/((4/3)**d.px-1)
d['tlim']=d.time2-d.dt2/(2**d.pt-1)
d['additive']=d.xlim+d.tlim-d.base
d['delta_joint']=d.joint-d.additive
d['half']=5.237+2.207*d.K**(-.5)
d['half_pct']=100*(d.half/d.joint-1)
d['diagnostic_pct']=100*(d.prediction/d.additive-1)
print(d.iloc[:,12:].round(6).to_string(index=False))
print(d.half_pct.mean(),d.diagnostic_pct.mean())
d.to_csv('output/extrapolation.csv',index=False)
