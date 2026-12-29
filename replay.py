import argparse
import numpy as np,pandas as pd
p=argparse.ArgumentParser()
p.add_argument('group',choices=['initial','prediction','local'])
p.add_argument('row',type=int)
a=p.parse_args()
if a.group=='local':import local_solver as fe
else:import solver_fields as fe
file=dict(initial='inventory',prediction='test_pairs',local='checked_pairs')[a.group]
r=pd.read_csv('data/'+file+'.csv').iloc[a.row]
if a.group=='initial' and r['flux']:import solver_flux as fe
fe.KT=fe.KE/r.B
fe.KM=fe.KT-fe.KE
W={'initial':r.get('aspect',0)/2,'prediction':r.get('W'),'local':r.get('width',0)/2}[a.group]
H=np.array([fe.solve(int(r.n),3.,int(r.R),on,r.h,W=W,rest=5,ref=4,kappa=r.K or None)[0] for on in [0,1]])
peak=(H[0,:,5]-H[1,:,5])[H[0,:,0]>=-1e-10].max()
print(peak,r.get('peak',r.get('S')))
np.testing.assert_allclose(peak,r.get('peak',r.get('S')),atol=1e-6,rtol=1e-7)
