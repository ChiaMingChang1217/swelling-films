import os
for name in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[name]='1'
import numpy as np,sys,hashlib,time
from pathlib import Path
from scipy.integrate import solve_ivp
import pandas as pd
F=96485.33212; V=49e-6; nu=.4; Cv=2.4e8; Cs=.1*Cv/F; E=.153*3*(1-nu)*F/V
KT=F**2/Cv; b=2*E*V**2/(9*(1-nu)*KT); a=1-b; w=13/14; scale=E*V*Cs/(3000*(1-nu))
rho=Cs/1500; gamma=8.314462618*298.15/(KT*Cs)
def ref(t,T,R,on,law,N):
 tau=np.array([12,12*R])/(1+R)
 h=np.array([1+2*w,-w,-w])
 if law=='linear':
  # Initial-value response to a unit step in inward flux, integrated exactly per mode
  out=np.zeros((len(t),3))
  for k in range(N+1):
   p=k*np.pi
   A=np.array([[-1.,0,0],[1,-1,0],[1,0,-1]])
   A[0]=-p*p*(np.array([a,0,0])+on*b*h)
   A[1:]/=tau[:,None]
   lam,Q=np.linalg.eig(A)
   weights=Q*np.linalg.solve(Q,[1.,0,0])[None,:]
   def step(x):
    y=x[:,None];z=np.where(abs(lam)<1e-13,1,lam)
    return np.where(abs(lam)<1e-13,y,np.expm1(z*y)/z)@weights.T
   out+=(1 if k==0 else 2*np.sinc(k/8))*(step(t)-step(np.maximum(t-T,0))).real/T
  return -scale*(out@h)
 # independent nonlinear conservative finite volumes, index zero at top
 def phase(start,end,y0,q,times):
  def rhs(t,y):
   v=y.reshape(N,3);c=v[:,0];u=rho*c
   mu=a*c+gamma*(np.log1p(u)-u)+on*b*(v@h)
   flux=np.r_[q,-N*(1+.5*(u[1:]+u[:-1]))*np.diff(mu),0]
   return np.column_stack((-N*np.diff(flux),(c[:,None]-v[:,1:])/tau)).ravel()
  sol=solve_ivp(rhs,(start,end),y0,t_eval=times,method='LSODA',rtol=2e-10,atol=2e-12,lband=5,uband=5)
  assert sol.success
  return sol.y.T
 mask=t<=T+1e-12
 y=phase(0,T,np.zeros(N*3),1/T,np.minimum(t[mask],T))
 y=np.vstack([y,phase(T,t[-1],y[-1],0,t[~mask])]).reshape(len(t),N,3)
 assert np.max(abs(y[:,:,0].mean(1)-np.minimum(t/T,1)))<1e-7
 return -scale*(y[:,:N//8].mean(1)@h)
