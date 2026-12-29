import numpy as np,pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
p=pd.read_csv('data/test_pairs.csv');t=pd.read_csv('data/prediction_check.csv')
assert len(p)==24 and not p.duplicated(['K','W','R','B']).any()
D={}
for f in Path('prediction_histories').glob('*.npz'):
 w,k,T,r,b,n,h=map(float,f.stem.split('_'))
 with np.load(f) as z:H=z['hist']
 assert H.shape==(2,1600,14) and np.isfinite(H).all() and np.allclose(H[:,:,0],np.arange(1,1601)*.005-3)
 assert H[:,:,13].min()>0 and abs(H[:,:,3]).max()<1e-7
 s=np.max(H[0,599:,5]-H[1,599:,5])
 assert abs(p.query('K==@k and W==@w and B==@b and R==@r').S.item()-s)<1e-8
 D[k,2*w,b,r]=s
for row in t.itertuples():
 for x,y in [(row.lower,row.Ylow),(row.upper,row.Yhigh)]:
  assert abs(sum(sign*(D[row.K,x,b,19]-D[row.K,x,b,1]) for b,sign in [(.2,1),(.1,-1)])-y)<1e-8
t['linear']=t.lower-t.Ylow*(t.upper-t.lower)/(t.Yhigh-t.Ylow)
t['offset']=t.predicted-t.linear
t['pct']=100*t.offset/t.linear
print(t.to_string(index=False),p.minC.min(),p.mass.max(),t.pct.abs().mean())
t.to_csv('output/prediction_check.csv',index=False)
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b)=plt.subplots(1,2,figsize=(7.1,3.05),layout='constrained')
for ax,title in [(a,'(a)  First crossing'),(b,'(b)  Signed contrast at test widths')]:
 ax.set_title(title,loc='left',weight='bold',fontsize=9);ax.grid(axis='y',color='#e2e7eb',lw=.6);ax.set_axisbelow(True)
x=np.geomspace(1.7,24,200)
a.plot(x,5.237+2.207*x**(-.723),color='#00668c',label='Prediction')
a.errorbar(t.K,t.linear,yerr=[t.linear-t.lower,t.upper-t.linear],fmt='o',ms=4,capsize=4,color='#bb441d',label='Interpolated zero\nand tested range')
a.set_xscale('log');a.set_xticks([2,5,10,20],['2','5','10','20']);a.minorticks_off();a.set(xlabel='Interface stiffness, K',ylabel=r'Full width ratio, $\Lambda$',ylim=(5.1,7));a.legend(frameon=False,fontsize=7)
b.axhline(0,c='#334455',lw=.85)
for i,(key,c,l) in enumerate([('Ylow','#00668c','Lower width'),('Yhigh','#bb441d','Upper width')]):
 bars=b.bar(np.arange(3)+(i-.5)*.38,t[key],width=.35,color=c,label=l)
 b.bar_label(bars,fmt='%.2f',padding=2,fontsize=7)
b.set_xticks(range(3),['2','5','20']);b.set(xlabel='Interface stiffness, K',ylabel='Peak contrast, Y (kPa)',ylim=(-7.6,9.7));b.legend(ncol=2,frameon=False,fontsize=7,loc='upper center')
for ext,dpi in [('pdf',600),('png',650),('view.png',145)]:fig.savefig('output/Prediction.'+ext,dpi=dpi)
