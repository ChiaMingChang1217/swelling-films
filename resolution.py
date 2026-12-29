
import numpy as np,pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
out=Path('output');out.mkdir(exist_ok=True)
d=pd.read_csv('data/checked_pairs.csv')
assert len(d)==156
d.to_csv(out/'checked_pairs.csv',index=False)
print('pairs, min concentration, max mass residual',len(d),d.minC.min(),d.mass.max())
d['term']=d.S*np.where(d.B==.2,1,-1)*np.where(d.R==19,1,-1)
ys=d.groupby(['K','level','width']).term.sum()
ys.to_csv(out/'contrast.csv')
t=pd.read_csv('data/roots.csv').set_index(['K','level'])
for (k,l),g in ys.groupby(level=[0,1]):
 x=g.index.get_level_values('width').values
 assert np.all(np.diff(g.values)>0) and g.iloc[0]<0<g.iloc[-1]
 v=np.interp(0,g.values[[0,-1]],x[[0,-1]])
 np.testing.assert_allclose([v,g.iloc[0],g.iloc[-1]],t.loc[(k,l),['root','Ylow','Yhigh']].values,rtol=0,atol=1e-10)
 if l=='base':print(k,'midpoint shift',np.interp(0,g.values,x)-v)
q=t.root.unstack()
q['dx1']=abs(q.space1-q.base);q['dx2']=abs(q.space2-q.space1)
q['dt1']=abs(q.time1-q.base);q['dt2']=abs(q.time2-q.time1)
q['cross']=abs((q.joint-q.time1)-(q.space1-q.base))
q['pass']=(q.dx2<q.dx1)&(q.dt2<q.dt1)&(q[['dx2','dt2','cross']].max(axis=1)<.01)
q['prediction']=t.prediction.unstack().base
q['bias_pct']=100*(q.prediction/q.joint-1)
print(q[['pass','bias_pct']],q.bias_pct.mean())
np.testing.assert_allclose(q[['dx2','dt2','cross']],pd.read_csv('data/summary.csv')[['dx2','dt2','cross']],atol=1e-10)
q.to_csv(out/'summary.csv')
mpl.rcParams.update({'font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlesize':9,'text.color':'#183448'})
f,axs=plt.subplots(2,2,figsize=(7.25,5.25),layout='constrained')
a,b,c,e=axs.flat
colors=['#00718d','#ba4a1a','#6649a4']
for ax,title in zip(axs.flat,['(a)  Mesh refinement at h = 0.005','(b)  Time refinement at n = 16','(c)  Absolute changes in crossing width','(d)  Prediction and joint refinement']):
 ax.set_title(title,loc='left',pad=8);ax.grid(axis='y',color='#dce4e8',lw=.55);ax.set_axisbelow(True)
for ax,cols,ticks,label in [(a,['base','space1','space2'],[16,24,32],'Mesh parameter, n'),(b,['base','time1','time2'],['0.005','0.0025','0.00125'],'Time step, h')]:
 for (k,v),col,m in zip(q.iterrows(),colors,'os^'):
  ax.plot(range(3),1000*(v[cols].astype(float)-v.base),marker=m,c=col,label=f'K = {k}',ms=4,lw=1.3)
 ax.set_xticks(range(3),ticks);ax.set_xlabel(label);ax.set_ylabel(r'$(\Lambda_1-\Lambda_{1,\mathrm{base}})\times 10^3$')
a.legend(frameon=False,fontsize=7,loc='lower left')
for i,((k,v),col,m) in enumerate(zip(q.iterrows(),colors,'os^')):
 c.scatter(np.arange(3)+(i-1)*.17,v[['dx2','dt2','cross']].astype(float),color=col,marker=m,s=24,zorder=3)
c.axhline(.01,ls='--',c='#364954',lw=1);c.text(1.1,.012,'Threshold 0.01',fontsize=7)
c.set_yscale('log');c.set_ylim(5e-6,.025);c.set_xticks(range(3),['Mesh','Time','Interaction']);c.set_ylabel('Absolute change')
e.axhline(0,color='gray',lw=.7)
v=e.bar(range(3),q.bias_pct,color=colors,width=.54)
e.bar_label(v,fmt='%.3f%%',fontsize=8,padding=3)
e.set_xticks(range(3),q.index);e.set_xlabel('Interface stiffness, K');e.set_ylabel('Prediction above joint estimate (%)');e.set_ylim(0,1.1)
for ext,dpi in [('pdf',600),('png',650),('view.png',140)]:f.savefig(out/('Critical_width.'+ext),dpi=dpi)
