from evidence import *
from matplotlib.colors import AsinhNorm
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'axes.titlelocation':'left','axes.titleweight':'bold','axes.titlesize':10,'legend.frameon':False,'legend.fontsize':8})
blue,red,green,grey='#165697','#b64019','#007968','#555568'
def export(fig,name):
 for ext,dpi in [('pdf',600),('png',600),('view.png',105)]:fig.savefig(dest/(name+'.'+ext),dpi=dpi,bbox_inches='tight')
 plt.close(fig)
def zero(ax):
 ax.axhline(0,color='.52',lw=.75,zorder=0)
def line(ax,x,y,c,l,m='o'):
 ax.plot(x,y,marker=m,color=c,label=l,lw=1.5,ms=4)
v=pd.read_csv(dest/'contrasts.csv')
a=v.query('n==16 and h==.005')
g=a.query('K==10')
b=v.query('n==16 and K==10 and h==.00125 and aspect>=24')
u=pd.read_csv(dest/'Local_time.csv')
m=pd.read_csv(dest/'simultaneous.csv')
def roots(x,y):
 for i in np.where(y[:-1]*y[1:]<0)[0]:
  yield x[i],x[i+1],x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])
rows=[]
for (k,n,h),q in v.query('n==16').groupby(['K','n','h']):
 for key in ['peak','common','mean5']:
  for r in roots(q.aspect.values,q[key].values):
   if r[1]-r[0]<=8:rows.append([k,n,h,key,*r])
save(pd.DataFrame(rows,columns='K n h metric lower upper linear'.split()),'brackets')
fig,axs=plt.subplots(2,2,figsize=(9.3,6.4),layout='constrained')
ax,ay,az,aw=axs.flat
for k,col,marker in zip([1,10,100,0],[green,red,blue,grey],'os^x'):
 q=a[a.K==k];line(ax,q.aspect,q.peak,col,'Clamped' if not k else f'K = {k}',marker)
ax.legend(ncol=2,loc='lower right');ax.set_title('(a)  Interface restraint')
for key,col,l,mark in zip(['peak','common','mean5'],[blue,green,red],['Separate peaks','Shared time 0.38','Rest average'],'os^'):
 line(ay,g.aspect,g[key],col,l,mark)
shared=pd.read_csv(dest/'full_shared.csv').set_index('u').loc[.54].reindex(g.aspect.astype(str));line(ay,g.aspect,shared.values,grey,'Shared time 0.54','x')
ay.set_title('(b)  Choice of observable, K = 10');ay.legend(loc='lower right',ncol=2,fontsize=7)
az.errorbar(u.aspect,u.fine,yerr=u.Utime,capsize=4,fmt='o-',color=blue,label='Peak contrast ± time allowance')
az.scatter(u.aspect[~u.sign_resolved],u.fine[~u.sign_resolved],facecolors='white',edgecolors=blue,zorder=5,label='Unresolved sign')
az.set_title('(c)  Second crossing, K = 10');az.legend(loc='upper right')
for k,col in [(1,green),(10,red)]:
 q=v.query('n==16 and h==.0025 and aspect>=24 and K==@k')
 line(aw,q.aspect,q.peak,col,f'K = {k}')
aw.axhline(-2.195864,color=grey,ls='--',label='Matched roller')
aw.set_title('(d)  Wide films, h = 0.0025');aw.legend()
for x in axs.flat:zero(x);x.set(xlabel='Full width / thickness',ylabel='Contrast (kPa)')
export(fig,'Fig1_window')
fig,axs=plt.subplots(2,2,figsize=(9.2,6.2),layout='constrained')
ax,ay,az,aw=axs.flat
d=pd.read_csv(dest/'histories.csv')
for (B,R),q in d.query('aspect==32').groupby(['B','R']):
 col=blue if R==1 else red
 ax.plot(q.u,q.stress,color=col,ls='-' if B==.2 else '--',label=f'B={B:.1f}, R={R:g}')
 i=q.stress.idxmax();ax.plot(q.u[i],q.stress[i],'o',color=col,ms=4)
ax.set(xlim=(0,1.5),xlabel='Time since shutoff',ylabel='OFF − ON (kPa)',title='(a)  Individual peaks, width ratio 32');ax.legend(ncol=2,loc='lower right')
for j in ['24.0','28.0','32.0']:
 ay.plot(m.u,m[j],label=j[:-2])
ay.set(xlim=(.485,.6),ylim=(-7,7),xlabel='Time since shutoff',ylabel='Common-time contrast (kPa)',title='(b)  Shift in zero-crossing time');ay.legend(title='Width ratio',fontsize=7,title_fontsize=8);zero(ay)
for x,keys,names,title in [(az,['common','timing','peak'],['Shared time 0.38','Peak selection','Peak contrast'],'(c)  Timing decomposition'),(aw,['eq','memory','peak'],['Equilibrium','Maxwell','Peak contrast'],'(d)  Branches at individual peaks')]:
 for k,l,col,mark in zip(keys,names,[green,red,blue],'s^o'):line(x,b.aspect,b[k],col,l,mark)
 x.legend(ncol=3,loc='upper center',bbox_to_anchor=(.5,-.2));zero(x);x.set(xticks=b.aspect,xlabel='Full width / thickness',ylabel='Contrast (kPa)',title=title)
export(fig,'Fig2_timing')
print(pd.DataFrame(rows).query('0==10') if False else [r for r in rows if r[0]==10])


