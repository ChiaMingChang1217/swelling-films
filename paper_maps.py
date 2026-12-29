from evidence import *
from matplotlib.colors import AsinhNorm
from matplotlib.ticker import MaxNLocator
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.titlesize':10})
def export(fig,name):
 for ext,dpi in [('pdf',600),('png',600),('view.png',100)]:fig.savefig(dest/(name+'.'+ext),dpi=dpi,bbox_inches='tight')
 plt.close(fig)
def data(A,B,R):
 return np.load(fname((A//2,10,3.,R,B,16,.00125)))
def panels(v,grids,titles,units,head,name):
 fig,axs=plt.subplots(len(v),len(v[0]),figsize=(10,len(v)*2.12+.52),layout='constrained',squeeze=False)
 for i,row in enumerate(v):
  L=max(abs(a).max() for a in row)
  w=np.percentile(np.abs(np.concatenate([a.ravel() for a in row])),60)
  w=0.0002 if name=='Fig3_flux' else max(L/10000,min(w/3,L/6))
  print(name,i,L,w)
  for j,a in enumerate(row):
   ax=axs[i,j];x,z=grids[j]
   m=ax.pcolormesh(x,z,a,cmap='RdBu_r',norm=AsinhNorm(w,vmin=-L,vmax=L),rasterized=True)
   if a.min()<0<a.max():ax.contour((x[1:]+x[:-1])/2,(z[1:]+z[:-1])/2,a,levels=[0],colors='#292a32',linewidths=.55)
   ax.set(xticks=np.linspace(x[0],x[-1],5),yticks=[0,.5,1])
   ax.tick_params(labelsize=8,labelbottom=i==len(v)-1,labelleft=j==0)
   if j==0:ax.set_ylabel('z / L')
   if i==len(v)-1:ax.set_xlabel('x / L   (centre to free edge)')
   ax.set_title(titles[i][j],loc='left')
  bar=fig.colorbar(m,ax=axs[i],aspect=15,pad=.015)
  vals=[-L,-.05,-.001,0,.001,.05,L] if name=='Fig3_flux' else [-L,-w,0,w,L];bar.set_ticks(vals,labels=[f'{a:.3g}' for a in vals]);bar.ax.tick_params(labelsize=8);bar.set_label(units[i])
 fig.supxlabel(head+'   |   Black contour: zero. Symmetric asinh scale per row.',fontsize=9)
 export(fig,name)
d=data(32,.2,19);f=d['flux'][1,1]
panels([[f[j] for j in [0,2,4]],[f[j] for j in [1,3,5]]],[(d['x'],d['z'])]*3,[[f'({chr(97+3*i+j)})  {s}, {t}' for j,s in enumerate(['Mixing','Mechanical','Total'])] for i,t in enumerate(['lateral','vertical'])],['Flux (scaled)']*2,'Width ratio 32, ON, B = 0.20, R = 19, u = 0.38','Fig3_flux')
v=[];grids=[]
for A in [24,32]:
 y=0
 for B,R in product([.1,.2],[1,19]):
  with data(A,B,R) as d:
   y=y+(1 if B==.2 else -1)*(1 if R==19 else -1)*(d['fields'][0,1]-d['fields'][1,1])
   x,z=d['x'],d['z']
 grids.append((x,z));v.append(y)
panels([[a[i] for a in v] for i in [0,1,3]],grids,[[f'({chr(97+i*2+j)})  {s}, width ratio {A}' for j,A in enumerate([24,32])] for i,s in enumerate(['Concentration','In-plane stress','Maxwell stress'])],['mol m$^{-3}$','kPa','kPa'],'Mixed contrast at u = 0.38, K = 10','Fig4_fields')


