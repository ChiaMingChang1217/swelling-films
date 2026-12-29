from pathlib import Path
import numpy as np,pandas as pd,shutil,subprocess,sys
out=Path('output');out.mkdir(exist_ok=True)
for src in Path('data').glob('*.csv'):shutil.copyfile(src,out/src.name)
for tag,csv,col,num in [('initial','inventory','peak',348),('local','checked_pairs','S',156)]:
 d=pd.read_csv('data/'+csv+'.csv')
 seen=[]
 for f in Path('data').glob(tag+'_*.npz'):
  with np.load(f,allow_pickle=False) as a:
   u=a['time'];H=a['central'];ix=a['rows'];seen.extend(ix)
   assert np.isfinite(H).all()
   np.testing.assert_allclose((H[:,0]-H[:,1])[:,u>=-1.e-10].max(1),d.iloc[ix][col],atol=1e-7,rtol=1e-9)
 assert sorted(seen)==list(range(num)) and len(d)==num
 print(tag,num,'pairs OK')
assert len(list(Path('prediction_histories').glob('*.npz')))==24
for script in ['prediction','resolution','limits','model_figures','evidence_fig','paper_maps']:
 subprocess.run([sys.executable,script+'.py'],check=True)
print('Verified 528 pairs. PDF figures:',len(list(out.glob('*.pdf'))))
