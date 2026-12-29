from pathlib import Path
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
dest=Path('output')
dest.mkdir(exist_ok=True)
def fname(j):return Path('fields')/('_'.join(map(str,j))+'.npz')
def save(df,name):df.to_csv(dest/(name+'.csv'),index=False)
from itertools import product
