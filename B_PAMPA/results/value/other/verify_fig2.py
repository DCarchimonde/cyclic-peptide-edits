"""Check the 54 structural annotations on page 481 with a local copy. 
Reads only Figure 2. No plots of measured results are accessed.
"""
from io import BytesIO
from pathlib import Path
import hashlib
import sys
import fitz
from other_screen import CODES
import numpy as np
from PIL import Image
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='374e3887386ca24f1c20c73471c9d294605a3a6eb3c8149811ba84764093a799'
d=fitz.open(stream=raw,filetype="pdf")
img,=d[2].get_images()
x=np.array(Image.open(BytesIO(d.extract_image(img[0])["image"])).convert("L"))>128
assert x.shape==(11084,5000)
if x.mean()>0.5: x=~x
found={}
centres=[[1,2,3,4,5,6],[7,8,9,10,11,12],[13,14,15,16,17,18],[19,20,21],[22,23,24,25,26,27],[28,29,31,32,33,34],[37,38],[41,42,43,44,45,46],[47,48,49,51,52,53],[54,55],[56,57,58,59,60]]
ys=[580,1795,2660,3695,4805,5670,6600,7700,8490,9330,10590]
xs=[[780,1550,2300,3030,3790,4540]]*4+[[920,1640,2360,3050,3760,4510]]*3+[[970,1665,2350,3020,3710,4430]]*3+[[1100,1930,2700,3500,4300]]
for ids,y,row in zip(centres,ys,xs):
 for id,j in zip(ids,row):
  win=x[y-330:y+330,j-200:j+200]
  a=np.argsort(win.sum(axis=0)[:200])[-1]+j-200;b=np.argsort(win.sum(axis=0)[200:])[-1]+j
  u=np.argsort(x[y-290:y,a+15:b-15].sum(axis=1))[-1]+y-290;v=np.argsort(x[y:y+290,a+15:b-15].sum(axis=1))[-1]+y
  masks=[x[u+40:u+161,a-120:a-55],x[u-110:u-50,a+40:b-40],x[u+40:u+161,b+55:b+120],x[v-161:v-40,b+55:b+120],x[v+50:v+110,a+40:b-40],x[v-161:v-40,a-120:a-55]]
  sums=[np.count_nonzero(z) for z in masks]
  assert 180<b-a<260 and 380<v-u<490
  assert all(v==0 or v>250 for v in sums)
  found[str(id)]=''.join(str(i+1) for i,z in enumerate(sums) if z>100)
assert found==CODES
print("All 54 site annotations match the image from Figure 2.")
