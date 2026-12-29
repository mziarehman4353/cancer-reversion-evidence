import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from pathlib import Path
from PIL import Image
import hashlib,json
P=Path(__file__).parent
C=['#24476B','#168D83','#7563A8','#D29A42','#C65D4B','#718096']
plt.rcParams.update({'font.family':'DejaVu Sans','svg.fonttype':'none','pdf.fonttype':42})
def start():
 global f,a
 f,a=plt.subplots(figsize=(10,6.5)); f.subplots_adjust(0,0,1,1); a.set(xlim=(0,100),ylim=(0,65));a.axis('off')
def box(x,y,w,h,t,s='',c=0):
 col=C[c];a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.15,rounding_size=.8',fc=col+'12',ec=col,lw=1.2));a.text(x+w/2,y+h*.66,t,ha='center',va='center',fontsize=10,weight='bold',color=col);a.text(x+w/2,y+h*.30,s,ha='center',va='center',fontsize=8.5,color='#263746',linespacing=1.35)
def arr(x,y,X,Y,c=5):a.add_patch(FancyArrowPatch((x,y),(X,Y),arrowstyle='-|>',mutation_scale=12,lw=1.2,color=C[c]))
def head(x,y,t):a.text(x,y,t,fontsize=12,weight='bold',color=C[0],va='center')
def foot(t):a.text(50,2,t,ha='center',fontsize=8.5,color=C[5])
def save(n):
 for ext in ['svg','pdf','png']:f.savefig(P/f'Figure_{n:02}.{ext}',dpi=600,facecolor='white')
 Image.open(P/f'Figure_{n:02}.png').convert('RGB').save(P/f'Figure_{n:02}.tiff',compression='tiff_lzw',dpi=(600,600));plt.close(f)
start();head(3,62,'a   Biological assessment');head(52,62,'b   Computational investigation')
for x,t,s,c in [(3,'Reference resources','Intestinal and organoid profiles',1),(52,'Learning resources','Organoids • CRC • Perturb-seq',2)]:box(x,49,45,9,t,s,c)
for x,t,s,c in [(3,'Reference sensitivity','44 reference configurations • 5 distances',1),(52,'Multi-paradigm learning','Supervised • unsupervised • regulatory',2)]:box(x,36,45,9,t,s,c);arr(x+22.5,49,x+22.5,45)
box(3,23,45,9,'Directional specificity','Signed signatures • RMS • resistance',1);box(52,23,45,9,'Context-dependent prediction','Semantic transfer • gating • shrinkage',2)
for x in [25.5,74.5]:arr(x,36,x,32);arr(x,23,50,17)
box(19,7,62,10,'c   Evidence qualification','Archive integrity • predictive uncertainty • biological limits',3);foot('Functional restoration requires independent experimental validation.');save(1)
start();head(3,62,'a   Alternative reference definitions');head(54,62,'b   Molecular geometry (schematic)')
for y,t,s in [(48,'Intestinal references','Donor and tissue-associated profiles'),(35,'Organoid references','Normal and malignant profiles'),(22,'Intervention profiles','CACO2 • HCT116 • HT29')]:box(3,y,43,9,t,s,1 if y>22 else 4)
for x,y,t,c in [(59,36,'Control',4),(76,47,'Intervention',2),(91,36,'Reference',1)]:a.scatter(x,y,s=110,color=C[c]);a.text(x,y-3,t,ha='center',fontsize=9)
arr(60,37,75,46,2);a.plot([59,91],[36,36],ls='--',color=C[5]);a.plot([76,91],[47,36],ls='--',color=C[1]);a.text(75,33,'control distance',ha='center',fontsize=8);a.text(87,44,'intervention\ndistance',ha='center',fontsize=8)
box(53,19,44,10,'Normalization contrast','Δ = d(control, reference) − d(intervention, reference)',0)
head(3,15,'c   Sensitivity grid');box(3,5,94,8,'44 references × 5 distances × 3 cell lines','Alternative feature/representation settings • replicate comparisons • reference exclusions',3);save(2)
start();head(3,62,'a   Donor-derived signature');box(3,49,28,9,'Paired organoids','PROL → DIF',1);box(36,49,28,9,'Rank gene changes','Training donors only',0);box(69,49,28,9,'Signed panels','25 / 50 / 100 / 200 / 500 per direction',2);arr(31,53.5,36,53.5);arr(64,53.5,69,53.5)
head(3,44,'b   Separate direction from magnitude');box(3,30,29,10,'Signed response','Mean Δ(up) − mean Δ(down)',1);box(35.5,30,29,10,'Generic displacement','RMS of molecular changes',5);box(68,30,29,10,'Normalized direction','Signed response / RMS',2);arr(32,35,35.5,35);arr(64.5,35,68,35)
head(3,24,'c   Evaluation and specificity controls');box(3,10,29,10,'Held-out donors','Exclude evaluation donor',0);box(35.5,10,29,10,'CRC organoids','Sensitive vs resistant • AUROC',1);box(68,10,29,10,'Resistance contrasts','Strict coverage; separate sensitivity',3);foot('Positive alignment is not a validated functional reversion label.');save(3)
start();head(3,62,'a   Biological partition');box(3,49,94,9,'Six healthy organoid donors','PROL • BMP4 + DBZ • BMP4 + DBZ + vitamin D',1)
box(3,35,44,9,'Training donors','Fit supervised models and response predictors',0);box(53,35,44,9,'Held-out donor','Evaluate classification and response prediction',3);arr(35,49,25,44);arr(65,49,75,44)
head(3,29,'b   Complementary analytical tasks');box(3,15,29,10,'Classification','LR • SVM • RF • PCA–LR',0);box(35.5,15,29,10,'Representation','PCA • NMF • autoencoder',2);box(68,15,29,10,'Response prediction','Mean • Ridge • kernels • MLP',1)
for x in [17.5,50,82.5]:arr(x,15,x,10)
box(3,4,94,6,'Task-specific evaluation','Accuracy • adjusted Rand index • reconstruction and response error',5);save(4)
start();head(3,62,'a   Nested training and semantic experts');box(3,50,29,8,'GenePT','1,536-dimensional static embeddings',2);box(36,50,29,8,'Source expert','Standardize → PCA30 → Ridge100',0);box(68,50,29,8,'Destination expert','Standardize → PCA30 → Ridge100',1);arr(32,54,36,54);arr(32,50,68,50)
box(3,36,29,9,'Destination mean','Training responses only',5);box(36,36,29,9,'Adaptive fusion','α source + (1 − α) destination',2);box(68,36,29,9,'Reliability features','5 norms: disagreement, baseline\ndisplacements, response magnitudes',3);arr(50,50,50,45);arr(82,50,82,45);arr(65,40.5,68,40.5)
head(3,30,'b   Inner calibration → outer evaluation');box(3,17,44,9,'Inner out-of-fold predictions','Select α on grid 0–1; fit Ridge10 to excess RMSE',3);box(53,17,44,9,'Outer held-out target','Estimate excess error q̂; no outer outcomes used',0);arr(82,36,75,26);arr(47,21.5,53,21.5)
box(3,5,44,8,'Accept fused prediction','q̂ < 0',2);box(53,5,44,8,'Fallback to destination mean','q̂ ≥ 0',5);arr(75,17,25,13);arr(75,17,75,13);foot('Destination-supervised evaluation • no zero-shot or safety guarantee');save(5)
