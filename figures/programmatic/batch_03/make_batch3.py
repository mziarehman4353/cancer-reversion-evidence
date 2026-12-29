import os,glob,zipfile,hashlib,json
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image,ImageOps,ImageDraw
ROOT=os.path.dirname(os.path.abspath(__file__)); os.chdir(ROOT); OUT='batch3';os.makedirs(OUT,exist_ok=True)
C=['#24476B','#168D83','#C65D4B','#D29A42','#7563A8','#718096']; sources={}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','svg.fonttype':'none','pdf.fonttype':42,'figure.facecolor':'white','axes.axisbelow':True})
def read(f,n):
 f=glob.glob(f)[0]; sources[f]=hashlib.sha256(open(f,'rb').read()).hexdigest();d=pd.read_csv(zipfile.ZipFile(f).open(n),compression="gzip" if n.endswith(".gz") else None);d.to_csv(f'{OUT}/data/{os.path.basename(f).split(".zip")[0]}_{os.path.basename(n)}',index=False);return d
os.makedirs(OUT+'/data',exist_ok=True)
def fig(t):
 f,a=plt.subplots(2,2,figsize=(9,6.8),layout='constrained');f.suptitle(t,fontsize=15,fontweight='bold',color=C[0]);return f,a.ravel()
def panel(a,t):a.set_title(t,loc='left',pad=9);a.grid(axis='y',alpha=.17)
def heat(a,d,fmt='.2f',cmap='RdBu_r',center=False):
 v=d.to_numpy(float);m=np.nanmax(abs(v)); im=a.imshow(v,aspect='auto',cmap=cmap,**({'vmin':-m,'vmax':m} if center else {}));a.set_xticks(range(len(d.columns)),d.columns,rotation=30,ha='right');a.set_yticks(range(len(d.index)),d.index);a.grid(False)
 for i in range(v.shape[0]):
  for j in range(v.shape[1]):
   if np.isfinite(v[i,j]):a.text(j,i,format(v[i,j],fmt),ha='center',va='center',fontsize=7,color='white' if (abs(v[i,j])>m*.65 if center else v[i,j]>np.nanmin(v)+.65*(np.nanmax(v)-np.nanmin(v))) else '#172635')
 a.figure.colorbar(im,ax=a,shrink=.7,pad=.02)
def bars(a,s,y='RMSE'):
 a.bar(range(len(s)),s.values,color=[C[i%6] for i in range(len(s))]);a.set_xticks(range(len(s)),s.index,rotation=30,ha='right');a.set_ylabel(y)
def save(f,n):
 for ext in ['png','svg','pdf']:f.savefig(f'{OUT}/Figure_{n:02}.{ext}',dpi=600 if ext=='png' else 150)
 im=Image.open(f'{OUT}/Figure_{n:02}.png').convert('RGB');im.save(f'{OUT}/Figure_{n:02}.tiff',compression='tiff_lzw',dpi=(600,600));plt.close(f)
from matplotlib.patches import FancyBboxPatch

def ctx(d): return d.assign(context=d.source+' → '+d.destination)
def local(n):
 p=os.path.join(ROOT,n);sources[p]=hashlib.sha256(open(p,'rb').read()).hexdigest();d=pd.read_csv(p);d.to_csv(OUT+'/data/'+os.path.basename(p),index=False);return d
def forest(a,d,labels,point):
 y=np.arange(len(d));a.errorbar(d[point],y,xerr=[d[point]-d.lo,d.hi-d[point]],fmt='o',color=C[4],capsize=3);a.set_yticks(y,labels,fontsize=8);a.axvline(0,color=C[5],ls='--');a.set_xlabel('Paired RMSE difference (95% bootstrap interval)');a.invert_yaxis()
def hbar(a,s):
 a.barh(s.index,s.values,color=[C[1] if 'semantic'==x or 'fixed' in x else C[0] for x in s.index]);a.invert_yaxis();a.set_xlabel('Mean RMSE')
s=read('P2_M35_M37_review*.zip','metrics.csv');b=read('P2_M35_M37_review*.zip','bootstrap.csv');m=read('P2_M35_M37_review*.zip','mapping.csv');f,a=fig('Pretrained semantic representation utility');panel(a[0],'a  Matched-target prediction');hbar(a[0],s.groupby('model').rmse.mean().sort_values());panel(a[1],'b  GenePT identifier coverage');a[1].pie([m.matched.sum(),len(m)-m.matched.sum()],colors=[C[1],C[5]],startangle=90,wedgeprops={'width':.28,'edgecolor':'white'});a[1].text(0,0,f'{m.matched.sum()}/{len(m)}\nmatched',ha='center',va='center',fontsize=14);panel(a[2],'c  Semantic representation controls');forest(a[2],b,b.model+' vs '+b.comparator,'delta_rmse');panel(a[3],'d  Target-level error distributions');q=s[s.model.isin(['semantic','molecular','random','combined'])];g=list(q.groupby('model'));bp=a[3].boxplot([v.rmse for _,v in g],labels=[k for k,_ in g],showfliers=False,patch_artist=True);[p.set_facecolor(C[i]) for i,p in enumerate(bp['boxes'])];a[3].set_ylabel('Target RMSE');save(f,14)
s=ctx(read('P2_M38_M40_review*.zip','metrics.csv'));b=ctx(local('P2_M38_M40_paired_audit.csv'));f,a=fig('Asymmetric cross-context negative transfer');panel(a[0],'a  Context-specific mean RMSE');heat(a[0],s.pivot_table(index='context',columns='model',values='rmse'),'.4f','YlGnBu');q=s.pivot(index=['context','target'],columns='model',values='rmse').reset_index();panel(a[1],'b  Semantic excess error vs zero');g=list(q.groupby('context'));bp=a[1].boxplot([v.semantic-v.zero for _,v in g],labels=[k for k,_ in g],patch_artist=True,showfliers=False);[p.set_facecolor(C[i]) for i,p in enumerate(bp['boxes'])];a[1].tick_params(axis='x',rotation=25);a[1].axhline(0,color=C[5]);a[1].set_ylabel('Target RMSE difference');panel(a[2],'c  Semantic vs source mean');v=b[b.baseline=='mean'];forest(a[2],v,v.context,'difference');panel(a[3],'d  Targets worse than no change');v=b[b.baseline=='zero'];bars(a[3],v.set_index('context').worse,'Targets (of 193)');save(f,15)
for n,pat,title in [(16,'P2_M44_M46_review*.zip','Reliability-constrained learning and ablation'),(17,'P2_M44B_M46C_review*.zip','Separate-study HepG2 evaluation')]:
 s=ctx(read(pat,'metrics.csv'));b=ctx(read(pat,'bootstrap.csv'));g=ctx(read(pat,'gate.csv'));r=ctx(read(pat,'random_gate.csv.gz'));f,a=fig(title);panel(a[0],'a  Deterministic model comparison');heat(a[0],s.pivot_table(index='model',columns='context',values='rmse'),'.4f','YlGnBu');panel(a[1],'b  Gate acceptance and fallback');q=g.groupby('context').use_fusion.agg(['sum','count']);q['fallback']=q['count']-q['sum'];q[['sum','fallback']].rename(columns={'sum':'Accepted'}).plot.bar(stacked=True,ax=a[1],color=[C[4],C[5]],rot=25);a[1].legend(frameon=False,fontsize=8);a[1].set_ylabel('Targets');panel(a[2],'c  CRPL vs fixed shrinkage');v=b[b.baseline.str.contains('fixed')];forest(a[2],v,v.context,'difference');panel(a[3],'d  Matched random-gate controls');q=r.groupby(['context','draw']).rmse.mean().reset_index();actual=s[s.model.str.contains('protected|crpl',case=False)].groupby('context').rmse.mean();print(n,s.model.unique(),actual);groups=list(q.groupby('context'));a[3].boxplot([v.rmse for _,v in groups],labels=[k for k,_ in groups],showfliers=True);a[3].scatter(range(1,len(groups)+1),[actual.get(k,np.nan) for k,_ in groups],color=C[2],marker='D',label='CRPL',zorder=5);a[3].tick_params(axis='x',rotation=25);a[3].set_ylabel('Mean RMSE per random draw');a[3].legend(frameon=False);save(f,n)
s=ctx(local('P2_M47_M50_lock/comparative_summary.csv'));print(s.model.unique());f,a=fig('Accuracy–reliability trade-off');q=s[s.model.isin(['protected','fixed_half_shrinkage','destination_mean','crpl'])].copy();q['harm']=100*q.worse_than_destination_mean/q.n;print(q.model.unique());panel(a[0],'a  Baseline-relative deterioration');v=q.pivot(index='context',columns='model',values='harm');v.plot.barh(ax=a[0],color=[C[5],C[1],C[4]][:len(v.columns)]);a[0].set_xlabel('Targets worse than baseline (%)');a[0].legend(fontsize=7,frameon=False);panel(a[1],'b  Mean excess RMSE vs destination mean');heat(a[1],q.pivot(index='context',columns='model',values='mean_excess'),'.4f',center=True);panel(a[2],'c  Accuracy–reliability plane');
for i,(k,v) in enumerate(q.groupby('model')):a[2].scatter(v.harm,v.mean_excess,label=k,color=C[[5,1,4][i]],s=45,marker=['s','o','D'][i]);
a[2].set(xlabel='Deterioration (%)',ylabel='Mean excess RMSE');a[2].axhline(0,color=C[5],lw=.7);a[2].legend(fontsize=7,frameon=False);panel(a[3],'d  Mean RMSE across contexts');heat(a[3],q.pivot(index='context',columns='model',values='mean_rmse'),'.4f','YlGnBu');save(f,18)
f,ax=plt.subplots(figsize=(9,6.8));ax.set(xlim=(0,10),ylim=(0,10));ax.axis('off');ax.text(.3,9.65,'Evidence-qualified computational cancer reversion',fontsize=16,weight='bold',color=C[0]);ax.text(.3,9.15,'Distinct evidentiary responsibilities — not interchangeable endpoints',fontsize=10,color=C[5]);rows=[('01','Molecular comparability','Reference sensitivity across CRC backgrounds','Reference proximity ≠ physiological restoration'),('02','Directional specificity','Generic displacement matches signed discrimination','Discrimination ≠ biological specificity'),('03','Computational predictability','Held-out prediction and associational networks','Prediction ≠ causal regulation'),('04','Cross-context reliability','Negative transfer; accuracy–reliability trade-off','Fallback ≠ guaranteed improvement'),('05','Functional substantiation','Matched longitudinal functional endpoints required','Not established in this investigation')];
for i,(num,t,ev,lim) in enumerate(rows):
 y=7.75-i*1.53;col=C[[0,1,4,3,2][i]];ax.add_patch(FancyBboxPatch((.35,y),9.3,1.2,boxstyle='round,pad=.05',facecolor=col+'12',edgecolor=col,linestyle='--' if i==4 else '-'));ax.text(.65,y+.6,num,fontsize=19,weight='bold',color=col,va='center');ax.text(1.4,y+.85,t,fontsize=12,weight='bold',color=col);ax.text(1.4,y+.48,ev,fontsize=9.5);ax.text(1.4,y+.16,lim,fontsize=9,color=C[5]);
 if i<3:ax.annotate('',xy=(5,y-.28),xytext=(5,y-.04),arrowprops={'arrowstyle':'->','color':C[5]})
ax.text(5,2.99,'BIOLOGICAL VALIDATION BOUNDARY',ha='center',fontsize=8,weight='bold',color=C[2],bbox={'facecolor':'white','edgecolor':'none','pad':2});ax.text(.35,.2,'Interpretive synthesis of the locked evidence; not a validated clinical decision system.',fontsize=9,color=C[5]);save(f,19)
json.dump(sources,open(OUT+'/source_hashes.json','w'),indent=2)
