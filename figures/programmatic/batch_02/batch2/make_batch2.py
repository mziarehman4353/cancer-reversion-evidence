import os,glob,zipfile,hashlib,json
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image,ImageOps,ImageDraw
ROOT=os.path.dirname(os.path.abspath(__file__)); os.chdir(ROOT); OUT='batch2';os.makedirs(OUT,exist_ok=True)
C=['#24476B','#168D83','#C65D4B','#D29A42','#7563A8','#718096']; sources={}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','svg.fonttype':'none','pdf.fonttype':42,'figure.facecolor':'white','axes.axisbelow':True})
def read(f,n):
 f=glob.glob(f)[0]; sources[f]=hashlib.sha256(open(f,'rb').read()).hexdigest();d=pd.read_csv(zipfile.ZipFile(f).open(n));d.to_csv(f'{OUT}/data/{os.path.basename(f).split(".zip")[0]}_{os.path.basename(n)}',index=False);return d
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
# 6
p=read('M0E3_review.zip','pca.csv').query('denominator=="full_total" and subset=="all"');d=read('M0E3_review.zip','control_distances.csv').query('denominator=="full_total" and subset=="all" and kind_a=="bulk" and kind_b=="organoid_all_barcodes_unfiltered"').copy();d['ref']=np.where(d.b.str.contains('141N'),'Normal','Malignant');p=p.copy();p['group']=p.profile.map(lambda x:x.split('-')[0] if '|' in x else ('Normal organoid' if '141N' in x else 'Malignant organoid' if '141T' in x else 'CRC controls'))
f,a=fig('Reference-state molecular comparability');panel(a[0],'a  Archived control/reference PCA');
for i,(k,g) in enumerate(p.groupby('group')):a[0].scatter(g.PC1,g.PC2,label=k,color=C[i%6],s=26,edgecolor='white',linewidth=.4)
a[0].legend(fontsize=7,frameon=False);a[0].set(xlabel='PC1',ylabel='PC2');panel(a[1],'b  PCA explained variance');bars(a[1],p[['EV1','EV2','EV3']].iloc[0]*100,'Variance (%)');q=d.pivot(index=['a','metric'],columns='ref',values='distance');q['normal farther']=(q.Normal>q.Malignant).astype(int);panel(a[2],'c  Normal minus malignant distance (Euclidean)');bars(a[2],(q.Normal-q.Malignant).xs('euclidean',level='metric'),'Distance difference');panel(a[3],'d  Controls closer to malignant reference');bars(a[3],q.groupby('metric')['normal farther'].sum(),'Controls (of 6)');save(f,6)
#7
s=read('M0E5_evidence.zip','scores.csv').query('denominator=="full_total" and features=="all"');v=read('M0E5_evidence.zip','directional.csv').query('denominator=="full_total" and features=="all"');f,a=fig('Reference-dependent normalization');panel(a[0],'a  Normalization contrasts');groups=list(s.groupby('context'));bp=a[0].boxplot([g.score for _,g in groups],labels=[k for k,_ in groups],patch_artist=True);[b.set_facecolor(C[i]) for i,b in enumerate(bp['boxes'])];a[0].axhline(0,color='k',lw=.7);a[0].set_ylabel('Normalization score');panel(a[1],'b  Positive reference configurations');heat(a[1],s.assign(pos=s.score>0).pivot_table(index='context',columns='metric',values='pos',aggfunc='sum'),'.0f','YlGnBu');panel(a[2],'c  Replicate comparison consistency');r=s.assign(status=np.select([s.replicate_min>0,s.replicate_max<0],['All positive','All negative'],'Mixed')).groupby(['context','status']).size().unstack(fill_value=0);r=r.reindex(columns=['All positive','Mixed','All negative'],fill_value=0);r.plot.bar(stacked=True,ax=a[2],color=[C[1],C[3],C[2]],rot=0);a[2].legend(fontsize=7,frameon=False);a[2].set_ylabel('Configurations');panel(a[3],'d  Direction versus squared-distance reduction');
for i,(k,g) in enumerate(v.groupby('context')):a[3].scatter(g['dot'],g.squared_distance_reduction,s=16,label=k,color=C[i],alpha=.7)
a[3].axhline(0,color='k',lw=.6);a[3].axvline(0,color='k',lw=.6);a[3].set(xlabel='Directional dot product',ylabel='Squared-distance reduction');a[3].legend(frameon=False,fontsize=7);save(f,7)
#8
r=read('M1G_cumulative_review.zip','M1G/ranking_summary.csv');s=read('M1G_cumulative_review.zip','M1G/directional_scores.csv');f,a=fig('Directional specificity versus displacement');panel(a[0],'a  Primary signed scores (100 genes/direction)');q=s.query('size==100 and omitted=="none"').sort_values('signed');a[0].barh(q.unit,q.signed,color=[C[1] if x=='Sensitive' else C[2] for x in q.label]);a[0].axvline(0,color='k',lw=.7);panel(a[1],'b  Full-signature discrimination');
for i,(k,g) in enumerate(r.query('omitted=="none"').groupby('metric')):a[1].plot(g['size'],g.auc,marker=['o','s','^','D','x'][i],label=k,color=C[i],lw=1.5)
a[1].set(xlabel='Genes per direction',ylabel='AUROC',ylim=(-.05,1.08));a[1].legend(fontsize=7,frameon=False);panel(a[2],'c  Signed AUROC across donor exclusions');heat(a[2],r.query('metric=="signed"').pivot(index='omitted',columns='size',values='auc'),'.2f','YlGnBu');panel(a[3],'d  AUROC across all 35 configurations');q=r.groupby('metric').auc.agg(['min','median','max']);a[3].errorbar(q['median'],range(len(q)),xerr=[q['median']-q['min'],q['max']-q['median']],fmt='o',color=C[4],capsize=4);a[3].set_yticks(range(len(q)),q.index);a[3].set(xlabel='AUROC (median and range)',xlim=(-.05,1.08));save(f,8)
#9
s=read('M3_empirical_review.zip','scores.csv');p=read('M3_empirical_review.zip','protein_contrasts.csv');f,a=fig('Resistance-associated alignment and protein heterogeneity');panel(a[0],'a  Signed response by signature size');
for i,(k,g) in enumerate(s.groupby(['model','group'])):a[0].plot(g['size'],g.signed,marker='o',label=' / '.join(k),color=C[i]);
a[0].axhline(0,color='k',lw=.7);a[0].set(xlabel='Genes per direction',ylabel='Signed response');a[0].legend(fontsize=7,frameon=False);panel(a[1],'b  Direction normalized by panel RMS');heat(a[1],s.assign(contrast=s.model+' / '+s.group).pivot(index='contrast',columns='size',values='panel_direction'),'.2f',center=True);panel(a[2],'c  EphB2 mean contrast versus WREN');heat(a[2],p.pivot_table(index='line',columns='medium',values='EphB2'),'.2f',center=True);panel(a[3],'d  LGR5 and Ki-67 mean contrasts');q=p.groupby(['line','medium'])[['LGR5','Ki-67']].mean();q.index=[' / '.join(x) for x in q.index];heat(a[3],q,'.3f',center=True);save(f,9)
#10
s=read('P2_M8_M10_review.zip','donor_metrics.csv');r=read('P2_M8_M10_review.zip','reconstruction.csv');f,a=fig('Donor-held-out molecular learning');
for j,(k,g) in enumerate(s.groupby('condition')):panel(a[j],f'{chr(97+j)}  {k} response prediction');q=g.groupby('model').rmse.mean().sort_values();bars(a[j],q)
panel(a[2],'c  Reconstruction error');bars(a[2],r.groupby('model').standardized_rmse.mean().sort_values(),'Standardized RMSE');panel(a[3],'d  Donor-level response prediction');q=s.groupby(['donor','model']).rmse.mean().unstack();heat(a[3],q,'.2f','YlGnBu');save(f,10)
#11
s=read('P2_M11_M13_review.zip','association_metrics.csv');e=read('P2_M11_M13_review.zip','association_edges.csv');f,a=fig('Regulatory prediction and association stability');panel(a[0],'a  Patient-held-out RMSE');heat(a[0],s.pivot(index='heldout_patient',columns='model',values='rmse'),'.2f','YlGnBu');g=e.groupby(['regulator','target']).standardized_ridge_coefficient.agg(['count','mean',lambda x:abs(np.sign(x).mean())]);g.columns=['folds','coef','agreement'];panel(a[1],'b  Association fold support');bars(a[1],g.folds.value_counts().sort_index(),'Associations');panel(a[2],'c  Strict stable associations by regulator');q=g.query('folds==7 and agreement==1');bars(a[2],q.groupby(level=0).size().sort_values(ascending=False),'Associations');panel(a[3],'d  Magnitude threshold sensitivity');a[3].plot([0,.1,.25,.5],[sum(abs(q.coef)>=x) for x in [0,.1,.25,.5]],marker='o',color=C[4]);a[3].set(xlabel='Minimum absolute mean coefficient',ylabel='Stable associations');save(f,11)
#12
s=read('P2_M20_M22_review.zip','abstract_dynamics.csv');w=read('P2_M23_M25_review*.zip','withdrawal_simulation.csv');f,a=fig('Abstract recurrent and withdrawal dynamics');panel(a[0],'a  Recurrent state norm');panel(a[1],'b  Intervention–sham displacement');
for i,(k,g) in enumerate(s.groupby('gain')):q=g.groupby('step').norm.quantile([.25,.5,.75]).unstack();a[0].plot(q.index,q[.5],color=C[i],label=str(k));a[0].fill_between(q.index,q[.25],q[.75],color=C[i],alpha=.15)
for i,(k,g) in enumerate(w.groupby('gain')):q=g.groupby('step').distance_to_unclamped.quantile([.25,.5,.75]).unstack();a[1].plot(q.index,q[.5],color=C[i],label=str(k));a[1].fill_between(q.index,q[.25],q[.75],color=C[i],alpha=.15)
for x in a[:2]:x.set_xlabel('Computational step');x.legend(title='Gain',frameon=False,fontsize=7)
a[1].axvline(14.5,ls='--',color=C[5]);a[1].text(15,.98,'Release',transform=a[1].get_xaxis_transform(),va='top',fontsize=8);t=w[w.step==w.step.max()];panel(a[2],'c  Terminal displacement (median and mean)');t.groupby('gain').distance_to_unclamped.agg(['median','mean']).plot.bar(ax=a[2],color=[C[4],C[3]],rot=0);a[2].legend(frameon=False);panel(a[3],'d  Terminal displacement > 0.1');bars(a[3],t.assign(p=t.distance_to_unclamped>.1).groupby('gain').p.mean()*100,'Trajectories (%)');save(f,12)
#13
s=read('P2_M20_M22_review.zip','benein_replay.csv');r=read('P2_M23_M25_review*.zip','reporter_metrics.csv');m=read('P2_M26_M28_review*.zip','metrics.csv');b=read('P2_M26_M28_review*.zip','bootstrap.csv');f,a=fig('CRC intervention transfer and reporter prediction');panel(a[0],'a  Held-out CRC response RMSE');heat(a[0],s.pivot(index='line',columns='model',values='rmse'),'.3f','YlGnBu');panel(a[1],'b  Reporter replicate transfer');r.set_index('contrast')[['zero_rmse','replicate_transfer_rmse']].plot.bar(ax=a[1],color=[C[5],C[1]],rot=25);a[1].legend(['Zero','Direct'],frameon=False,fontsize=7);a[1].set_ylabel('RMSE');panel(a[2],'c  Grouped reporter prediction');bars(a[2],m.groupby('model').rmse.mean().sort_values());panel(a[3],'d  Ridge vs constant: bootstrap intervals');q=b.query('model=="ridge"').copy();q['label']=q.source+' / '+q.contrast;a[3].errorbar(q['median'],range(len(q)),xerr=[q['median']-q.q025,q.q975-q['median']],fmt='o',color=C[4],capsize=3);a[3].set_yticks(range(len(q)),q.label,fontsize=7);a[3].axvline(0,color='k',lw=.7);a[3].set_xlabel('RMSE difference (bootstrap median)');save(f,13)
json.dump(sources,open(OUT+'/source_hashes.json','w'),indent=2)
