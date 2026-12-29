import pandas as pd,numpy as np,zipfile,hashlib,json,itertools, pathlib, scipy
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
P=pathlib.Path('/mnt/data'); O=P/'M0E6'; O.mkdir(exist_ok=True)
def read(z,f):
 with zipfile.ZipFile(P/z) as a:return pd.read_csv(a.open(f),compression='gzip' if f.endswith('.gz') else None)
r=read('M0E2_review.zip','profile_registry.csv').set_index('profile'); d=read('M0E2_review.zip','candidate_profiles.csv.gz'); X=d.pivot(index='profile',columns='gene',values='count').loc[r.index]; assert X.shape==(56,15282); assert np.array_equal(X.sum(1),r.shared_total)
old=read('M0E5_evidence.zip','scores.csv'); rows=[]; stress=[]; perms=[]
for den,c,feat in itertools.product(['full_total','shared_total'],['CACO2','HCT116','HT29'],['all','control_detected','exclude_targets']):
 Z=np.log1p(X.div(r[den],axis=0)*1e6); ids=[c+'_N_1',c+'_N_2',c+'_MHF_1',c+'_MHF_2']; mask=np.ones(X.shape[1],bool) if feat=='all' else (X.loc[ids[:2]].values>0).all(0) if feat=='control_detected' else ~X.columns.isin(['MYB','HDAC2','FOXA2']); A=Z.loc[ids].values[:,mask]; refs=r.index[r.kind!='bulk']; R=Z.loc[refs].values[:,mask]; a,b=A[:2].mean(0),A[2:].mean(0); delta=b-a; v=R-a; norm=np.linalg.norm(delta); dot=v@delta; red=2*dot-norm**2
 for frac in [0,.01,.05,.1,.25,.5,1]:
  rad=frac*np.linalg.norm(v,axis=1); lo=red-2*rad*norm; hi=red+2*rad*norm
  for j,ref in enumerate(refs):stress.append([den,c,feat,ref,frac,lo[j],hi[j]])
 for metric in ['euclidean','manhattan','cosine','pearson','spearman']:
  def dist(U,V):
   if metric=='spearman':U=rankdata(U,axis=1);V=rankdata(V,axis=1)
   return cdist(U,V,metric={'manhattan':'cityblock','pearson':'correlation','spearman':'correlation'}.get(metric,metric))
  D=dist(np.vstack([a,b,A]),R); s=1-D[1]/D[0]; pair=1-D[4:6,None,:]/D[None,2:4,:];
  for j,ref in enumerate(refs):rows.append([den,c,feat,ref,metric,D[0,j],D[1,j],s[j],pair[:,:,j].min(),pair[:,:,j].max()])
  if feat=='all':
   for comb in itertools.combinations(range(4),2):
    other=list(set(range(4))-set(comb)); DD=dist(np.vstack([A[list(comb)].mean(0),A[other].mean(0)]),R); ss=1-DD[1]/DD[0]
    for j,ref in enumerate(refs):perms.append([den,c,ref,metric,str(comb),ss[j]])
keys=['denominator','context','features','reference','metric']; vals=['d0','d1','score','replicate_min','replicate_max']; new=pd.DataFrame(rows,columns=keys+vals); m=old.merge(new,on=keys,validate='one_to_one',suffixes=('_old','_new')); assert len(m)==len(old)==3960
err={v:float(abs(m[v+'_old']-m[v+'_new']).max()) for v in vals}; assert all(np.allclose(m[v+'_old'],m[v+'_new'],rtol=1e-10,atol=1e-10) for v in vals)
new.to_csv(O/'replayed_scores.csv',index=False); st=pd.DataFrame(stress,columns=keys[:4]+['radius_fraction','lower','upper']); st.to_csv(O/'stress.csv',index=False); pp=pd.DataFrame(perms,columns=['denominator','context','reference','metric','control_indices','score']); pp.to_csv(O/'label_allocations.csv',index=False)
base=old.query("denominator=='full_total' and features=='all'").copy(); base['positive']=base.score>0; base['subset']=np.where(base.cells.fillna(999)>=30,'retained','small'); print(base.groupby(['context','subset']).positive.agg(['sum','size'])); ctrl=read('M0E5_evidence.zip','negative_controls.csv'); j=base.merge(ctrl,on=['denominator','context','reference','metric']); print(j.groupby('context').apply(lambda x:pd.Series({'above_abs_control':(x.score.abs()>x.control_replicate_shift.abs()).sum(),'n':len(x)}))); print(err); print(st.query("denominator=='full_total' and features=='all'").assign(pos=lambda x:x.lower>0,neg=lambda x:x.upper<0).groupby(['context','radius_fraction'])[['pos','neg']].sum()); print(len(pp));
base.groupby(['context','subset']).positive.agg(['sum','size']).to_csv(O/'small_groups.csv'); j.to_csv(O/'control_comparison.csv',index=False); json.dump({'replay_rows':len(m),'max_errors':err,'stress_rows':len(st),'allocation_rows':len(pp),'gate':'M0_E6_PARTIAL_VALIDATION_M1_BLOCKED','pathway_validation':'not performed; curated gene sets absent','independent_biological_validation':False},open(O/'stage_gate.json','w'),indent=2)
