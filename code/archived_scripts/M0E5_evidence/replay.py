import pandas as pd,numpy as np,zipfile,hashlib,itertools,json
from scipy.spatial.distance import euclidean,cityblock,cosine,correlation
from scipy.stats import rankdata
from pathlib import Path
p=Path('/mnt/data/M0E2_review.zip'); h=hashlib.sha256(p.read_bytes()).hexdigest(); assert h=='4faee8c99c5e645a8ad884be5d0d5e711de4d49eadbd127637047ae719016518'
with zipfile.ZipFile(p) as z:
 assert z.testzip() is None
 r=pd.read_csv(z.open('profile_registry.csv')).set_index('profile'); d=pd.read_csv(z.open('candidate_profiles.csv.gz'),compression='gzip')
X=d.pivot(index='profile',columns='gene',values='count').loc[r.index]; assert X.shape==(56,15282) and np.isfinite(X).all().all() and (X>=0).all().all(); assert np.array_equal(X.sum(axis=1),r.shared_total)
rows=[]; axes=[]; controls=[]
for den in ['full_total','shared_total']:
 Z=np.log1p(X.div(r[den],axis=0)*1e6)
 refs=r.index[r.kind!='bulk']; normal=next(i for i in refs if '141N' in i); tumor=next(i for i in refs if '141T' in i)
 for c in ['CACO2','HCT116','HT29']:
  a=Z.loc[[c+'_N_1',c+'_N_2']].values; b=Z.loc[[c+'_MHF_1',c+'_MHF_2']].values
  for feature in ['all','control_detected','exclude_targets']:
   mask=np.ones(X.shape[1],bool) if feature=='all' else (X.loc[[c+'_N_1',c+'_N_2']].values>0).all(axis=0) if feature=='control_detected' else ~X.columns.isin(['MYB','HDAC2','FOXA2'])
   x=a.mean(0)[mask]; y=b.mean(0)[mask]; delta=y-x
   for ref in refs:
    v=Z.loc[ref].values[mask]; direction=v-x; dot=float(delta@direction); norm=np.linalg.norm(delta); rad=dot/norm if norm else np.nan
    axes.append([den,c,feature,ref,dot,rad,2*dot-norm**2])
    for name,fn in [('euclidean',euclidean),('manhattan',cityblock),('cosine',cosine),('pearson',correlation),('spearman',lambda a,b:correlation(rankdata(a),rankdata(b)))]:
     d0=fn(x,v); d1=fn(y,v); s=1-d1/d0 if d0>0 else np.nan
     pairs=[1-fn(bb[mask],v)/fn(aa[mask],v) for aa,bb in itertools.product(a,b) if fn(aa[mask],v)>0]
     rows.append([den,c,feature,ref,name,d0,d1,s,min(pairs),max(pairs),r.loc[ref,'cells']])
     if feature=='all': controls.append([den,c,ref,name,0.,1-fn(a[1],v)/fn(a[0],v)])
cols=['denominator','context','features','reference','metric','d0','d1','score','replicate_min','replicate_max','cells']; out=pd.DataFrame(rows,columns=cols); ax=pd.DataFrame(axes,columns=['denominator','context','features','reference','dot','signed_critical_radius','squared_distance_reduction']); ctrl=pd.DataFrame(controls,columns=['denominator','context','reference','metric','no_change','control_replicate_shift']);
base=out[(out.features=='all')&(out.denominator=='full_total')]; print(base.groupby('context').score.agg(['min','max',lambda x:(x>0).sum(),'size'])); print(base[base.reference.str.contains('141')].pivot(index=['context','metric'],columns='reference',values='score').to_string()); print('rows',len(out));
root=Path('/mnt/data'); dest=root/'M0E5_evidence.zip';
with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED) as z:
 for name,df in [('scores',out),('directional',ax),('negative_controls',ctrl)]: z.writestr(name+'.csv',df.to_csv(index=False))
 z.writestr('stage_gate.json',json.dumps({'input_sha256':h,'rows':len(out),'gate':'EXPLORATORY_COMPLETE_METHOD_DEVELOPMENT_BLOCKED','independent_calibration':False},indent=2));z.write('/tmp/e5.py','replay.py')
