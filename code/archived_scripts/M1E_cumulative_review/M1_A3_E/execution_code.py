import io,zipfile,hashlib,json,re,sys,platform,tempfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr,rankdata,mannwhitneyu
from itertools import combinations
SHA='78df8b081e43e9d8fa4b35d54084a8e8efd936c3ab93204f7646a3863eabeaaf'
def sha(b): return hashlib.sha256(b).hexdigest()
def run(blob,out):
 assert sha(blob)==SHA,'Wrong frozen input'; out=Path(out);out.mkdir(exist_ok=True)
 z=zipfile.ZipFile(io.BytesIO(blob));assert z.testzip() is None
 for k,v in json.loads(z.read('MANIFEST.json')).items(): assert sha(z.read(k))==v['sha256'] and len(z.read(k))==v['bytes']
 def save(name,rows): pd.DataFrame(rows).to_csv(out/(name+'.csv'),index=False)
 s=pd.read_csv(io.BytesIO(z.read('M1A2/sample_registry.csv'))); maps=[]; qc=[]; X={}; groups={}; issues=[]
 for a,g in s.groupby('accession'):
  k=next(k for k in z.namelist() if k.startswith('source/'+a));d=pd.read_csv(io.BytesIO(z.read(k)),compression='gzip',sep=',' if a=='GSE261004' else '\t'); n=2 if a=='GSE237623' else 1
  v=d.iloc[:,n:].astype(float);assert np.isfinite(v).all().all() and (v>=0).all().all() and not d.iloc[:,0].duplicated().any()
  genes=d.Name.str.split(':').str[0].str.strip() if n==2 else d.iloc[:,0].astype(str); valid=~genes.duplicated(False)&genes.notna(); assert (v.sum()>0).all()
  x=v.copy() if n==2 else np.log1p(v.div(v.sum())*1e6);x.index=genes; x=x.loc[valid.to_numpy()];X[a]=x.T
  m=[]
  for r in g.itertuples():
   t=r.title; c=json.loads(r.characteristics); meta=dict(i.split(': ',1) for i in c if ': ' in i)
   if a=='GSE237623': col=t; unit=t.split('_')[0]; cond=meta['group']; label=meta['type']; ic=meta['ic50']
   elif a=='GSE248274': unit=re.search(r'#(\d+)',t)[1];cond='PROL' if '(PROL)' in t else 'DIF_vitD' if 'calcitriol' in t else 'DIF_control';col='p'+unit+'_'+cond;label='normal';ic=''
   else:
    parts=t.split(',')[:-1];unit=parts[0];cond='-'.join(parts[1:]);col='-'.join(parts);col=col.removesuffix('-replicate1') if unit in ['P10','P12','P13'] else col;label='';ic=''
   row=dict(accession=a,gsm=r.gsm,column=col,unit=unit,condition=cond,label=label,ic50=ic,present=col in v.columns);maps.append(row);m.append(row)
  m=pd.DataFrame(m);assert not m.column.duplicated().any();assert set(v.columns)==set(m.loc[m.present,'column']);groups[a]=m[m.present];qc.append(dict(accession=a,rows=len(d),columns=len(v.columns),unique_symbols=len(x),missing_metadata_columns=int((~m.present).sum()),scale='deposited log2 TPM' if n==2 else 'log1p CPM'))
 save('A3_mapping',maps);save('A3_qc',qc)
 # Historical evidence replay; original published method is not claimed reproduced.
 h=z
 for k in ['M1A_cumulative_review.zip','M0_final_review.zip','M0E7_cumulative_review.zip','M0_cumulative_review.zip']: h=zipfile.ZipFile(io.BytesIO(h.read(k)))
 q=zipfile.ZipFile(io.BytesIO(h.read('M0E2_review.zip')));p=pd.read_csv(io.BytesIO(q.read('candidate_profiles.csv.gz')),compression='gzip'); assert len(p)==855792 and not p.duplicated(['profile','gene']).any(); b=p.pivot(index='profile',columns='gene',values='log1p_cpm');assert np.max(np.abs(p.log1p_cpm-np.log1p(1e6*p['count']/p.full_total)))<1e-10
 old=pd.read_csv(io.BytesIO(zipfile.ZipFile(io.BytesIO(h.read('M0E5_evidence.zip'))).read('scores.csv')));old=old[(old.denominator=='full_total')&(old.features=='all')]; replay=[]
 def dist(a,b,m): return float(cdist(np.asarray(a)[None,:],np.asarray(b)[None,:],metric=m)[0,0])
 metrics={'euclidean':'euclidean','manhattan':'cityblock','cosine':'cosine','pearson':'correlation','spearman':'correlation'}
 def dd(a,b,m): return dist(rankdata(a),rankdata(b),'correlation') if m=='spearman' else dist(a,b,metrics[m])
 for r in old.itertuples():
  a=b.loc[[r.context+'_N_1',r.context+'_N_2']].mean();t=b.loc[[r.context+'_MHF_1',r.context+'_MHF_2']].mean();ref=b.loc[r.reference];d0=dd(a,ref,r.metric);d1=dd(t,ref,r.metric);replay.append(dict(context=r.context,reference=r.reference,metric=r.metric,archived=r.score,replayed=1-d1/d0,error=abs(1-d1/d0-r.score)))
 assert max(r['error'] for r in replay)<1e-9;save('B_replay',replay)
 # Fixed marker panel, hypothesis-driven not validated; independent donor-held-out signatures.
 panels={'enterocyte':['KLF4','KRT20','CA1','FABP2'],'goblet':['TFF2','TFF3','AGR2'],'stem':['LGR5','OLFM4','ASCL2'],'proliferation':['MKI67','PCNA','TOP2A'],'stress':['ATF3','DDIT3','HSPA5']}
 save('C_marker_registry',[dict(panel=k,gene=g,provenance='predefined exploratory marker; not independently curated') for k,gs in panels.items() for g in gs]);
 v=X['GSE248274']; donors=sorted(groups['GSE248274'].unit.unique()); dif=pd.DataFrame({u:v.loc['p'+u+'_DIF_control']-v.loc['p'+u+'_PROL'] for u in donors}).T; signatures={};sigrows=[]
 for u in donors+['external']:
  train=dif if u=='external' else dif.drop(u); effect=train.mean();up=effect.nlargest(100).index;down=effect.nsmallest(100).index;signatures[u]=(up,down);sigrows.extend(dict(held_out=u,gene=g,direction=sign) for sign,gg in [(1,up),(-1,down)] for g in gg)
 save('C_signatures',sigrows)
 # Model-level profiles, no lane independence; within-resource comparisons only.
 contrasts=[]; results=[]; markers=[]; endpoint=[]
 def evaluate(a,unit,contrast,x0,x1,refs,sig):
  genes=x0.index.intersection(x1.index); delta=x1[genes]-x0[genes];up,down=sig; up=genes.intersection(up);down=genes.intersection(down)
  if len(up)>=10 and len(down)>=10: contrasts.append(dict(dataset=a,unit=unit,contrast=contrast,signature_score=delta[up].mean()-delta[down].mean(),up_n=len(up),down_n=len(down)))
  for k,gg in panels.items():
   gg=genes.intersection(gg);markers.append(dict(dataset=a,unit=unit,contrast=contrast,panel=k,n=len(gg),mean_change=delta[gg].mean()))
  for name,ref in refs.items():
   for panel,gg in [('all',genes)]+[(k,genes.intersection(g)) for k,g in panels.items()]:
    gg=gg.intersection(ref.index)
    if len(gg)<3:continue
    for metric in metrics:
     d0=dd(x0[gg],ref[gg],metric);d1=dd(x1[gg],ref[gg],metric)
     if np.isfinite(d0+d1) and d0>1e-12:results.append(dict(dataset=a,unit=unit,contrast=contrast,reference=name,panel=panel,metric=metric,n=len(gg),score=1-d1/d0))
 for u in donors:
  refs={w:v.loc['p'+w+'_DIF_control'] for w in donors if w!=u};evaluate('GSE248274',u,'DIF-PROL',v.loc['p'+u+'_PROL'],v.loc['p'+u+'_DIF_control'],refs,signatures[u]);evaluate('GSE248274',u,'vitD-DIF',v.loc['p'+u+'_DIF_control'],v.loc['p'+u+'_DIF_vitD'],refs,signatures[u])
 a='GSE237623';v=X[a];m=groups[a];agg={(u,c):v.loc[g.column].mean() for (u,c),g in m.groupby(['unit','condition'])};refs={u:agg[u,'cntrl'] for u in ['H14','H17','H20']}
 for u in sorted(m.unit.unique()):
  if (u,'treated') not in agg:continue
  evaluate(a,u,'PF-control',agg[u,'cntrl'],agg[u,'treated'],{k:r for k,r in refs.items() if k!=u},signatures['external']);g=m[m.unit==u];assert g.label.nunique()==g.ic50.nunique()==1;endpoint.append(dict(unit=u,label=g.label.iloc[0],ic50=g.ic50.iloc[0],control_records=sum(g.condition=='cntrl'),treated_records=sum(g.condition=='treated')))
 a='GSE261004';v=X[a];m=groups[a];
 for u in ['P1','P7','P14']:
  g=m[m.unit==u];c=g[g.column.str.contains('CiPDO')].column;t=g[g.column.str.contains('tumor-conventional')].column;r=g[g.column.str.contains('normal-4C')].column
  if len(c) and len(t) and len(r):evaluate(a,u,'CiPDO-tumor',v.loc[t].mean(),v.loc[c].mean(),{'same_id_normal4C':v.loc[r].mean()},signatures['external'])
 for u in ['CACO2','HCT116','HT29']:evaluate('BENEIN',u,'MHF-control',b.loc[[u+'_N_1',u+'_N_2']].mean(),b.loc[[u+'_MHF_1',u+'_MHF_2']].mean(),{},signatures['external'])
 save('D_scores',results);save('D_marker_changes',markers);save('D_signature_scores',contrasts);save('A3_endpoint_metadata',endpoint)
 r=pd.DataFrame(results);c=pd.DataFrame(contrasts);e=pd.DataFrame(endpoint); summary=r.groupby(['dataset','unit','contrast','panel','metric']).score.agg(['median','min','max','count']).reset_index();save('E_unit_summary',summary)
 # Endpoint association at eight model IDs only, exact descriptive allocation test.
 t=c[c.dataset=='GSE237623'].merge(e,on='unit');t=t[t.label!='Healthy'];assert len(t)==8; y=t.label.eq('Sensetive').to_numpy();v=t.signature_score.to_numpy();obs=v[y].mean()-v[~y].mean();null=[]
 for ids in combinations(range(8),4):
  mask=np.isin(np.arange(8),ids);null.append(v[mask].mean()-v[~mask].mean())
 save('E_endpoint_association',[dict(n=8,contrast=obs,allocation_fraction=np.mean(np.abs(null)>=abs(obs)-1e-12),allocations=len(null),interpretation='descriptive sensitivity association, not reversion or formal randomization inference')]);save('E_endpoint_allocations',[dict(value=x) for x in null]);save('E_endpoint_units',t)
 issues=[dict(stage='A3',issue='P12 absent; lane/replicate and functional linkage unresolved'),dict(stage='B',issue='M0 score replay only; original published BENEIN procedure not reproduced'),dict(stage='C',issue='marker panel exploratory; donor-held-out signature not functional gold standard'),dict(stage='D',issue='standard distance and signed expression contrast comparators only; no published TReD implementation'),dict(stage='E',issue='independent molecular evaluation only; no cytotoxic negative control or functional calibration')];save('issues',issues)
 save('decisions',[dict(id=248+i,decision=x['issue'],evidence=x['stage']+' exported tables',rationale='avoid unsupported claims',alternative='defer or obtain missing evidence',assumption='deposited metadata accurate',limitation=x['issue'],verdict='conditional descriptive only',reopen='new verified source evidence') for i,x in enumerate(issues)])
 (out/'stage_gate.json').write_text(json.dumps(dict(gate='M1_A3_E_EXPLORATORY_REVIEW_REQUIRED',training_authorized=False,method_authorized=False,published_reproduction=False,functional_validation=False,input_sha256=SHA,replay_count=len(replay),environment=dict(python=sys.version,numpy=np.__version__,pandas=pd.__version__)),indent=2))
 return out