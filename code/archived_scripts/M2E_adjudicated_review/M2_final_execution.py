from pathlib import Path
from google.colab import files
if not Path('M2E_cumulative_review.zip').exists(): files.upload()
assert Path('M2E_cumulative_review.zip').exists()


import zipfile,io,hashlib,json,re,pathlib,pandas as pd,numpy as np
from scipy.stats import spearmanr
ROOT=pathlib.Path.cwd(); INPUT=ROOT/'M2E_cumulative_review.zip'; OUT=ROOT/'M2_final_results'; OUT.mkdir(exist_ok=False)
def sha(b):return hashlib.sha256(b).hexdigest()
def walk(z):
 for n in z.namelist():
  if n.endswith('.zip'):yield from walk(zipfile.ZipFile(io.BytesIO(z.read(n))))
  else:yield n,z.read(n)
z=zipfile.ZipFile(INPUT); assert z.testzip() is None
for n,v in json.loads(z.read('MANIFEST.json')).items():assert sha(z.read(n))==v['sha256'] and len(z.read(n))==v['bytes']
files=dict(walk(z)); sig=pd.read_csv(io.BytesIO(files['frozen_signatures.csv']));assert len(sig)==1750
sig.to_csv(OUT/'frozen_signatures.csv',index=False)
meta=z.read('GSE218558_metadata_extract.txt').decode(); rows=[]
for block in meta.split('^SAMPLE = ')[1:]:
 def get(k):return re.search('^'+re.escape(k)+'(.*)$',block,re.M).group(1).strip()
 rows.append(dict(gsm=block.splitlines()[0],title=get('!Sample_title = '),treatment=get('!Sample_characteristics_ch1 = treatment: ')))
md=pd.DataFrame(rows);md.to_csv(OUT/'metadata.csv',index=False)
mat={};maps=[];qc=[];scores=[];coverage=[]
for model in ['P1','P7']:
 n=next(n for n in files if 'matrix_DR_'+model+'_vs_' in n);d=pd.read_csv(io.BytesIO(files[n]),compression='gzip'); cols=list(d.columns[-9:]); symbols=d.iloc[:,0].str.split('|',regex=False).str[1] if model=='P1' else d['SYMBOL']; keep=symbols.notna() & ~symbols.duplicated(keep=False);x=d.loc[keep,cols].copy();x.index=symbols[keep];assert np.isfinite(x).all().all() and (x>=0).all().all();x=np.log2(1+x);mat[model]=x
 qc.append(dict(model=model,rows=len(d),retained=len(x),scale='log2(1+FPKM)' if model=='P1' else 'log2(1+TPM)'))
 for c in cols:
  group='DMSO' if 'parental' in c else '5-FU' if '5FU' in c else 'Cisplatin';rep=int(re.search(r'replicate_(\d)',c)[1]); matches=md[md.title.str.contains(model)&(md.treatment==group)&md.title.str.endswith('rep'+str(rep))];assert len(matches)==1;maps.append(dict(model=model,column=c,gsm=matches.iloc[0].gsm,group=group,rep=rep))
 for group,ix in [('5-FU',3),('Cisplatin',6)]:
  delta=x.iloc[:,ix:ix+3].mean(axis=1)-x.iloc[:,:3].mean(axis=1)
  for size,g in sig.groupby('size'):
   present=g.gene.isin(delta.index);coverage.append(dict(model=model,group=group,size=size,available=int(present.sum()),required=len(g)))
   g=g.loc[present]; v=delta.loc[g.gene].to_numpy(); s=float(np.mean(v[g.sign==1])-np.mean(v[g.sign==-1])); r=float(np.sqrt(np.mean(v*v))); glob=float(np.sqrt(np.mean(delta**2))); scores.append(dict(model=model,group=group,size=size,analysis='available_gene_sensitivity',signed=s,panel_rms=r,panel_direction=s/r if r else np.nan,global_rms_available_genes=glob,global_direction_available_genes=s/glob if glob else np.nan))
for name,data in [('matrix_qc',qc),('mapping',maps),('coverage',coverage),('scores',scores)]:pd.DataFrame(data).to_csv(OUT/(name+'.csv'),index=False)
print(pd.DataFrame(coverage).to_string(index=False));print(pd.DataFrame(scores).to_string(index=False))


R_CODE='library(Seurat)\nlibrary(Matrix)\na <- read.delim("rna_multiplexing_key.tsv", stringsAsFactors=FALSE)\na$tag <- paste0("BC",a$tag)\nfor (pool in 1:2) {\n x <- Read10X_h5(sprintf("data_crispr_filtered_count_matrix_pool%d.h5",pool))\n d <- CreateSeuratObject(counts=x[["Gene Expression"]])\n h <- x[["Antibody Capture"]]; d[["HTO"]] <- CreateAssayObject(counts=h[rowSums(h)>10000,])\n d <- NormalizeData(d,assay="HTO",normalization.method="CLR",verbose=FALSE)\n set.seed(2026); d <- HTODemux(d,assay="HTO",positive.quantile=.99)\n m <- d@meta.data; key <- a[a$pool==pool,]; stopifnot(!anyDuplicated(key$tag))\n m$line <- key$line[match(m$HTO_classification,key$tag)]; m$medium <- key$medium[match(m$HTO_classification,key$tag)]\n d[["percent.mt"]] <- PercentageFeatureSet(d,pattern="^MT-"); m$percent.mt <- d$percent.mt\n keep <- m$HTO_classification.global=="Singlet" & !is.na(m$line) & !is.na(m$medium) & m$nFeature_RNA>2000 & m$percent.mt<20\n write.csv(m,file=sprintf("cell_audit_pool%d.csv",pool))\n counts <- GetAssayData(d,assay="RNA",layer="counts"); m <- m[keep,]; counts <- counts[,rownames(m),drop=FALSE]\n groups <- paste(m$line,m$medium,sep="|"); u <- unique(groups)\n agg <- sapply(u,function(g) Matrix::rowSums(counts[,groups==g,drop=FALSE])); colnames(agg)<-u\n write.csv(agg,sprintf("pseudobulk_pool%d.csv",pool)); write.csv(as.data.frame(table(groups)),sprintf("group_counts_pool%d.csv",pool),row.names=FALSE)\n}\n'
LEDGER='id,decision,evidence,rationale,alternative,assumption,limitation,verdict,reopen\nD298,Accept compact integrity,9/9 hashes; 2 reported recoveries,Accept derived evidence only,Require full source replay,Compact manifest accurate,Large sources absent,PASS,Hash mismatch\nD299,Restrict DR interpretation,GEO DR titles and series summary,Avoid acute cytotoxicity claims,Acute negative control,Metadata labels valid,Timing unknown,ADOPT,Original protocol resolves timing\nD300,Accept candidate column mapping,18 unique model/treatment/rep matches,Preserve model units,Treat columns as donors,Header labels accurate,Replicate independence unknown,DESCRIPTIVE,Mapping contradiction\nD301,Separate scales,P1 FPKM P7 TPM,Avoid pooling,Pool matrices,Deposited scales correct,Cross-platform effects,ADOPT,Comparable source measurements\nD302,Block strict signatures,20/20 incomplete coverage,Respect frozen protocol,Replace genes,Exact symbols required,Missing mappings,BLOCK,Verified exact mappings\nD303,Available-gene sensitivity,194–197 of 200 primary genes,Explore without replacing genes,No scores,Signs frozen,Post hoc coverage rule,GO_DESCRIPTIVE,Independent full coverage\nD304,Orthogonal condition-level assessment,Original Rmd HTO demux and line/medium join,Avoid cell pseudoreplication,Cell-level correlation,Original demux available,No paired cells,CONDITIONAL,Verified condition linkage\nD305,Terminate M2 acquisition expansion,Two recovery targets reported successful,Bound resources,More discovery,Current evidence sufficient for adjudication,Functional validation unresolved,GO_CLOSURE,New independently justified evidence\nD306,Block method and training,No incremental ranking benefit or qualified functional endpoint,Avoid unsupported novelty,Train classifier,Prior results retained,Small cohorts,NO_GO,Independent evidence of added value\n'
import shutil,subprocess
issues=[]
# Use local full evidence, never require re-download. Optional upload if not already mounted.
SELL=ROOT/'Sell2023_data_availability.zip'
if not SELL.exists():
 print('Optional: provide Sell ZIP or M2E_full_evidence.zip from local backup. Cancel upload to close with explicit blocker.')
 try:
  from google.colab import files as cf
  uploaded=cf.upload()
  for name in uploaded:
   if name.endswith('full_evidence.zip'):
    with zipfile.ZipFile(name) as f:
     hits=[n for n in f.namelist() if n.endswith('Sell2023_data_availability.zip')]
     if len(hits)==1:
      with f.open(hits[0]) as src, SELL.open('wb') as dst: shutil.copyfileobj(src,dst)
  del uploaded
 except Exception as e: issues.append({'stage':'Sell input','reason':str(e)})
def filehash(path):
 h=hashlib.sha256()
 with open(path,'rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
if SELL.exists():
 try:
  assert SELL.stat().st_size==673921513 and filehash(SELL)=='3a847d407b7a34aa82e355495d198ac3ea4e5aea277e7166569c76ea5297e5ae'
  with zipfile.ZipFile(SELL) as f:
   for name in ['rna_multiplexing_key.tsv','data/data_crispr_filtered_count_matrix_pool1.h5','data/data_crispr_filtered_count_matrix_pool2.h5']:
    with f.open(name) as src,(OUT/pathlib.Path(name).name).open('wb') as dst:shutil.copyfileobj(src,dst)
   # Original author-processed, resampled protein table; descriptive only.
   sums=[]
   with f.open('data/data_crispr_RUC_sampled.csv') as src:
    for chunk in pd.read_csv(src,chunksize=50000):
     keys=['rep','line','medium']; markers=[m for m in ['KRT20','CK20','EphB2','LGR5','Ki.67','Ki-67'] if m in chunk.columns]; assert set(keys)<=set(chunk.columns)
     if not markers: raise ValueError('No prespecified protein marker columns; inspect schema')
     sums.append(chunk.groupby(keys)[markers].agg(['sum','count']))
   totals=pd.concat(sums).groupby(level=[0,1,2]).sum(); protein=pd.DataFrame({m:totals[(m,'sum')]/totals[(m,'count')] for m in markers});protein.to_csv(OUT/'protein_condition_means.csv')
 except Exception as e:issues.append({'stage':'Sell source/protein','reason':str(e)})
 if (OUT/'rna_multiplexing_key.tsv').exists():
  (OUT/'demux.R').write_text(R_CODE)
  try:
   subprocess.run(['Rscript','demux.R'],cwd=OUT,check=True,timeout=3600)
  except Exception as e:issues.append({'stage':'RNA demultiplexing','reason':str(e)+'; requires R Seurat and Matrix; no guessed HTO labels'})
else:issues.append({'stage':'Sell source','reason':'Verified large dependency not supplied'})
# Compare condition contrasts, never pool cells or pretend RNA/protein pairing.
try:
 pools=[pd.read_csv(OUT/f'pseudobulk_pool{i}.csv',index_col=0) for i in [1,2]]
 for x in pools:assert x.index.is_unique
 allgenes=pools[0].index.union(pools[1].index); assert set(pools[0].index)==set(pools[1].index)
 agg=pd.concat([x.reindex(allgenes) for x in pools],axis=1).T.groupby(level=0).sum().T
 agg.to_csv(OUT/'rna_condition_counts.csv.gz',compression='gzip'); x=np.log2(1+agg.div(agg.sum(axis=0),axis=1)*1e6)
 pr=pd.read_csv(OUT/'protein_condition_means.csv');pr['line']=pr.line.str.replace('_CO','',regex=False); pr=pr.groupby(['line','medium']).mean(numeric_only=True)
 res=[]
 for line in sorted({c.split('|')[0] for c in x.columns}):
  for medium in ['EN','N']:
   a,b=line+'|WREN',line+'|'+medium
   if a not in x or b not in x:continue
   delta=x[b]-x[a]
   for size,g in sig.groupby('size'):
    g=g[g.gene.isin(delta.index)];v=delta.loc[g.gene].to_numpy();r=np.sqrt(np.mean(v*v));s=np.mean(v[g.sign==1])-np.mean(v[g.sign==-1]);row=dict(line=line,medium=medium,size=size,available=len(g),required=2*size,signed=s,panel_rms=r,panel_direction=s/r if r else np.nan,global_rms=np.sqrt(np.mean(delta**2)),analysis='condition_level_available_gene_sensitivity')
    if (line,'WREN') in pr.index and (line,medium) in pr.index:
     for marker in pr.columns:
      if marker!='rep':row['protein_delta_'+marker]=pr.loc[(line,medium),marker]-pr.loc[(line,'WREN'),marker]
    res.append(row)
 pd.DataFrame(res).to_csv(OUT/'orthogonal_contrasts.csv',index=False)
except Exception as e:issues.append({'stage':'Orthogonal contrasts','reason':str(e)})
pd.DataFrame(issues,columns=['stage','reason']).to_csv(OUT/'issues.csv',index=False)
(OUT/'stage_gate.json').write_text(json.dumps({'gate':'M2_FINAL_REVIEW_REQUIRED','strict_chemotherapy_scores':0,'available_gene_scores':len(scores),'orthogonal_contrasts_present':(OUT/'orthogonal_contrasts.csv').exists(),'functional_validation_authorized':False,'method_authorized':False,'training_authorized':False},indent=2))


# Preserve original input and every new record. Large dependencies remain explicitly listed.
(OUT/'decisions.csv').write_text(LEDGER)
(OUT/'dependency_manifest.json').write_text(json.dumps(json.loads(z.read('omitted_dependencies.json')),indent=2))
for name in ['M2_final_cumulative_review.zip','M2_final_full_evidence.zip']:
 with zipfile.ZipFile(ROOT/name,'w',zipfile.ZIP_DEFLATED) as f:
  manifest={}
  omitted=[]
  paths=[INPUT]+list(OUT.iterdir())
  if name.endswith('full_evidence.zip') and SELL.exists():paths.append(SELL)
  for path in paths:
   if not path.is_file():continue
   arc=path.name if path==INPUT or path==SELL else 'M2_final/'+path.name
   if name.endswith('review.zip') and path.stat().st_size>10*2**20 and path!=INPUT:
    omitted.append({'file':arc,'bytes':path.stat().st_size,'sha256':filehash(path)});continue
   f.write(path,arc);manifest[arc]={'bytes':path.stat().st_size,'sha256':filehash(path)}
  payload=json.dumps(omitted,indent=2).encode(); f.writestr('export_omissions.json',payload); manifest['export_omissions.json']={'bytes':len(payload),'sha256':sha(payload)}
  f.writestr('MANIFEST.json',json.dumps(manifest,indent=2))
 print(name)
