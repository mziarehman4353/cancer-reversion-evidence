
from pathlib import Path
import zipfile, hashlib, json, gzip, re, io, shutil, datetime
import pandas as pd
import requests
from google.colab import files
root=Path('/content/M1A2')
root.mkdir(exist_ok=False)
out=root/'M1A2'; out.mkdir()
uploaded=files.upload()
name='M1A_cumulative_review.zip'
assert name in uploaded
blob=uploaded[name]
sha=lambda b: hashlib.sha256(b).hexdigest()
assert sha(blob)=='c155742d77edb259165ac51315d4becb18f818653d129f9e66a95ff6cb3bd7b7'
z=zipfile.ZipFile(io.BytesIO(blob))
assert z.testzip() is None
manifest=json.loads(z.read('MANIFEST.json'))
assert set(manifest)==set(z.namelist())-{'MANIFEST.json'}
for n,v in manifest.items():
    b=z.read(n); assert len(b)==v['bytes'] and sha(b)==v['sha256']
inventory=pd.read_csv(z.open('M1A/supplementary_inventory.csv'))
samples=[]
for n in z.namelist():
    if not n.endswith('_family.soft.gz'): continue
    accession=Path(n).name.split('_')[0]
    t=gzip.decompress(z.read(n)).decode()
    for block in re.split(r'(?m)^\^SAMPLE = ',t)[1:]:
        gsm=block.splitlines()[0].strip()
        fields={}
        for line in block.splitlines()[1:]:
            if line.startswith('^'): break
            if line.startswith('!Sample_') and ' = ' in line:
                k,v=line.split(' = ',1); fields.setdefault(k,[]).append(v)
        title=fields.get('!Sample_title',[''])[0]
        chars=fields.get('!Sample_characteristics_ch1',[])
        model=title.split('_')[0].split('-colon')[0] if accession=='GSE237623' else (re.search(r'Patient #(\d+)',title).group(1) if accession=='GSE248274' and re.search(r'Patient #(\d+)',title) else title.split(',')[0])
        samples.append(dict(accession=accession,gsm=gsm,title=title,candidate_group=model,characteristics=json.dumps(chars),fields=json.dumps(fields),replicate_verified=False,endpoint_link_verified=False))
s=pd.DataFrame(samples); assert len(s)==96 and s.gsm.is_unique
s.to_csv(out/'sample_registry.csv',index=False)
raw=root/'source'; raw.mkdir()
records=[]; previews=[]
for row in inventory.itertuples():
    url=row.url.replace('ftp://','https://',1)
    if url.endswith('.tar'):
        records.append(dict(accession=row.accession,url=url,status='DEFERRED_RAW_ARCHIVE')); continue
    path=raw/url.rsplit('/',1)[-1]
    try:
        with requests.get(url,stream=True,timeout=(30,120)) as r:
            r.raise_for_status()
            size=0
            with path.open('wb') as f:
                for chunk in r.iter_content(1024*1024):
                    size+=len(chunk)
                    if size>300*1024**2: raise ValueError('compressed size cap')
                    f.write(chunk)
        h=hashlib.sha256()
        with path.open('rb') as f:
            for chunk in iter(lambda:f.read(1024*1024),b''): h.update(chunk)
        with gzip.open(path,'rt',encoding='utf-8-sig') as f:
            lines=[f.readline() for _ in range(8)]
            if not lines[0]: raise ValueError('empty file')
            # read to EOF for CRC, bound decompressed text size
            total=sum(map(len,lines))
            for chunk in iter(lambda:f.read(1024*1024),''):
                total+=len(chunk)
                if total>1500*1024**2: raise ValueError('expanded size cap')
        records.append(dict(accession=row.accession,url=url,status='ACQUIRED_GZIP_VALID',bytes=size,sha256=h.hexdigest(),expanded_chars=total,filename=path.name))
        previews.append(dict(accession=row.accession,filename=path.name,first_lines=lines))
    except Exception as e:
        path.unlink(missing_ok=True)
        records.append(dict(accession=row.accession,url=url,status='FAILED',error=repr(e)))
pd.DataFrame(records).to_csv(out/'acquisition.csv',index=False)
(out/'matrix_previews.json').write_text(json.dumps(previews,indent=2))

DECISIONS=[(241, 'Accept M1A metadata integrity', '11 manifest hashes and 96 GEO records', 'Reacquire metadata', 'Archive is derived from repository', 'No live repository replay', 'PASS metadata only'), (242, 'Group V01 by candidate organoid identifier', 'Repeated model titles and IC50 labels', 'Treat sequencing records independently', 'Identifiers require source confirmation', 'Lane versus replicate unresolved', 'Conditional'), (243, 'Preserve IC50 censoring', 'above40 metadata', 'Replace with 40', 'Units and assay linkage pending', 'Not reversion endpoint', 'Mandatory'), (244, 'Use V02 within donor contrasts', 'Six complete three-condition sets', 'Unpaired comparisons', 'Donor titles accurate', 'No functional linkage yet', 'Conditional'), (245, 'Restrict V04 perturbation inference', 'One shControl record', 'Balanced inference', 'Source design accurate', 'Control variance unavailable', 'Descriptive only'), (246, 'Acquire processed expression first', 'Three supplementary gzip links', 'Download raw tar immediately', 'Processed files accessible', 'Scale and column mapping unknown', 'GO acquisition only'), (247, 'Separate full and review exports', 'User cumulative protocol', 'Include all matrices in compact archive', 'Full archive stored locally', 'Next numerical stage may need matrices', 'Mandatory')]
pd.DataFrame(DECISIONS,columns=['id','decision','evidence','alternative','assumption','limitation','verdict']).to_csv(out/'decisions.csv',index=False)
(out/'stage_gate.json').write_text(json.dumps(dict(gate='M1A2_EXPRESSION_REVIEW_REQUIRED',approved_datasets=0,scoring_authorized=False,training_authorized=False,input_sha256=sha(blob),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),acquired=sum(r['status']=='ACQUIRED_GZIP_VALID' for r in records)),indent=2))
# Preserve executable notebook cell source when available.
try:
    (out/'execution_code.py').write_text(get_ipython().history_manager.input_hist_raw[-1])
except Exception: pass
for full in [False,True]:
    target=root/('M1A2_full_evidence.zip' if full else 'M1A2_cumulative_review.zip')
    entries={'M1A_cumulative_review.zip':blob}
    entries.update({'M1A2/'+p.name:p.read_bytes() for p in out.iterdir()})
    # Include small matrices in review, larger ones only in full.
    for p in raw.iterdir():
        if full or p.stat().st_size<=10*1024**2: entries['source/'+p.name]=p.read_bytes()
    deps=[dict(filename=p.name,sha256=next(r['sha256'] for r in records if r.get('filename')==p.name),included=('source/'+p.name in entries)) for p in raw.iterdir()]
    entries['M1A2/dependencies.json']=json.dumps(deps,indent=2).encode()
    mf={n:dict(bytes=len(b),sha256=sha(b)) for n,b in entries.items()}
    with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED) as zz:
        for n,b in entries.items(): zz.writestr(n,b)
        zz.writestr('MANIFEST.json',json.dumps(mf,indent=2))
    with zipfile.ZipFile(target) as zz: assert zz.testzip() is None
    print(target.name,target.stat().st_size)
    files.download(str(target))