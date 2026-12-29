from google.colab import files
import pathlib, hashlib, zipfile, json, requests, pandas as pd, gzip, re, io, platform
from datetime import datetime, timezone
from pathlib import Path
uploaded=files.upload()
assert len(uploaded)==1
prior=next(iter(uploaded.values()))
assert hashlib.sha256(prior).hexdigest()==EXPECTED
with zipfile.ZipFile(io.BytesIO(prior)) as z:
    assert z.testzip() is None
root=Path('/content/M1A_qualification'); root.mkdir(exist_ok=True)
registry=[]; samples=[]; issues=[]; inventory=[]
for acc,role in [('GSE237623','cancer differentiation'),('GSE248274','normal differentiation'),('GSE261004','mechanistic support')]:
    base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}'
    url=f'{base}/soft/{acc}_family.soft.gz'
    try:
        r=requests.get(url,timeout=120); r.raise_for_status(); data=r.content
        s=gzip.decompress(data).decode('utf-8',errors='replace')
        assert f'^SERIES = {acc}' in s
        (root/f'{acc}_family.soft.gz').write_bytes(data)
        for block in re.split(r'(?m)^\^SAMPLE = ',s)[1:]:
            gsm=block.splitlines()[0].strip()
            fields=[line for line in block.splitlines() if line.startswith(('!Sample_title =','!Sample_characteristics_ch1 =','!Sample_source_name_ch1 =','!Sample_treatment_protocol_ch1 =','!Sample_data_processing =','!Sample_supplementary_file ='))]
            samples.append(dict(accession=acc,gsm=gsm,source_fields='\n'.join(fields),donor_verified=False,endpoint_link_verified=False))
        for line in s.splitlines():
            if line.startswith('!Series_supplementary_file ='):
                inventory.append(dict(accession=acc,url=line.split(' = ',1)[1],content_verified=False))
        registry.append(dict(accession=acc,role=role,metadata='PASS',sha256=hashlib.sha256(data).hexdigest(),approved=False))
    except Exception as e:
        issues.append(dict(accession=acc,error=repr(e)))
        registry.append(dict(accession=acc,role=role,metadata='FAIL',approved=False))
for name,rows,cols in [('registry',registry,['accession','role','metadata','approved']),('samples',samples,['accession','gsm','source_fields','donor_verified','endpoint_link_verified']),('supplementary_inventory',inventory,['accession','url','content_verified']),('issues',issues,['accession','error'])]:
    pd.DataFrame(rows if rows else [],columns=None if rows else cols).to_csv(root/f'{name}.csv',index=False)
(root/'stage_gate.json').write_text(json.dumps(dict(gate='M1A_METADATA_REVIEW_REQUIRED',approved_datasets=0,training_authorized=False,input_sha256=EXPECTED,utc=datetime.now(timezone.utc).isoformat(),python=platform.python_version(),pandas=pd.__version__,requests=requests.__version__),indent=2))
(root/'decisions.csv').write_text('id,decision,rationale,alternative,assumption,limitation,verdict\nD239,Preserve original metadata,Prevent label fabrication,Infer labels,None,Manual linkage unresolved,Adopt\nD240,No automatic dataset approval,Endpoint linkage requires review,Approve by accession,None,Metadata only,Adopt\n')
(root/'execution_code.py').write_text(SOURCE)
entries={'M0_final_review.zip':prior,**{'M1A/'+f.name:f.read_bytes() for f in root.iterdir() if f.is_file()}}
manifest={k:dict(bytes=len(v),sha256=hashlib.sha256(v).hexdigest()) for k,v in entries.items()}
for name in ['M1A_cumulative_review.zip','M1A_full_evidence.zip']:
    with zipfile.ZipFile('/content/'+name,'w',zipfile.ZIP_DEFLATED) as z:
        for k,v in entries.items(): z.writestr(k,v)
        z.writestr('MANIFEST.json',json.dumps(manifest,indent=2))
    with zipfile.ZipFile('/content/'+name) as z: assert z.testzip() is None
    files.download('/content/'+name)
