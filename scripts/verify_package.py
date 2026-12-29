#!/usr/bin/env python3
"""Verify all listed package members against their SHA-256 and byte count."""
from pathlib import Path
import csv, hashlib, sys
root=Path(__file__).resolve().parents[1]
manifest=root/'review/integrity/SHA256SUMS.csv'
rows=list(csv.DictReader(manifest.open(encoding='utf-8')))
bad=[]
for r in rows:
 p=root/r['path']
 if not p.is_file():bad.append((r['path'],'missing'));continue
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 if h.hexdigest()!=r['sha256'] or p.stat().st_size!=int(r['bytes']):bad.append((r['path'],'mismatch'))
if bad:
 for x in bad:print(*x)
 sys.exit(1)
print(f'PASS: {len(rows)} package files verified.')
