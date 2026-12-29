#!/usr/bin/env python3
"""Replay archived target-metric-to-summary aggregation (no model refitting)."""
from pathlib import Path
import csv, io, zipfile, math, statistics, collections, sys
root=Path(__file__).resolve().parents[1]
locked=list(csv.DictReader((root/'review/final_evidence_lock/comparative_summary.csv').open()))
by_archive=collections.defaultdict(list)
for r in locked: by_archive[r['archive']].append(r)
errors=[]; passed=0; max_delta=0.0
for name, expected in by_archive.items():
 paths=list((root/'evidence/original_archives').rglob(name))
 assert len(paths)==1, (name, paths)
 with zipfile.ZipFile(paths[0]) as z:
  rows=list(csv.DictReader(io.TextIOWrapper(z.open('metrics.csv'),encoding='utf-8')))
 groups=collections.defaultdict(dict)
 for r in rows:
  k=(r['source'],r['destination'],r['model'])
  t=(r['fold'],r['target'])
  assert t not in groups[k], (k,t)
  groups[k][t]=float(r['rmse'])
 for r in expected:
  s,d,m=r['source'],r['destination'],r['model']
  vals=groups[s,d,m]; baseline=groups[s,d,'destination_mean']
  assert set(vals)==set(baseline)
  n=len(vals); mu=statistics.fmean(vals.values())
  worse=sum(vals[t]>baseline[t] for t in vals)
  excess=statistics.fmean(vals[t]-baseline[t] for t in vals)
  delta=max(abs(mu-float(r['mean_rmse'])),abs(excess-float(r['mean_excess'])))
  max_delta=max(max_delta,delta)
  if n!=int(r['n']) or worse!=int(r['worse_than_destination_mean']) or delta>1e-12:errors.append((name,s,d,m,n,worse,delta))
  else:passed+=1
print(f'{passed}/{len(locked)} final comparator summary rows matched; maximum absolute numeric difference {max_delta:.3g}')
if errors:
 for e in errors:print(e)
 sys.exit(1)
