#!/usr/bin/env python3
"""Extract only prespecified baseline fields for the canonical participants.

Run on an approved compute node. Stream the source export once; never load
its thousands of unrelated phenotype columns into memory. No source is edited.
"""
import argparse,csv,gzip,json,os
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('source');p.add_argument('ids');p.add_argument('output');a=p.parse_args()
ids={x.strip() for x in open(a.ids) if x.strip()};assert len(ids)==31082
fields=[189,904,1070,1190,1200,1289,1299,1309,1349,1369,1379,1389,1498,1558,20116,20117,24005,24006,24007,24008]
columns=[f'{x}-0.0' for x in fields]+[f'6144-0.{j}' for j in range(4)]
out=Path(a.output);out.parent.mkdir(parents=True,exist_ok=True)
if out.exists() and Path(str(out)+'.COMPLETE').exists():raise SystemExit('Reusing completed baseline extraction')
seen=set();missing={c:0 for c in columns};csv.field_size_limit(100000000)
with gzip.open(a.source,'rt',newline='',encoding='latin-1') as f,gzip.open(str(out)+'.tmp','wt',newline='') as g:
 reader=csv.reader(f);header=next(reader)
 assert all(c in header for c in ['eid']+columns)
 positions=[header.index(c) for c in ['eid']+columns];eid_index=positions[0]
 writer=csv.writer(g,delimiter='\t');writer.writerow(['eid']+columns)
 for row in reader:
  eid=row[eid_index]
  if eid not in ids:continue
  assert eid not in seen;seen.add(eid)
  values=[row[j] for j in positions];writer.writerow(values)
  for c,v in zip(columns,values[1:]):missing[c]+=v.strip() in ('','NA','NaN')
assert seen==ids,(len(seen),len(ids))
os.replace(str(out)+'.tmp',out)
meta={'source':os.path.abspath(a.source),'source_encoding':'latin-1 (byte-preserving; selected fields numeric)','source_bytes':os.path.getsize(a.source),'source_mtime':os.path.getmtime(a.source),'participants':len(seen),'instance':0,'columns':columns,'blank_counts':missing,'note':'Raw negative response codes retained for explicit downstream recoding; all four particulate fields retained pending final specification.'}
Path(str(out)+'.json').write_text(json.dumps(meta,indent=2)+'\n')
Path(str(out)+'.COMPLETE').write_text('All 31082 canonical participants extracted; instance zero only\n')
print('PASS: baseline extraction,',len(seen),'participants,',len(columns),'fields')
