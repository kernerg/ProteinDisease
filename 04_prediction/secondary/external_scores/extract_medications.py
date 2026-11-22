import csv,gzip,os,sys,re,ast,datetime,json
assert os.environ.get('SLURM_JOB_ID')
src,dest=sys.argv[1:];out=os.path.dirname(dest)
cohort={r['eid']:datetime.date.fromisoformat(r['baseline_date'][:10]) for r in csv.DictReader(open(os.path.join(out,'participant_dates.tsv')),delimiter='\t')}
S=os.path.join(os.environ['PD_SOURCE_ROOT'],'intermediate/medications')
lookup={r['coding']:r['classes'].split(';') for r in csv.DictReader(open(S+'/hypertension/self_report_drug_class_map.tsv'),delimiter='\t')}
met={r['coding'] for r in csv.DictReader(open(S+'/all_disease/target_medication_code_map.tsv'),delimiter='\t') if 'metformin' in r['classes'].split(';')}
cl=['ACEi','ARB','CCB','beta_blocker','diuretic','other_antihypertensive'];ex={eid:{k:False for k in cl+['metformin']} for eid in cohort}
ns={'re':re}
f=os.path.join(os.environ['PD_EXPANDED_CODE_ROOT'],'shared/medications/hypertension_rules.py')
for n in ast.parse(open(f).read()).body:
 if (isinstance(n,ast.FunctionDef) and n.name=='classify') or (isinstance(n,ast.Assign) and any(isinstance(v,ast.Name) and v.id in ['terms','patterns'] for v in n.targets)):exec(compile(ast.Module(body=[n],type_ignores=[]),'frozen_rules','exec'),ns)
ms={'re':re}
f=os.path.join(os.environ['PD_EXPANDED_CODE_ROOT'],'shared/medications/metformin_rules.py')
for n in ast.parse(open(f).read()).body:
 if isinstance(n,ast.Assign) and any(isinstance(v,ast.Name) and v.id in ['terms','pat'] for v in n.targets):exec(compile(ast.Module(body=[n],type_ignores=[]),'frozen_metformin_rules','exec'),ms)
with gzip.open(src,'rt',encoding='latin-1',newline='') as f,open(dest+'.tmp','w',newline='') as o:
 r=csv.reader(f);h=next(r);ei=h.index('eid');ix=[i for i,x in enumerate(h) if x=='eid' or x.startswith(('20003-0.','137-0.','6153-0.','6177-0.'))];mi=[i for i in ix if h[i].startswith('20003-0.')];assert mi
 w=csv.writer(o,delimiter='\t',lineterminator='\n');w.writerow([h[i] for i in ix]);seen=set()
 for row in r:
  eid=row[ei]
  if eid not in cohort:continue
  assert eid not in seen;seen.add(eid);w.writerow([row[i] for i in ix])
  for i in mi:
   try:code=str(int(float(row[i])))
   except ValueError:continue
   for k in lookup.get(code,[]):ex[eid][k]=True
   if code in met:ex[eid]['metformin']=True
assert seen==set(cohort)
sentinels={'1900-01-01','1901-01-01','1902-02-02','1903-03-03','2037-07-07'};n=0
raw=os.environ['PD_GP_PRESCRIPTIONS']
with open(raw,encoding='latin1') as f:
 for r in csv.DictReader(f,delimiter='\t'):
  eid=r['eid']
  if eid not in cohort:continue
  try:dt=datetime.datetime.strptime(r['issue_date'],'%d/%m/%Y').date()
  except ValueError:continue
  if dt.isoformat() in sentinels or dt<datetime.date(1900,1,1) or dt>datetime.date(2023,12,4):continue
  if not 0<=(cohort[eid]-dt).days<=180:continue
  name=r.get('drug_name','');classes=ns['classify'](name,r.get('bnf_code',''))
  for k in classes:ex[eid][k]=True
  if ms['pat']['metformin'].search(name):ex[eid]['metformin']=True
  n+=1
names=['eid']+['primary_'+k for k in cl]+['metformin','RAAS']
with open(out+'/derived_medication_exposures.tsv.tmp','w') as f:
 w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(names)
 for eid,z in ex.items():w.writerow([eid]+[int(z[k]) for k in cl]+[int(z['metformin']),int(z['ACEi'] or z['ARB'])])
os.replace(out+'/derived_medication_exposures.tsv.tmp',out+'/derived_medication_exposures.tsv');os.replace(dest+'.tmp',dest)
open(dest+'.complete','w').write(str(len(seen))+'\n');print(json.dumps({'N':len(seen),'baseline_GP_records':n,'window_days':180}),flush=True)
