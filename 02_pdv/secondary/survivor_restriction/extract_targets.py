import csv,re,pathlib,datetime,os,json,collections
assert os.environ.get('SLURM_JOB_ID')
S=pathlib.Path(os.environ['PD_RUN_ROOT'])/'02_pdv/secondary/survivor_restriction'
D=S
ids={r['eid'] for r in csv.DictReader(open(S/'ids.tsv'),delimiter='\t')}
terms={'metformin':r'\b(metformin|glucophage|glucient|diagemet|bolamyn|sukkarto|metabet|axpinet|yaltormin|meijumet|metuxtan|risidon|avandamet|competact|glubrava|janumet|efficib|ristfor|velmetia|jentadueto|komboglyze|vipdomet|vokanamet|eucreas|icandra|zomarist|synjardy|ebymect|xigduo)\b','direct_renin_inhibitor':r'\b(aliskiren|rasilez|tekturna)\b'}
pat={k:re.compile(v,re.I) for k,v in terms.items()};mapping=[]
for r in csv.DictReader(open(pathlib.Path(os.environ['PD_SOURCE_ROOT'])/'intermediate/medications/hypertension/coding4.tsv'),delimiter='\t'):
 cl=[k for k,p in pat.items() if p.search(r['meaning'])]
 if cl:mapping.append([r['coding'],r['meaning'],';'.join(cl)])
with open(D/'target_medication_code_map.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['coding','meaning','classes']);w.writerows(mapping)
count=collections.Counter();n=0
with open(pathlib.Path(os.environ['PD_SOURCE_ROOT'])/'raw/ukb/primary_care/ukb31063.gp_scripts.20231204.txt',encoding='latin1') as f,open(D/'target_prescriptions.tsv','w') as dst:
 rd=csv.reader(f,delimiter='\t');h=next(rd);ix={k:h.index(k) for k in h};w=csv.writer(dst,delimiter='\t');w.writerow(['eid','issue_date','drug_name','bnf_code','classes'])
 for r in rd:
  if r[ix['eid']] not in ids:continue
  name=r[ix['drug_name']];cl=[k for k,p in pat.items() if p.search(name)]
  if not cl:continue
  try:dt=datetime.datetime.strptime(r[ix['issue_date']],'%d/%m/%Y').date().isoformat()
  except:continue
  if dt in {'1900-01-01','1901-01-01','1902-02-02','1903-03-03','2037-07-07'}:continue
  w.writerow([r[ix['eid']],dt,name,r[ix['bnf_code']],';'.join(cl)]);n+=1;count[(name,';'.join(cl))]+=1
with open(D/'target_drug_name_audit.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['drug_name','classes','n_records']);w.writerows([list(k)+[v] for k,v in count.most_common()])
(D/'target_mapping_provenance.json').write_text(json.dumps({'patterns':terms,'sources':['https://www.ema.europa.eu/en/medicines/human/referrals/metformin-metformin-containing-medicines','https://mca.sps.nhs.uk/mca/metformin-500mg-modified-release-tablets-somex-pharma'],'raw_source':'ukb31063.gp_scripts.20231204.txt','n_records':n},indent=2));print('Extracted target prescriptions:',n,flush=True)
