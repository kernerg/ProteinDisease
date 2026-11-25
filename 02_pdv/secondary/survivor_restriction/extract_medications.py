"""Restricted O2 extraction: no participant rows printed; run on a compute node."""
import csv, gzip, pathlib, re, json, collections, datetime, os
assert os.environ.get('SLURM_JOB_ID'), 'Compute allocation required'
csv.field_size_limit(10000000)
HERE=pathlib.Path(os.environ['PD_RUN_ROOT'])/'02_pdv/secondary/survivor_restriction'
RAW=pathlib.Path(os.environ['PD_SOURCE_ROOT'])/'raw/ukb'
OUT=HERE
OUT.mkdir(parents=True,exist_ok=True)
ids={r['eid'] for r in csv.DictReader(open(HERE/'ids.tsv'),delimiter='\t')}
# Explicit generic and brand vocabulary. Coding and text matches are retained for audit.
terms={
 'ACEi':r'captopril|enalapril|lisinopril|perindopril|ramipril|quinapril|fosinopril|trandolapril|cilazapril|imidapril|moexipril|zofenopril|capoten|innovace|zestril|carace|coversyl|tritace|accupro|staril|gopten|inhibace|tanatril|univasc|co.?zidocapt|zestoretic|carace.?plus|innozide|accuretic|coversyl.?plus|tritazide',
 'ARB':r'losartan|valsartan|candesartan|irbesartan|telmisartan|olmesartan|eprosartan|azilsartan|cozaar|diovan|amias|aprovel|micardis|olmetec|teveten|edarbi|co.?aprovel|co.?diovan|cozaar.?comp|micardis.?plus|olmetec.?plus|exforge|sevikar|entresto',
 'CCB':r'amlodipine|nifedipine|felodipine|lercanidipine|lacidipine|isradipine|nicardipine|nisoldipine|verapamil|diltiazem|adipine|adalat|coracten|adalat|amlong|amlostin|istin|plendil|zanidip|motens|lomir|cardene|securon|angitil|tildiem|adizem|dilzem|exforge|sevikar',
 'beta_blocker':r'atenolol|bisoprolol|metoprolol|propranolol|carvedilol|nebivolol|labetalol|acebutolol|nadolol|oxprenolol|pindolol|celiprolol|betaxolol|timolol|tenormin|emcor|cardicor|lopresor|inderal|eucardic|nebilet|trandate|sectral|corgard|trasicor|visken|celectol|tenoret|kalten|co.?tenidone',
 'diuretic':r'bendroflumethiazide|bendrofluazide|indapamide|chlortalidone|chlorthalidone|hydrochlorothiazide|hydroflumethiazide|cyclopenthiazide|metolazone|xipamide|furosemide|frusemide|bumetanide|torasemide|torsemide|spironolactone|eplerenone|amiloride|triamterene|navidrex|natrilix|hygroton|aprinox|centyl|lasix|burinex|torem|aldactone|inspra|moduretic|dyazide|co.?amilofruse|co.?amilozide|tenoret|co.?tenidone|co.?aprovel|co.?diovan|cozaar.?comp|micardis.?plus|olmetec.?plus|zestoretic|carace.?plus|innozide|accuretic|coversyl.?plus|tritazide',
 'other_antihypertensive':r'doxazosin|prazosin|terazosin|indoramin|methyldopa|clonidine|moxonidine|hydralazine|minoxidil|aliskiren|cardura|hypovase|hytrin|baratol|aldomet|catapres|physiotens|apresoline|loniten|rasilez'
}
patterns={k:re.compile(r'\b(?:'+v+r')\b',re.I) for k,v in terms.items()}
def classify(name,bnf=''):
 # Exclude topical/ocular preparations; they do not define systemic exposure.
 if re.search(r'eye|ophthalm|drops|cream|ointment|scalp|topical|sotalol',name,re.I):return []
 if re.search(r'timolol|betaxolol|minoxidil',name,re.I) and not re.search(r'tablet|capsule|oral|loniten',name,re.I):return []
 if re.sub(r'[^0-9]','',bnf).startswith(('11','13')):return []
 found={k for k,p in patterns.items() if p.search(name)}
 b=re.sub(r'[^0-9]','',bnf)
 for prefix,k in [('02050501','ACEi'),('02050502','ARB'),('020400','beta_blocker'),('020602','CCB'),('020201','diuretic'),('020202','diuretic'),('020203','diuretic'),('020204','diuretic')]:
  if b.startswith(prefix):found.add(k)
 return sorted(found)
lookup={}; mapping=[]
for r in csv.DictReader(open(pathlib.Path(os.environ['PD_SOURCE_ROOT'])/'intermediate/medications/hypertension/coding4.tsv'),delimiter='\t'):
 cls=classify(r['meaning'])
 if cls:lookup[r['coding']]=cls;mapping.append([r['coding'],r['meaning'],';'.join(cls)])
def write(name,header,rows):
 with open(OUT/name,'w') as f:
  w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)
write('self_report_drug_class_map.tsv',['coding','meaning','classes'],mapping)
(OUT/'classification_rules.json').write_text(json.dumps(terms,indent=2))
base=[]; n=0
with gzip.open(RAW/'assessment/ukb31063.phenotypes.csv.bgz','rt',encoding='latin1') as f:
 reader=csv.reader(f);header=next(reader);ei=header.index('eid')
 wanted=[i for i,s in enumerate(header) if re.match(r'^(20003|6153|6177|137|53)-',s)]
 for row in reader:
  if row[ei] not in ids:continue
  base.append([row[ei]]+[row[i] for i in wanted]);n+=1
write('assessment_medication_fields.tsv',['eid']+[header[i] for i in wanted],base)
print('Assessment participants extracted:',n,flush=True)
gpids=collections.Counter(); all_dates={}; drugs=collections.Counter(); selected=[]
with open(RAW/'primary_care/ukb31063.gp_scripts.20231204.txt',encoding='latin1') as f:
 reader=csv.DictReader(f,delimiter='\t')
 for r in reader:
  eid=r['eid']
  if eid not in ids:continue
  gpids[eid]+=1
  try:date=datetime.datetime.strptime(r['issue_date'],'%d/%m/%Y').date().isoformat()
  except:date=''
  if date and date not in {'1900-01-01','1901-01-01','1902-02-02','1903-03-03','2037-07-07'}:
   if eid not in all_dates:all_dates[eid]=[date,date]
   all_dates[eid]=[min(all_dates[eid][0],date),max(all_dates[eid][1],date)]
  cls=classify(r.get('drug_name',''),r.get('bnf_code',''))
  if cls:
   selected.append([eid,date,r['data_provider'],r.get('drug_name',''),r.get('bnf_code',''),r.get('read_2',''),r.get('dmd_code',''),r.get('quantity',''),';'.join(cls)])
   drugs[(r.get('drug_name',''),r.get('bnf_code',''),';'.join(cls))]+=1
write('antihypertensive_prescriptions.tsv',['eid','issue_date','data_provider','drug_name','bnf_code','read_2','dmd_code','quantity','classes'],selected)
write('gp_prescription_availability.tsv',['eid','n_all_prescriptions','first_any_prescription','last_any_prescription'],[[eid,gpids[eid]]+all_dates.get(eid,['','']) for eid in sorted(ids)])
write('observed_drug_class_audit.tsv',['drug_name','bnf_code','classes','n_records'],[list(k)+[v] for k,v in drugs.most_common()])
(OUT/'extraction_summary.json').write_text(json.dumps({'paper_cohort_N':len(ids),'assessment_rows':n,'any_gp_prescription_participants':len(gpids),'antihypertensive_records':len(selected),'raw_files':[str(RAW/'assessment/ukb31063.phenotypes.csv.bgz'),str(RAW/'primary_care/ukb31063.gp_scripts.20231204.txt')],'note':'Record dates are first/last observed prescriptions, not registration coverage or treatment initiation.'},indent=2))
print('GP participants:',len(gpids),'antihypertensive records:',len(selected),flush=True)
