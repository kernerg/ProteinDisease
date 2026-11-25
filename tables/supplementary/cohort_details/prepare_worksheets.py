#!/usr/bin/env python3
# Assemble the plain cohort/medication worksheets from regenerated summaries.
import csv, json, re
from collections import defaultdict, Counter
from pathlib import Path

def read(path, delimiter='\t'):
    with open(path, encoding='utf-8-sig') as f:
        return list(csv.DictReader(f, delimiter=delimiter))

import os
results=Path(os.environ['PD_RUN_ROOT'])
source=Path(os.environ['PD_SOURCE_ROOT'])
m=results/'tables/supplementary/cohort_details/medication_review'
c=results/'tables/supplementary/cohort_details'

counts=read(c/'case_counts.tsv')
prev={r['code']:r for r in read(c/'baseline_case_counts.tsv')}
temporal={r['code']:int(r['n_incident']) for r in read(c/'baseline_case_counts.tsv')}
snapshot={r['code']:int(r['n_incident_0to10']) for r in read(c/'baseline_case_counts.tsv')}
labels={r['code']:re.sub(r'^Diagnoses - main ICD10: \w+ ', '',r['description']) for r in read(c/'codes.tsv')}
matched={r['code']:int(r['n_incident_matched']) for r in read(c/'baseline_case_counts.tsv')}
classes=read(m/'pooled_associations.tsv')
member=read(source/'intermediate/medications/all_disease/selected_pooled_class_members.tsv')
manifest=read(source/'intermediate/medications/all_disease/baseline_medication_feature_manifest.tsv')
audit=read(source/'reference/medication_review/disease_medication_simple.csv',',')
audit={next(iter(r.values())).split(' — ')[0]:list(r.values())[1:3] for r in audit}
by=defaultdict(dict)
for r in counts:
    by[r['code']][r['interval']]=int(r['N_observations']) if r['code']!='ALL' else 0
iv=['0-5 years','5-10 years','0-10 years']
assert len(labels)==125 and set(labels)==set(prev)==set(temporal)==set(snapshot)==set(matched)==set(audit)==set(by)-{'ALL'}
panel={r['coding']:r for r in manifest if r['separate_indicator']=='TRUE'}
assert len(panel)==375 and min(int(r['n_users']) for r in panel.values())==20
selected=defaultdict(set)
for r in member:
    selected[r['ICD10']].add(r['drug_class'])
assert {(r['ICD10'],r['drug_class']) for r in classes if r['passes']=='TRUE'}=={(k,v) for k,vs in selected.items() for v in vs}
assert all(int(prev[k]['N'])==31082 and sum(by[k][v] for v in iv[:2])==by[k][iv[2]]==temporal[k]==snapshot[k]==int(prev[k]['n_incident']) and matched[k]<=by[k][iv[2]] for k in labels)
sheets={}
def add(name, headers, rows, widths, formats={}):
    assert len(headers)==len(widths) and all(len(r)==len(headers) for r in rows)
    sheets[name]={'headers':headers,'rows':rows,'widths':widths,'formats':formats}
def num(v):
    return None if v in ('','NA',None) else float(v)
nice=lambda s:s.replace('_',' ')
scope={'Unique participants with any incident disease':'Unique participants','Pooled participant-disease events':'Pooled disease events','Disease-specific':'Disease-specific'}
add('Cohort', ['Cohort or measurement','N','Definition'],[
['Baseline proteomics available',53070,'UK Biobank Pharma Proteomics Project'],
['Baseline date, complete covariates and White British classification',43619,'UK Biobank Data-Field 22006'],
['After relatedness exclusion',42590,'One participant removed from pairs with estimated kinship >0.0442'],
['After protein missingness exclusion',33140,'At most 10% missing raw protein measurements'],
['With imputed genotype data',33102,'Eligible genotype records'],
['Primary analysis cohort',31082,'After excluding recorded deaths within 10 years of protein measurement'],
['Matched Nightingale cohort',14833,'Subset used for the cross-modality analysis'],
['Target diseases',125,'Three-character ICD-10 codes'],
['Measured proteins',2923,'Baseline Olink plasma proteins'],
['Common SNPs',1189522,'HapMap3 SNPs'],
['Metabolites',168,'Baseline Nightingale NMR measurements'],
['Baseline medication indicators',385,'375 product indicators and 10 pooled or derived indicators'],
['Diseases with selected targeted classes',len(selected),'At least one pooled class passed the disease-specific screen'],
]+[[scope[r['scope']]+' · '+r['interval'],int(r['N_observations']),'Any of the 125 diseases' if r['scope'].startswith('Unique') else 'One observation per incident participant–disease pair'] for r in counts if r['code']=='ALL'],[67,16,83],{1:'#,##0'})
rows=[]
for k in sorted(labels):
    p=int(prev[k]['n_prevalent']); e,l,i=(by[k][v] for v in iv)
    assert p+i<=31082
    rows.append([k,labels[k],31082,p,p/31082,31082-p,e,l,i,i/(31082-p),31082-p-i,matched[k],len(selected.get(k,[])), '; '.join(map(nice,sorted(selected.get(k,[])))) or 'None'])
add('125 Diseases',['ICD-10','Disease','Primary cohort N','Baseline cases','Baseline prevalence','Disease-free at baseline','Incident 0–5 y','Incident 5–10 y','Incident 0–10 y','10-y incidence among baseline disease-free','Disease-free through 10 y','Incident 0–10 y in Nightingale cohort','Selected classes N','Selected targeted medication classes'],rows,[12,60,17,16,17,21,15,15,15,27,19,25,15,68],{4:'0.00%',9:'0.00%'})
add('Targeted Medication',['ICD-10','Disease','Clinical treatment candidates','Matched UK Biobank indicators from product audit','Pooled classes tested','Selected targeted classes'],[
[k,labels[k],*audit[k],sum(r['status']=='tested' for r in classes if r['ICD10']==k),'; '.join(map(nice,sorted(selected.get(k,[])))) or 'None'] for k in sorted(labels)],[12,44,70,80,18,60])
add('Medication Class Tests',['ICD-10','Pooled medication class','Cohort N','Baseline users','Exposed incident cases','Expected exposed incident cases','Test status','Score test P','BY q','Selected'],[
[r['ICD10'],nice(r['drug_class']),int(r['N']),int(r['users']),int(r['exposed_cases']),num(r['expected_exposed_cases']),nice(r['status']),num(r['p']),num(r['q_BY']),'Yes' if r['passes']=='TRUE' else 'No'] for r in sorted(classes,key=lambda r:(r['ICD10'],r['drug_class']))],[12,37,15,16,18,22,22,15,15,12],{5:'0.00',7:'0.00E+00',8:'0.00E+00'})
derived={'any_rare_medication':'Any self-reported product with fewer than 20 users','primary_ACEi':'ACE inhibitors','primary_ARB':'Angiotensin receptor blockers','primary_CCB':'Calcium channel blockers','primary_diuretic':'Diuretics','primary_beta_blocker':'Beta blockers','primary_other_antihypertensive':'Other antihypertensives','metformin':'Metformin','direct_renin_inhibitor':'Direct renin inhibitors','RAAS':'ACE inhibitor or ARB'}
indicator=lambda x:panel.get(x.removeprefix('med_'),{}).get('meaning') or derived.get(x,x)
assert all(r['panel_indicator'] in derived or r['panel_indicator'].removeprefix('med_') in panel for r in member)
add('Selected Class Members',['ICD-10','Selected class','Indicator','Product or pooled indicator','Mapping review'],[
[r['ICD10'],nice(r['drug_class']),r['panel_indicator'],indicator(r['panel_indicator']),nice(r['mapping_status'])] for r in sorted(member,key=lambda r:(r['ICD10'],r['drug_class'],r['panel_indicator']))],[12,36,35,54,26])
add('Medication Panel',['Indicator','UKB Coding 4','Product or pooled indicator','Baseline users','Source'],[
['med_'+k,k,r['meaning'],int(r['n_users']),'Baseline assessment self-report'] for k,r in sorted(panel.items())]+[[k,None,v,None,'Pooled baseline self-report' if k=='any_rare_medication' else 'Baseline self-report or GP prescription in prior 180 days'] for k,v in derived.items()],[36,16,57,18,70])
lab={'AGE':'Baseline age (years)','BMI':'BMI (kg/m²)','SEX':'Sex','SMOKING_STATUS':'Smoking status','ALCOHOL_DRINKER_STATUS':'Alcohol-drinking status','AGE_AT_DIAGNOSIS':'Age at first recorded diagnosis (years)', **{f'BLOOD_PC{i}':f'Blood-cell PC{i}' for i in range(1,6)}}
def level(v,l):
    return ({'0':'Female','1':'Male'} if v=='SEX' else {'-3':'Prefer not to answer','0':'Never','1':'Previous','2':'Current'}).get(l,l)
q=read(c/'quantitative_summary.tsv')
cat=read(c/'categorical_summary.tsv')
age=read(c/'diagnosis_age_summary.tsv')
def sk(r):
    return (r['code']!='ALL',r['code'],scope[r['scope']],iv.index(r['interval']),r['covariate'],r.get('level',''))
assert all(int(r['N'])==by[r['code']][r['interval']] for r in q+cat+age if r['code']!='ALL')
summary=[]
for s in scope:
    if s=='Disease-specific':continue
    for r in sorted(q+age,key=sk):
        if r['scope']==s:summary.append([scope[s],r['interval'],lab[r['covariate']],int(r['N']),num(r['mean']),num(r['SD']),None,None])
    for r in sorted(cat,key=sk):
        if r['scope']==s:summary.append([scope[s],r['interval'],lab[r['covariate']]+' · '+level(r['covariate'],r['level']),int(r['N']),num(r['indicator_mean']),num(r['indicator_SD']),int(r['count']),num(r['percent'])/100])
add('Covariates by Interval',['Counting unit','Diagnosis interval','Measure','Observations','Mean','SD','Category count','Category proportion'],summary,[28,19,50,16,15,15,17,21],{4:'0.000',5:'0.000',7:'0.0%'})
add('Continuous by Disease',['ICD-10','Disease','Diagnosis interval','Measure','Cases with measurement','Mean','SD'],[
[r['code'],labels[r['code']],r['interval'],lab[r['covariate']],int(r['N']),num(r['mean']),num(r['SD'])] for r in sorted(q+age,key=sk) if r['code']!='ALL'],[12,55,18,48,23,15,15],{5:'0.000',6:'0.000'})
add('Categorical by Disease',['ICD-10','Disease','Diagnosis interval','Baseline covariate','Category','Cases','Category count','Proportion','Indicator SD'],[
[r['code'],labels[r['code']],r['interval'],lab[r['covariate']],level(r['covariate'],r['level']),int(r['N']),int(r['count']),num(r['indicator_mean']),num(r['indicator_SD'])] for r in sorted(cat,key=sk) if r['code']!='ALL'],[12,55,18,26,24,13,17,15,15],{7:'0.0%',8:'0.000'})
g=read(m/'nonmedication_global_screen.tsv')
add('Shared Covariate Screen',['Candidate term','Eligible diseases','Minimum disease P','Disease at minimum P','Global P','BY q','Retained'],[
[r['term'],int(r['diseases']),num(r['min_p']),r['leading_disease'],num(r['global_p']),num(r['q']),'Yes' if num(r['q'])<.05 else 'No'] for r in g],[33,19,22,22,18,18,14],{2:'0.00E+00',4:'0.00E+00',5:'0.00E+00'})
g=read(m/'nonmedication_disease_tests.tsv')
add('Disease Covariate Tests',['ICD-10','Disease','Candidate term','Screening N','Incident cases in screen','Nominal P'],[
[r['code'],labels[r['code']],r['term'],int(r['N']),int(r['incident']),num(r['p'])] for r in sorted(g,key=lambda r:(r['code'],r['term']))],[12,55,30,17,23,20],{5:'0.00E+00'})
add('Definitions',['Item','Definition'],[
['Supplementary Table 1','Study cohort, 125 incident diseases, baseline covariates and medication indicators.'],
['Baseline cases','First occurrence on or before 183 days after the baseline proteomic measurement. Baseline prevalence divides this count by 31,082.'],
['Incident cases','The 0–5-year window starts after the 183-day washout. Early and late counts sum to the 0–10-year count within each disease.'],
['10-year incidence','Incident 0–10-year cases divided by the number free of that disease at baseline.'],
['Sources for case counts','Baseline prevalence counts come from the full-cohort common-SNP analysis table. Incident counts come from cumulative C0, C5 and C10 outcomes. Full-interval counts agree across the common-SNP, expanded PDV and expanded temporal outputs.'],
['Counting units','Unique participants are counted once per window across all diseases. Pooled disease events count a participant once per incident disease. A person can appear in both windows for different diseases.'],
['Measurements and SD','Covariates were measured at the original proteomics baseline. Age at diagnosis is the exception. SD is the sample SD. The mean of a category indicator is its proportion.'],
['Age squared','Centered age squared is included in the primary design. Its distribution by diagnosis interval requires the original age data and is unavailable in these summaries.'],
['Targeted-medication exposure by window','The class test sheet gives full-cohort use and 0–10-year exposed incident counts. Class exposure distributions by separate incident window are unavailable in these summaries.'],
['Targeted medication','The audited clinical candidates and product mappings precede the pooled class tests. A product mapping can be conditional on indication or formulation. Selected class members reflect the final model design.'],
['Class definition and eligibility','A class indicator equals one if any member indicator is positive. Testing required at least 20 users, at least five exposed and five unexposed cases, at least five expected exposed cases and positive score information.'],
['Medication class significance','Two-sided covariate-adjusted logistic score tests. Benjamini–Yekutieli correction across eligible class–disease tests. Classes with q < 0.05 entered the target disease design.'],
['Medication panel','Named products are UK Biobank Data-Field 20003 indicators with at least 20 users. Blank user counts for pooled or derived indicators indicate unavailable aggregate counts.'],
['Shared covariate screening','For each term, the minimum disease-specific P was adjusted for the number of eligible disease tests, then Benjamini–Yekutieli corrected across terms. Disease-level P values are nominal. The intercept is included by design.'],
], [38,110])
(c/'worksheets.json').write_text(json.dumps(sheets,ensure_ascii=False,allow_nan=False))
print('Verified',len(labels),'diseases,',len(selected),'with targeted covariates,',len(panel)+len(derived),'panel indicators,',sum(by[k][iv[2]] for k in labels),'incident events')
print({k:len(v['rows']) for k,v in sheets.items()})
