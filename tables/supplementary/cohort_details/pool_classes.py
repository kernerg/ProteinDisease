#!/usr/bin/env python3
# Group audited treatment products using the supplied clinical/formulation review.
import csv, re, collections
from pathlib import Path
import os, shutil
root = Path(os.environ['PD_RUN_ROOT']) / 'tables/supplementary/cohort_details/medication_review'
root.mkdir(parents=True, exist_ok=True)
reference = Path(os.environ['PD_SOURCE_ROOT']) / 'reference/medication_review'
shutil.copy2(reference/'panel_indication_review.tsv', root/'panel_indication_review.tsv')
def read(path):
    with path.open() as f: return list(csv.DictReader(f, delimiter='\t'))
rules = [line.rstrip().split('|',1) for line in (reference/'classes.txt').open()]
groups = collections.defaultdict(list)
for row in read(root/'panel_indication_review.tsv'):
    c, p = row['ICD10'], row['product'].lower()
    if row['decision']=='exclude' or (c=='B37' and 'terbinafine' in p): continue
    matches = [k for k,v in rules if re.search(v,p)]
    if c in {'J01','J30','J34'} and re.search('nasal|nose',p) and 'ICS' in matches: matches=['nasal_steroid']
    if c=='H40' and 'beta_blocker' in matches: matches=['ophthalmic_beta_blocker']
    if 'ICS_LABA' in matches: matches=['ICS_LABA']
    if 'antiarrhythmic' in matches and c=='I48': matches=['antiarrhythmic']
    if c=='N18': matches=['RAAS'] if set(matches)&{'ACE_inhibitor','ARB'} else matches
    if c in {'J02','K57','L02','L03','L08'} and p in {'amoxicillin','doxycycline'}: continue
    if c in {'K59','K64'}: matches=[k for k in matches if k!='intestinal_antispasmodic']
    if c in {'L29','L30'} and 'topical_corticosteroid' in matches and not re.search('cream|ointment|lotion',p): continue
    if c in {'J01','J30','J34'} and 'ICS' in matches and not re.search('nasal|nose',p): continue
    if c=='H40' and matches==['ophthalmic_beta_blocker'] and not re.search('eye|ophth',p): continue
    if not matches: matches=['review_unclassified']
    for k in matches: groups[c,k].append((row['panel_indicator'],row['decision']))
audited={('E11','metformin'):'metformin',('N18','RAAS'):'RAAS',('I10','ACE_inhibitor'):'primary_ACEi',('I10','ARB'):'primary_ARB',('I10','dihydropyridine_CCB'):'primary_CCB',('I10','beta_blocker'):'primary_beta_blocker'}
with (root/'pooled_class_members.tsv').open('w') as f:
    w=csv.writer(f,delimiter='\t');w.writerow(['ICD10','drug_class','panel_indicator','mapping_status'])
    for (c,k),v in sorted(groups.items()):
        for x,s in v:w.writerow([c,k,x,s])
        if (c,k) in audited:w.writerow([c,k,audited[c,k],'audited'])
print(len(groups))
