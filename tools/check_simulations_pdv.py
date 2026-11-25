#!/usr/bin/env python3
"""Check section code and declared inputs without reading participant records.

A successful check establishes file availability and syntax, not numerical
reproduction of every fitted model. Run --source on O2 after mounting your
licensed source files. Missing files are listed by contract key only.
"""
import argparse,ast,csv,json,pathlib,subprocess,sys
P=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=pathlib.Path);p.add_argument('--report',type=pathlib.Path);a=p.parse_args()
checks=[]
def check(name,ok,detail=''):
    checks.append(dict(check=name,passed=bool(ok),detail=detail))
required=['tools/run_simulations_pdv.sh','shared/section_paths.R','01_simulations/shared/selection_mapping.R','01_simulations/shared/selection_onestep.R','01_simulations/primary/rp_selection_validation/01_binary_datasets.R','01_simulations/primary/rp_selection_validation/02_selection_correction.R','01_simulations/secondary/liability_normalization_validation/01_fit.R','02_pdv/secondary/baseline_biomarker_adjustment/fit.R','02_pdv/secondary/survivor_restriction/fit_jackknife.R','02_pdv/secondary/laboratory_context/matched_config.R','02_pdv/secondary/ppc_biology/10_build_uniprot_annotation.R']
for f in required:check('code '+f,(P/f).is_file())
for sub in ['01_simulations','02_pdv','tools']:
    for f in (P/sub).rglob('*.py'):
        try:ast.parse(f.read_text());check('Python syntax '+str(f.relative_to(P)),True)
        except SyntaxError as e:check('Python syntax '+str(f.relative_to(P)),False,str(e))
s=subprocess.run(['bash','-n',str(P/'tools/run_simulations_pdv.sh')],capture_output=True,text=True)
check('Section runner shell syntax',s.returncode==0,s.stderr.strip())
if a.source:
    source=a.source.resolve()
    with (P/'docs/SOURCE_DATA_SIMULATIONS_PDV.tsv').open() as h:
        for x in csv.DictReader(h,delimiter='\t'):
            f=source/x['relative_path'];exists=f.is_file()
            # An escaping symlink would restore an undeclared external dependency.
            inside=exists and (f.resolve()==source or source in f.resolve().parents)
            check('SourceData '+x['key'],inside,'missing or outside SourceData' if not inside else '')
else:check('SourceData availability',True,'Not requested; run --source on O2.')
if a.report:a.report.parent.mkdir(parents=True,exist_ok=True);a.report.write_text(json.dumps(checks,indent=2))
bad=[c for c in checks if not c['passed']]
print(f"{len(checks)-len(bad)} PASS; {len(bad)} FAIL")
for c in bad:print(c['check']+': '+c['detail'])
sys.exit(bool(bad))
