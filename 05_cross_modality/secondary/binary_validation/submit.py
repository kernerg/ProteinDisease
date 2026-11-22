from pathlib import Path
import os,subprocess,json,csv
code=Path(__file__).resolve().parent
primary=code.parent
root=Path(os.environ.get('CROSS_MODALITY_FAST_OUTPUT_ROOT',str(Path(os.environ['PD_RUN_ROOT'])/'05_cross_modality/secondary/fast_validation')))/'binary_validation'
(root/'logs').mkdir(parents=True,exist_ok=True)
if (root/'COMPLETE').exists():print('Binary validation complete; review before figure replacement.');raise SystemExit(0)
if (root/'jobs.json').exists():
 old=json.loads((root/'jobs.json').read_text());ids=[str(old[k]) for k in ('prepare','fit','collect') if old.get(k)]
 q=subprocess.run(['squeue','-h','-j',','.join(ids),'-o','%i'],capture_output=True,text=True)
 if q.stdout.strip():print('Binary validation already active:',root/'jobs.json');raise SystemExit(0)

def job(script,args='',dep=None,arr=None,mem='16G',hours='01:00:00',cpus=8):
 cmd='export OPENBLAS_NUM_THREADS='+str(cpus)+' OMP_NUM_THREADS='+str(cpus)+'; Rscript '+str(code/script)+' '+str(code)+' '+args
 v=['sbatch','--parsable','--partition=short','--time='+hours,'--mem='+mem,'--cpus-per-task='+str(cpus),'--job-name=fast_binary','--output='+str(root/'logs'/('%A_%a_'+script+'.log'))]
 if dep:v+=['--dependency=afterok:'+dep]
 if arr:v+=['--array='+arr]
 return subprocess.check_output(v+['--wrap='+cmd],text=True).strip().split(';')[0]
p=None if (root/'PREPARED').exists() else job('prepare.R',mem='40G',hours='04:00:00')
chunks=list(range(1,281))
if (root/'manifest.tsv').exists():
 rows=list(csv.DictReader((root/'manifest.tsv').open(),delimiter='\t'));chunks=sorted({int(x['chunk']) for x in rows if not (root/'replicates'/('%04d.tsv'%int(x['id']))).exists()})
r=job('run.R','${SLURM_ARRAY_TASK_ID}',dep=p,arr=','.join(map(str,chunks)),mem='16G')
c=job('collect.R',dep=r,mem='4G',cpus=1)
f=job('figure.R',dep=c,mem='4G',cpus=1)
(root/'jobs.json').write_text(json.dumps(dict(prepare=p,fit=r,collect=c,figure=f,replicates=1400,array_concurrency_cap=None),indent=2));print(p,r,c)
