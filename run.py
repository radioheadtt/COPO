import argparse, concurrent.futures, csv, hashlib, json, pathlib, subprocess
ROOT = pathlib.Path(__file__).resolve().parent

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def sources():
    return {str(p.relative_to(ROOT)): digest(p) for p in sorted(ROOT.rglob('*'))
            if p.is_file() and (p.parts[len(ROOT.parts)] in {'R','scripts','config','data'} or p.name in {'run.py','worker.R','collect.R','install.R','logdet_ablation.R'}) and '__pycache__' not in p.parts}

def read_run(path):
    path = path.resolve()
    config = json.loads((path/'config.json').read_text())
    if config['source_hashes'] != sources():
        raise ValueError('Code changed since preparation; use the original code or prepare a new run.')
    with (path/'tasks.csv').open() as f:
        tasks = list(csv.DictReader(f))
    return path, config, tasks

def seed(study, setting, rep, master, pairing, group, profile):
    key = 'data-group/'+group if group else 'paired-settings' if pairing else setting
    raw = f'copo-logdet-equal-priors-v1/{profile}/{master}/{study}/{key}/{rep}'.encode()
    return int(hashlib.sha256(raw).hexdigest()[:16],16)%2147483646+1

def prepare(a):
    target = a.run_dir.resolve()
    if target.exists(): raise ValueError('Choose a fresh run directory.')
    catalog = json.loads((ROOT/'config/studies.json').read_text())['studies']
    wanted = set(a.studies.split(',')) if a.studies else {s['id'] for s in catalog if s['scope']=='reported'}
    if wanted - {s['id'] for s in catalog}: raise ValueError('Unknown study: '+str(wanted))
    studies = [s for s in catalog if s['id'] in wanted and s.get('execution')!='analytic']
    tasks=[]
    for study in studies:
        settings=study['settings'][:1] if a.profile=='smoke' else study['settings']
        repetitions=1 if a.profile=='smoke' else study['replicates']
        size=study.get('batch_size',100 if study['family']=='phase' else 1 if study['family']=='single_cell' else 10 if study['family']=='r3' else 20)
        batch = max([int(t['batch_id']) for t in tasks],default=0)
        n=0
        for s in settings:
            for rep in range(1,repetitions+1):
                if n%size==0: batch+=1
                tasks.append(dict(task_id=len(tasks)+1,study_id=study['id'],setting_id=s['setting_id'],replicate=rep,
                    seed=seed(study.get('seed_study',study['id']),s['setting_id'],rep,a.master_seed,study.get('pairing'),s.get('data_seed_group'),a.profile),
                    batch_id=batch,setting_json=json.dumps(s,separators=(',',':'))))
                n+=1
    data={k:str(pathlib.Path(v).expanduser().resolve()) for k,v in [('single_cell',a.cell_data),('ifpca_source',a.ifpca_source),('chime_source',a.chime_source)] if v}
    data['matlab_command']=a.matlab_command
    if getattr(a,'single_cell_md5',None):
        if len(a.single_cell_md5)!=32 or any(c not in '0123456789abcdefABCDEF' for c in a.single_cell_md5):raise ValueError('Invalid single-cell MD5')
        data['single_cell_md5']=a.single_cell_md5.lower()
    if not tasks: raise ValueError('No numerical settings selected.')
    target.mkdir(parents=True);(target/'checkpoints').mkdir();(target/'logs').mkdir()
    with (target/'tasks.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(tasks[0]));w.writeheader();w.writerows(tasks)
    config=dict(profile=a.profile,master_seed=a.master_seed,algorithm_id='copo-logdet-equal-priors-v1',studies=studies,data=data,
                include_logdet_ablation=(a.studies is None and a.profile=='full'),baseline_policy='report-unavailable' if a.allow_missing_baselines else 'require',source_hashes=sources(),tasks_count=len(tasks))
    (target/'config.json').write_text(json.dumps(config,indent=2)+'\n')
    print(f'Prepared {len(tasks)} datasets in {max(t["batch_id"] for t in tasks)} batches: {target}')

def execute(task):
    root,run,batch=task
    with (run/'logs'/f'batch-{batch:05d}.log').open('a') as log:
        subprocess.run(['Rscript','--vanilla',str(root/'worker.R'),str(run),str(batch)],check=True,stdout=log,stderr=subprocess.STDOUT)

def main():
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='command',required=True)
    sub.add_parser('list')
    q=sub.add_parser('prepare');q.add_argument('--run-dir',type=pathlib.Path,required=True);q.add_argument('--studies');q.add_argument('--profile',choices=['full','smoke'],default='full');q.add_argument('--master-seed',type=int,default=20261204)
    for name in ['cell-data','ifpca-source','chime-source']:q.add_argument('--'+name)
    q.add_argument('--single-cell-md5');q.add_argument('--matlab-command',default='matlab');q.add_argument('--allow-missing-baselines',action='store_true')
    for command in ['run','collect']:
        q=sub.add_parser(command);q.add_argument('--run-dir',type=pathlib.Path,required=True)
        if command=='run':q.add_argument('--workers',type=int,default=1)
    a=p.parse_args()
    if a.command=='list':
        for s in json.loads((ROOT/'config/studies.json').read_text())['studies']:print(s['id'],len(s['settings']),s.get('replicates'),s['scope'])
    elif a.command=='prepare':prepare(a)
    elif a.command=='collect':
        run,config,tasks=read_run(a.run_dir)
        subprocess.run(['Rscript','--vanilla',str(ROOT/'collect.R'),str(run)],check=True)
    else:
        run,config,tasks=read_run(a.run_dir);batches=sorted({int(t['batch_id']) for t in tasks})
        if a.workers<1:raise ValueError('workers must be positive')
        with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as pool:list(pool.map(execute,[(ROOT,run,b) for b in batches]))
        if config.get('include_logdet_ablation'):
            subprocess.run(['Rscript','--vanilla',str(ROOT/'logdet_ablation.R'),str(run/'logdet-ablation')],check=True)
        subprocess.run(['Rscript','--vanilla',str(ROOT/'collect.R'),str(run)],check=True)

if __name__=='__main__':main()
