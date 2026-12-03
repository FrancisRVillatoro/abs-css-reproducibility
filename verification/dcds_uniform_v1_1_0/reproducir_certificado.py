#!/usr/bin/env python3
"""Fresh reconstruction of the deposited CSS spectral certificate only.

Run from the extracted delivery package. Existing output directories are never
removed or overwritten. The independent audit does not import the producer.
"""
from pathlib import Path
import argparse,ctypes,hashlib,json,os,platform,shutil,subprocess,sys,time

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=3)
    parser.add_argument('--output',type=Path,default=Path('ejecucion_nueva'))
    args=parser.parse_args()
    if args.workers<1:parser.error('--workers must be positive')
    if platform.system()!='Linux' or platform.machine() not in ('x86_64','AMD64') or ctypes.sizeof(ctypes.c_long)!=8:
        raise SystemExit('Requires Linux x86-64 LP64 and a compiler respecting directed binary64 rounding.')
    bundle=Path(__file__).resolve().parent
    output=args.output.resolve()
    if output.exists():raise SystemExit(f'Output already exists; select a new --output: {output}')
    source=bundle/'source_certificate'
    if not source.is_dir():raise SystemExit('Missing source_certificate beside this script.')
    shutil.copytree(source,output)
    code=output/'repro/code';logs=output/'audit_logs';logs.mkdir()
    env=dict(os.environ)
    env.pop('ABSCSS_INTERVAL_LIBRARY',None)
    env.pop('PYTHONOPTIMIZE',None)
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):env[k]='1'
    commands=[
        (['gcc','-std=c11','-O3','-fPIC','-shared','-frounding-math','-ffp-contract=off','-fno-fast-math','interval_core.c','-lm','-o','interval_core.so'],code,'compile.log'),
        ([sys.executable,'-u','run_spectral_full.py','--workers',str(args.workers)],code,'spectral.log'),
        ([sys.executable,'check_symbolic_and_points.py'],code,'points.log'),
        ([sys.executable,str(bundle/'independent_audits/independent_coverage_audit.py'),str(output/'repro/results/spectral'),'--out',str(output/'independent_coverage.json')],bundle,'coverage.log'),
    ]
    start=time.time()
    for command,cwd,name in commands:
        print('Running',name,flush=True)
        with (logs/name).open('w') as stream:
            result=subprocess.run(command,cwd=cwd,env=env,stdout=stream,stderr=subprocess.STDOUT)
        if result.returncode:raise SystemExit(f'Failed ({result.returncode}); see {logs/name}')
    evidence=output/'repro/results/spectral';reference=bundle/'evidence_regenerated'
    paths=sorted(p.relative_to(evidence) for p in evidence.rglob('*') if p.is_file() and
                 (p.relative_to(evidence).parts[0] in ('direct','high') or p.name in ('low.csv','direct_all.csv')))
    identical=[str(p) for p in paths if (reference/p).is_file() and (reference/p).read_bytes()==(evidence/p).read_bytes()]
    report={'all_numerical_checks_passed':True,'core_files':len(paths),'core_files_byte_identical_to_delivered_evidence':len(identical),
            'coverage':json.loads((output/'independent_coverage.json').read_text())['all_pass'],
            'elapsed_seconds':time.time()-start,'python':sys.version,'platform':platform.platform(),
            'clean_output_created':True,'original_numeric_bounds_used_as_input':False}
    (output/'phase2_reproduction_summary.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
