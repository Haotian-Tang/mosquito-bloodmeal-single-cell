"""Reproduce the course project from included counts or public raw matrices.

The default final mode reuses the frozen baseline outputs. Use --mode analysis
to rerun all downstream stages, or --download to recover public raw counts first.
"""
from pathlib import Path
import argparse
import json
import os
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--mode', choices=['final', 'analysis', 'recover', 'validate'], default='final')
parser.add_argument('--download', action='store_true', help='Fetch hash-verified public raw matrices; implies recover mode')
parser.add_argument('--validate-only', action='store_true', help='Alias for --mode validate')
parser.add_argument('--list', action='store_true', help='Print the planned stages without running them')
parser.add_argument('--skip-validation', action='store_true', help='Do not run integrity checks after recomputation')
args = parser.parse_args()
if args.validate_only:
    args.mode = 'validate'
elif args.download:
    args.mode = 'recover'

for key, value in {'MPLCONFIGDIR':str(ROOT/'.cache/matplotlib'),
                   'NUMBA_CACHE_DIR':str(ROOT/'.cache/numba')}.items():
    os.environ.setdefault(key, value)
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ.setdefault(key, '4')

baseline = ['00_extract_supplements.py', '02_explore.py', '03_temporal_effects.py',
            '04_programs.py', '07_composition_state.py', '08_scope_sensitivity.py']
final = [p.name for p in sorted((ROOT/'scripts').glob('2[0-6]_*.py'))
         if 'validate' not in p.name.lower()]
validators = ['06_validate.py', '10_validate_extension.py', 'validate_portable.py']
validators += [p.name for p in sorted((ROOT/'scripts').glob('*validate*final*.py'))
               if p.name not in validators]
if (ROOT/'scripts/validate_revision.py').exists():validators.append('validate_revision.py')

if args.mode == 'validate':
    plan = validators
elif args.mode == 'final':
    plan = final
elif args.mode == 'analysis':
    plan = baseline + final + ['05_report.py', 'make_walkthrough.py']
else:
    plan = (['download_data.py'] if args.download else [])
    plan += ['00_extract_supplements.py', '01_prepare.py'] + baseline[1:] + final + ['05_report.py','make_walkthrough.py']
if args.mode != 'validate' and not args.skip_validation:
    plan += validators
if args.mode != 'validate' and (ROOT/'scripts/make_final_walkthrough.py').exists():
    plan += ['make_final_walkthrough.py']
if (ROOT/'scripts/write_project_inventory.py').exists():
    plan += ['write_project_inventory.py']
if not final and args.mode == 'final':
    print('No final analysis stages are present; validating the included baseline outputs.', flush=True)
if args.list:
    print('\n'.join(plan))
    raise SystemExit(0)

logs = ROOT/'results/logs'
logs.mkdir(parents=True, exist_ok=True)
record = {'mode':args.mode, 'python':sys.version, 'stages':[],
          'biological_replication':False, 'population_time_inference':False}
for number, name in enumerate(plan, 1):
    path = ROOT/'scripts'/name
    if not path.exists():
        raise FileNotFoundError(path)
    print(f'[{number}/{len(plan)}] {name}', flush=True)
    start = time.monotonic()
    log = logs/(path.stem+'.log')
    command = [sys.executable, str(path)]
    if name == '06_validate.py' and args.mode == 'recover':
        command.append('--require-raw')
    if name == 'validate_portable.py' and args.mode == 'recover':
        command.append('--allow-reserialized-counts')
    if name == '21_external_comparison.py' and args.download:
        command.append('--download')
    with log.open('w') as stream:
        result = subprocess.run(command, cwd=ROOT, stdout=stream, stderr=subprocess.STDOUT)
    item = {'script':name, 'exit_code':result.returncode,
            'seconds':round(time.monotonic()-start,3), 'log':log.relative_to(ROOT).as_posix()}
    record['stages'].append(item)
    record['status'] = 'RUNNING' if result.returncode == 0 else 'FAILED'
    (logs/'run_manifest.json').write_text(json.dumps(record,indent=2))
    if result.returncode:
        print(log.read_text()[-12000:])
        raise SystemExit(result.returncode)
    print(log.read_text()[-1500:], flush=True)
record['status'] = 'PASS'
(logs/'run_manifest.json').write_text(json.dumps(record,indent=2))
print('Completed. See deliverables/ and README.md for the final outputs.')
