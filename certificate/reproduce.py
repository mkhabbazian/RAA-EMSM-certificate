"""Run every mathematical and numerical check for the revised draft."""

from datetime import datetime, timezone
from pathlib import Path
import hashlib
import json
import platform
import subprocess
import sys
import time

import mpmath


ROOT = Path(__file__).resolve().parent
CHECKS = ['verify_entropy.py', 'verify_medium_weights.py',
          'verify_closed_return.py', 'verify_r2_noise.py', 'finite_bounds.py']


def main():
    start = time.monotonic()
    environment = {'python':platform.python_version(), 'mpmath':mpmath.__version__,
                   'platform':platform.platform(),
                   'started_utc':datetime.now(timezone.utc).isoformat(),
                   'script_sha256':{name:hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
                                    for name in CHECKS+['entropy_leaves.json']}}
    (ROOT/'VERIFICATION_ENVIRONMENT.json').write_text(json.dumps(environment,indent=2)+'\n')
    summary = {'status':'running','checks':[]}
    log = []
    for name in CHECKS:
        print('Checking '+name,flush=True)
        result = subprocess.run([sys.executable,str(ROOT/name)],cwd=ROOT,
                                capture_output=True,text=True)
        entry = {'script':name,'returncode':result.returncode,
                 'stdout':result.stdout,'stderr':result.stderr}
        summary['checks'].append(entry)
        log.extend(['=== '+name+' ===\n',result.stdout,result.stderr])
        print(result.stdout,end='',flush=True)
        if result.stderr:
            print(result.stderr,end='',file=sys.stderr,flush=True)
        if result.returncode:
            summary['status']='failed'
            (ROOT/'verification_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
            (ROOT/'reproduction.log').write_text(''.join(log))
            raise SystemExit(result.returncode)
        if name == 'verify_entropy.py':
            (ROOT/'entropy_verification_result.json').write_text(result.stdout)
    results = json.loads((ROOT/'results.json').read_text())
    assert len(results['results']) == 27
    summary['status']='passed'
    summary['parameter_choices']=27
    summary['elapsed_seconds']=time.monotonic()-start
    (ROOT/'verification_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    (ROOT/'reproduction.log').write_text(''.join(log))
    print('All checks passed; all 27 upper bounds satisfy 2^(-21).',flush=True)


if __name__ == '__main__':
    main()
