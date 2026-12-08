"""Run every test module in a fresh process to isolate Qt window state."""
import os
from pathlib import Path
import re
import subprocess
import sys
import argparse,json

CASE_ISOLATION={'test_view_preferences.py','test_workspace_expansion.py'}


def cases(root,path,environment):
    script="""import json,unittest
def flatten(suite):
    for item in suite:
        if isinstance(item,unittest.TestSuite):yield from flatten(item)
        else:yield item.id()
suite=unittest.defaultTestLoader.discover('tests',pattern=__import__('sys').argv[1])
print(json.dumps(list(flatten(suite))))
"""
    result=subprocess.run([sys.executable,'-c',script,path.name],cwd=root,env=environment,capture_output=True,text=True,timeout=30,check=True)
    names=json.loads(result.stdout)
    if not names or any('.' not in name or name.startswith('unittest.loader._FailedTest') for name in names):raise RuntimeError('Cannot enumerate '+path.name)
    return names


def main():
    root=Path(__file__).resolve().parent.parent
    environment=dict(os.environ,QT_QPA_PLATFORM="offscreen",GOVINDE_LOCAL_FEATURES="0")
    environment['PYTHONPATH']=str(root/'tests')+os.pathsep+str(root)+os.pathsep+environment.get('PYTHONPATH','')
    parser=argparse.ArgumentParser();parser.add_argument('--start-at',help='Resume from this test module after retaining completed-group logs');args=parser.parse_args()
    paths=sorted((root/'tests').glob('test_*.py'))
    if args.start_at:
        if args.start_at not in {p.name for p in paths}:parser.error('Unknown start module')
        paths=[p for p in paths if p.name>=args.start_at]
    total=0
    for path in paths:
        names=cases(root,path,environment) if path.name in CASE_ISOLATION else [None]
        for name in names:
            print(path.name+('::'+name if name else ''),flush=True)
            command=[sys.executable,'-m','unittest',name,'-q'] if name else [sys.executable,'-m','unittest','discover','-s','tests','-p',path.name,'-q']
            try:
                result=subprocess.run(command,cwd=root,env=environment,capture_output=True,text=True,timeout=120)
            except subprocess.TimeoutExpired:
                print("Test group exceeded 120 seconds",file=sys.stderr);return 1
            print(result.stdout+result.stderr,end="",flush=True)
            if result.returncode:return result.returncode
            count=re.search(r"Ran (\d+) tests? in",result.stderr)
            if count:total+=int(count.group(1))
    print(f"{total} tests passed across isolated groups.")
    return 0


if __name__=="__main__":sys.exit(main())
