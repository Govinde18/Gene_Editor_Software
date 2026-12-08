"""Send local reference data to the frozen worker; retain only diagnostic counts."""
import sys,json,subprocess,tempfile,os,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from Bio import SeqIO
from core.feature_sources import available_library
from core.sequence import Sequence
exe=Path(sys.argv[1]).resolve();library,reference=available_library();assert reference is not None and len(library.templates)==1530
record=SeqIO.read('third_party/common_features/U55762.1.gb','genbank');source=Sequence(seq=str(record.seq),topology='circular')
with tempfile.TemporaryDirectory(prefix='gge-local-reference-check-') as folder:
    input_path=Path(folder)/'input.json';output_path=Path(folder)/'output.json'
    input_path.write_text(json.dumps(dict(kind='features',args=dict(sequence=source.to_dict(),templates=library.templates,protein=True))),encoding='utf-8')
    env=dict(os.environ,PYTHONNOUSERSITE='1',PYTHONPATH='',PYTHONHOME='');env['PATH']=os.environ.get('SystemRoot','C:/Windows')+'/System32'
    start=time.perf_counter();process=subprocess.run([str(exe),'--analysis-worker',str(input_path),str(output_path)],cwd=folder,env=env,timeout=60,capture_output=True)
    result=json.loads(output_path.read_text(encoding='utf-8'));assert process.returncode==0 and 'result' in result,result
    features=result['result']['features'];expected={'CMV promoter':(364,568),'Kozak sequence':(672,682),'NeoR/KanR':(2628,3423)}
    for name,(a,b) in expected.items():assert any(f['name']==name and f['start']==a and f['end']==b for f in features),name
    report=dict(passed=True,exit_code=process.returncode,templates=1530,source_entries=reference['source_features'],reference_sha256=reference['sha256'],hits=len(features),expected_regions=expected,seconds=time.perf_counter()-start,outside_application_folder=True,private_temporary_reference_removed_on_exit=True)
Path('validation/preview-78-packaged-available-reference.json').write_text(json.dumps(report,indent=2),encoding='utf-8');print(json.dumps(report))
