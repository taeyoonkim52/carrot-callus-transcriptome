"""Offline reproduction of additive validation; never refits or overwrites primary outputs."""
from pathlib import Path
import argparse,csv,hashlib,json,shutil,subprocess,sys,os
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);args=p.parse_args();base=Path(__file__).resolve().parents[1];dest=args.out.resolve();assert not dest.exists(),'Choose an unused destination';dest.mkdir(parents=True);source=dest/'source';out=source/'outputs/M1_M4_TARGETED_VALIDATION';(out/'scripts').mkdir(parents=True)
H=lambda b:hashlib.sha256(b).hexdigest();inputs=list(csv.DictReader((base/'provenance/SOURCE_INPUTS.tsv').open(),delimiter='\t'));verified=[]
for row in inputs:
 data=(base/'input_assets'/row['asset_sha256'][:16]).read_bytes();assert H(data)==row['asset_sha256'] and len(data)==int(row['bytes']);f=source/row['source_relative_path'];assert f.resolve().is_relative_to(source.resolve());f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(data);verified.append({'path':str(f),'sha256':row['asset_sha256']})
with (out/'INPUT_SHA256.tsv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','sha256'],delimiter='\t');w.writeheader();w.writerows(verified)
(out/'INPUTS_VERIFIED.json').write_text(json.dumps({'verified_inputs':len(inputs),'source':'Bundled unchanged scientific files; see relative provenance/SOURCE_INPUTS.tsv'}))
env=os.environ.copy();env['PYTHONNOUSERSITE']='1';env.pop('PYTHONPATH',None)
for name in ['compute_validation.py','independent_numeric_check.py']:
 shutil.copy2(base/'scripts'/name,out/'scripts'/name);subprocess.run([sys.executable,'-X','utf8',str(out/'scripts'/name)],env=env,check=True)
checks=[]
for row in csv.DictReader((base/'results/TABLE_INDEX.tsv').open(),delimiter='\t'):
 old=pd.read_csv(base/'results'/row['file'],sep='\t');new=pd.read_csv(out/row['file'],sep='\t');pd.testing.assert_frame_equal(old,new,check_exact=False,rtol=5e-13,atol=5e-13);actual=H((out/row['file']).read_bytes());checks.append({'table_id':row['table_id'],'file':row['file'],'numerical_match':True,'byte_identical':actual==row['sha256'],'actual_sha256':actual,'expected_sha256':row['sha256']})
audit=json.loads((out/'INDEPENDENT_NUMERICAL_VALIDATION.json').read_text());result={'status':'PASS','input_files':len(inputs),'tables':checks,'independent_checks':audit['checks'],'primary_fits':0,'tolerance':{'rtol':5e-13,'atol':5e-13},'versions':{'python':sys.version.split()[0],'numpy':np.__version__,'pandas':pd.__version__}};(dest/'REPRODUCTION_RESULT.json').write_text(json.dumps(result,indent=2));print('REPRODUCTION PASS',len(checks),'tables; byte-identical',sum(r['byte_identical'] for r in checks))
