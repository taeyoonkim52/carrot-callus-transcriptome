"""Restore exact external input bytes; no analysis, credential or publication operation."""
from pathlib import Path
import argparse,csv,hashlib,json,zipfile,urllib.request,tempfile,os
p=argparse.ArgumentParser();group=p.add_mutually_exclusive_group(required=True);group.add_argument('--archive',type=Path);group.add_argument('--url');args=p.parse_args()
base=Path(__file__).resolve().parents[1];spec=json.loads((base/'DATA_DISTRIBUTION.json').read_text());rows=list(csv.DictReader((base/'provenance/SOURCE_INPUTS.tsv').open(),delimiter='\t'));H=lambda b:hashlib.sha256(b).hexdigest()
assert len(rows)==spec['input_files']==29
with tempfile.TemporaryDirectory(prefix='carrot-input-download-') as cache:
 archive=args.archive
 if args.url:
  assert args.url.startswith('https://'),'Only explicit HTTPS resource URLs are accepted; no guessed DOI'
  archive=Path(cache)/spec['archive']
  with urllib.request.urlopen(args.url,timeout=60) as response,archive.open('xb') as out:
   total=0
   while True:
    block=response.read(1024*1024)
    if not block:break
    total+=len(block);assert total<=spec['archive_bytes'],'Archive exceeds pinned size';out.write(block)
 assert archive.is_file() and archive.stat().st_size==spec['archive_bytes']
 assert H(archive.read_bytes())==spec['archive_sha256'],'Archive SHA256 mismatch; refuse restoration'
 expected={'input_assets/'+r['asset_sha256'][:16]:r for r in rows};assert len(expected)==29
 with zipfile.ZipFile(archive) as z:
  names=z.namelist();assert len(names)==32 and len(set(names))==32
  assert set(names)==set(expected)|{'DATA_MANIFEST.tsv','SOURCE_INPUTS.tsv','README_DATA.txt'},'Unexpected archive members'
  assert z.read('SOURCE_INPUTS.tsv')==(base/'provenance/SOURCE_INPUTS.tsv').read_bytes(),'Source provenance mismatch'
  data={}
  for name,row in expected.items():
   assert z.getinfo(name).file_size==int(row['bytes']);b=z.read(name);assert H(b)==row['asset_sha256'];data[name]=b
  assert z.testzip() is None
 # Verify all files BEFORE creating any result, preserve existing matching files; refuse conflicts.
 dest=base/'input_assets'
 for name,b in data.items():
  target=dest/Path(name).name
  if target.exists():assert target.is_file() and H(target.read_bytes())==H(b),'Existing conflicting input; preserve it and stop'
 dest.mkdir(exist_ok=True)
 with tempfile.TemporaryDirectory(prefix='.restore-',dir=dest) as temporary:
  for name,b in data.items():
   target=dest/Path(name).name
   if target.exists():continue
   temp=Path(temporary)/target.name;temp.write_bytes(b)
   if os.name=='nt':os.rename(temp,target) # Windows rename refuses an existing destination
   else:os.link(temp,target) # POSIX atomic no-overwrite creation
 for row in rows:assert H((dest/row['asset_sha256'][:16]).read_bytes())==row['asset_sha256']
print('RESTORE PASS: 29 exact inputs; existing verified files preserved; no analysis performed')
