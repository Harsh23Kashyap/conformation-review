from pathlib import Path
import hashlib,importlib.util,json,subprocess
R=Path(__file__).resolve().parents[1];source=R/'upstream/conformix_boltz/src/boltz';installed=Path(importlib.util.find_spec('boltz').origin).parent
records=[];excluded=[]
for p in sorted(source.rglob('*.py')):
 rel=p.relative_to(source);b=p.read_bytes();q=installed/rel
 if p.name.startswith('._') and b[:4]==bytes.fromhex('00051607'):
  excluded.append({'file':str(rel),'sha256':hashlib.sha256(b).hexdigest(),'reason':'AppleDouble metadata, not executable Python; omitted by package builder'});continue
 assert q.is_file() and q.read_bytes()==b,str(rel)
 records.append({'file':str(rel),'sha256':hashlib.sha256(b).hexdigest()})
assert not subprocess.check_output(['git','status','--porcelain'],cwd=R/'upstream',text=True).strip()
(R/'qa/installed-source-check.json').write_text(json.dumps({'passed':True,'upstream_commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=R/'upstream',text=True).strip(),'source_python_files':len(records),'all_installed_python_files_match_pinned_source':True,'files':records,'excluded_metadata':excluded},indent=2)+'\n');print(len(records),'installed Python sources equal pinned source')
