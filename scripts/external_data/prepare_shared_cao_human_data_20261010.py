"""Recover byte-identical public human-target files; no fitting or outcome selection."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile
import urllib.request

BASE='https://files.ipd.uw.edu/pub/robust_de_novo_design_minibinders_2021/supplemental_files/'
ARCHIVES={
 'experimental_data_and_analysis.tar.gz':'51f24e4525a3817ec2dfea1657f348a74bffd6366811147dff9c68c5055bb893',
 'scripts_and_main_pdbs.tar.gz':'207e31caabf1e78f9ef4bb74d2fce33fcaa661dfe8ad5e1699454b4c09fb56ab',
}
TARGETS=('IL7Ra','CD3d','TGFb')
COUNTS={'IL7Ra':9035,'CD3d':7851,'TGFb':6060}
EXACT={
 'supplemental_files/ngs_analysis/affinities/README',
 'supplemental_files/ngs_analysis/ssm_validation/README',
 'supplemental_files/ngs_analysis_scripts/ssm_stuff/README',
 'supplemental_files/ngs_analysis_scripts/ssm_stuff/fast_cart.wts',
 'supplemental_files/ngs_analysis_scripts/ssm_stuff/fast_cart_fastrelax.xml',
 'supplemental_files/ngs_analysis_scripts/ssm_stuff/ssm_relax_then_score.xml',
}
for t in TARGETS:
 EXACT.add(f'supplemental_files/ngs_analysis/affinities/{t}_ssm.sc')
 EXACT.add(f'supplemental_files/ngs_analysis/ssm_validation/validation_output/{t}_ssm.sc_correlation.sc')

def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

p=argparse.ArgumentParser()
p.add_argument('--cache',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
args=p.parse_args(); args.cache.mkdir(parents=True,exist_ok=True);args.output.mkdir(parents=True,exist_ok=True)
manifest={'source_DOI':'10.1038/s41586-022-04654-9','targets':TARGETS,'selection':'exact member names and human-target model directories only; no outcome-based selection','archives':{},'files':[],'candidate_model_trained':False,'protected_data_opened':False}
for name,expected in ARCHIVES.items():
 archive=args.cache/name
 if not archive.exists():
  temporary=archive.with_suffix(archive.suffix+'.partial')
  with urllib.request.urlopen(BASE+name,timeout=45) as r,temporary.open('wb') as f:
   while True:
    b=r.read(1024*1024)
    if not b:break
    f.write(b)
  if digest(temporary)!=expected:raise ValueError('Archive SHA256 mismatch: '+name)
  temporary.replace(archive)
 if digest(archive)!=expected:raise ValueError('Cached archive SHA256 mismatch: '+name)
 manifest['archives'][name]={'url':BASE+name,'sha256':expected,'bytes':archive.stat().st_size}
 with tarfile.open(archive,'r:gz') as tf:
  for member in tf:
   if not member.isfile():continue
   model=any(member.name.startswith(f'supplemental_files/design_models_ssm_natives/{t}_ssm/') and member.name.endswith('.pdb') for t in TARGETS)
   if member.name not in EXACT and not model:continue
   relative=Path(member.name)
   if relative.is_absolute() or '..' in relative.parts:raise ValueError('Unsafe member path')
   dest=args.output/relative; dest.parent.mkdir(parents=True,exist_ok=True)
   data=tf.extractfile(member).read(); dest.write_bytes(data)
   record={'member':member.name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'kind':'human_native_parent_model' if model else 'table_or_scoring_document'}
   if member.name.endswith('_ssm.sc_correlation.sc'):
    lines=data.decode().splitlines();header=lines[0].split();target=next(t for t in TARGETS if member.name.endswith('/'+t+'_ssm.sc_correlation.sc'))
    rows=[line.split() for line in lines[1:] if line.strip()]
    if any(len(row)!=len(header) for row in rows):raise ValueError('Malformed table')
    if len(rows)!=COUNTS[target]:raise ValueError('Unexpected source row count')
    record.update({'target':target,'rows':len(rows),'columns':header,'parent_count':len({row[header.index('ssm_parent')] for row in rows}),'position_count':len({row[header.index('ssm_seqpos')] for row in rows})})
   manifest['files'].append(record)
missing=EXACT-{record['member'] for record in manifest['files']}
if missing:raise ValueError('Missing expected members: '+str(sorted(missing)))
manifest['raw_correlation_rows']=sum(record.get('rows',0) for record in manifest['files'])
manifest['native_parent_model_files']=sum(record['kind']=='human_native_parent_model' for record in manifest['files'])
manifest['limits']=['Raw rows are not eligible frozen-gate pairs or binding successes.','Released mutant tables do not contain documented U/CMS fields.','The recovered fast_cart.wts resolves the XML path asset, but no Rosetta runtime/version is supplied.','No sequence generation, physical scoring or fitting is performed.']
(args.output/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps({k:manifest[k] for k in ['raw_correlation_rows','native_parent_model_files','candidate_model_trained','protected_data_opened']}))
