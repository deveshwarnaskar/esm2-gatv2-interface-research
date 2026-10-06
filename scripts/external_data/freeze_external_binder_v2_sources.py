import tarfile, pathlib, json, hashlib, collections, re
ROOT=pathlib.Path('/home/dev/esm2-gatv2-interface-research')
AA={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M','SEC':'U','PYL':'O'}
BACK={'N','CA','C','O'}

def sha256_file(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def parse_pdb(text):
    chains=collections.OrderedDict()
    for line in text.splitlines():
        if not line.startswith('ATOM  '): continue
        if line[16] not in (' ','A'): continue
        ch=line[21]
        key=(int(line[22:26]),line[26].strip())
        rn=line[17:20].strip()
        atom=line[12:16].strip()
        r=chains.setdefault(ch,collections.OrderedDict()).setdefault(key,{'name':rn,'atoms':set()})
        if r['name']!=rn: raise ValueError((ch,key,r['name'],rn))
        r['atoms'].add(atom)
    out={}
    for ch,res in chains.items():
        seq=[]; noncanon=[]; complete=0
        for key,r in res.items():
            aa=AA.get(r['name'])
            if aa is None:
                noncanon.append([key[0],key[1],r['name']]); aa='X'
            seq.append(aa)
            if BACK <= r['atoms']: complete+=1
        out[ch]={'residue_count':len(res),'sequence':''.join(seq),'noncanonical':noncanon,'backbone_complete_count':complete,'all_n_ca_c_o_complete':complete==len(res)}
    return out

# Pierce
pierce=ROOT/'.scratch/v2/pierce'
rows=[]
lines=(pierce/'antibody_antigen_cases.txt').read_text().splitlines()
header=lines[0].split('\t')
for line in lines[1:]:
    if not line.strip(): continue
    vals=line.split('\t')
    row=dict(zip(header,vals))
    case=row['Complex PDB'].strip().split('_')[0].upper()
    rb=pierce/'pdbs'/f'{case}_r_b.pdb'; lb=pierce/'pdbs'/f'{case}_l_b.pdb'
    rows.append({'case_id':case,'category':row['Category'].strip(),'new':row.get('New','').strip(),'antibody_name':row['Antibody'].strip(),'antigen_name':row['Antigen'].strip(),'complex_field':row['Complex PDB'].strip(),'antibody_field':row['Antibody PDB'].strip(),'antigen_field':row['Antigen PDB'].strip(),'r_b_exists':rb.exists(),'l_b_exists':lb.exists(),'r_b_sha256':sha256_file(rb) if rb.exists() else None,'l_b_sha256':sha256_file(lb) if lb.exists() else None,'binder_chains':parse_pdb(rb.read_text()) if rb.exists() else {},'target_chains':parse_pdb(lb.read_text()) if lb.exists() else {}})

# DeepRank reference
ref=ROOT/'.scratch/v2/deeprank/reference.tar.gz'
drows=[]; chainsets=collections.Counter(); errors=[]
with tarfile.open(ref,'r:gz') as t:
    members=[m for m in t.getmembers() if m.isfile() and m.name.endswith('_matched.pdb')]
    for i,m in enumerate(members,1):
        case=pathlib.Path(m.name).name.removesuffix('_matched.pdb').upper()
        try:
            b=t.extractfile(m).read(); text=b.decode('utf-8','replace')
            chains=parse_pdb(text)
            chainsets[tuple(chains)]+=1
            drows.append({'case_id':case,'member':m.name,'member_size':m.size,'member_sha256':hashlib.sha256(b).hexdigest(),'chains':chains})
        except Exception as e:
            errors.append({'case_id':case,'member':m.name,'error':repr(e)})
        if i%200==0: print('parsed deeprank',i,'/',len(members),flush=True)

pids={r['case_id'] for r in rows}; dids={r['case_id'] for r in drows}
out={'schema_version':1,'score_blind':True,'pierce':{'repo_commit':__import__('subprocess').check_output(['git','-C',str(pierce),'rev-parse','HEAD'],text=True).strip(),'manifest_sha256':sha256_file(pierce/'antibody_antigen_cases.txt'),'records':rows,'counts':{'records':len(rows),'all_bound_files_present':sum(r['r_b_exists'] and r['l_b_exists'] for r in rows),'binder_chain_sets':dict(collections.Counter(','.join(r['binder_chains']) for r in rows)),'target_chain_sets':dict(collections.Counter(','.join(r['target_chains']) for r in rows))}},'deeprank_ab':{'reference_tar_md5':hashlib.md5(ref.read_bytes()).hexdigest(),'reference_tar_sha256':sha256_file(ref),'records':drows,'errors':errors,'counts':{'matched_pdb_members':len(drows),'parse_errors':len(errors),'chain_sets':{'|'.join(k):v for k,v in chainsets.items()}}},'overlap':{'case_ids':sorted(pids & dids),'count':len(pids & dids)}}
outp=ROOT/'.scratch/v2/source_inventory.json'
outp.write_text(json.dumps(out,indent=2,sort_keys=True))
print(json.dumps({'pierce_records':len(rows),'deeprank_records':len(drows),'deeprank_errors':len(errors),'deeprank_chainsets':out['deeprank_ab']['counts']['chain_sets'],'overlap':len(pids&dids)},sort_keys=True))
print('sha256',sha256_file(outp))
