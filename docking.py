"""Receptor/ligand docking utilities. Scientific limitations are surfaced in the UI.
Real AutoDock Vina scores only; never generate proxy or fabricated docking energies.
"""
from __future__ import annotations
import json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import requests

PRESETS = {
    'Human acetylcholinesterase · Donepezil': ('4EY7','E20'),
    'HIV-1 protease · inhibitor complex': ('1HVR',None),
    'Human dihydrofolate reductase · antifolate': ('1U72',None),
    'SARS-CoV-2 main protease': ('7SI9',None),
}
MAX_PDB_BYTES=8*1024*1024

def fetch_pdb(pdb_id: str,timeout=18)->str:
    pdb_id=pdb_id.strip().upper()
    if not re.fullmatch(r'[A-Z0-9]{4}',pdb_id):raise ValueError('PDB accession must be four alphanumeric characters.')
    url=f'https://files.rcsb.org/download/{pdb_id}.pdb'
    r=requests.get(url,timeout=timeout,headers={'User-Agent':'DrugDesignStudio/1.0 teaching'})
    r.raise_for_status()
    if len(r.content)>MAX_PDB_BYTES:raise ValueError('PDB too large for this classroom app.')
    txt=r.text
    if not any(x.startswith('ATOM  ') for x in txt.splitlines()):raise ValueError('No ATOM records; upload a PDB file instead.')
    return txt

def pdb_chains(pdb_text: str):
    return sorted({line[21].strip() or '_' for line in pdb_text.splitlines() if line.startswith('ATOM  ') and len(line)>=54})

def pdb_ligands(pdb_text: str,chain: str|None=None):
    """List non-water crystallographic heterogroups with >=5 heavy atoms."""
    found={}
    for line in pdb_text.splitlines():
        if not line.startswith('HETATM') or len(line)<54:continue
        res=line[17:20].strip();ch=line[21].strip() or '_'
        if chain and ch!=chain:continue
        if res in {'HOH','WAT','DOD','SO4','PO4','NA','CL','MG','CA','ZN','GOL','EDO','PEG'}:continue
        atom=line[76:78].strip().upper() if len(line)>77 else line[12:16].strip()[0].upper()
        if atom in {'H','D'}:continue
        try: pt=np.array([float(line[k:k+8]) for k in (30,38,46)])
        except Exception:continue
        key=(ch,res,line[22:26].strip(),line[26:27].strip())
        found.setdefault(key,[]).append(pt)
    results=[]
    for (ch,res,idx,icode),pts in found.items():
        if len(pts)<5:continue
        xyz=np.stack(pts)
        results.append({'Label':f'{res} · chain {ch} · residue {idx}{icode}', 'resname':res,'chain':ch,
                        'resid':idx,'n_atoms':len(pts),'center':np.mean(xyz,axis=0).round(2).tolist(),
                        'dimensions':(np.ptp(xyz,axis=0)+10).round(2).tolist()})
    return sorted(results,key=lambda e:(-e['n_atoms'],e['Label']))

def selected_alternate_locations(pdb_text: str, chain: str) -> dict:
    """Identify alternate protein conformations in a selected chain.

    Prefer deposited altloc A when available; otherwise choose the conformer
    with the highest mean occupancy. The choice is exposed to the user and
    recorded in the Meeko preparation log; it is not structural validation.
    """
    alternatives = {}
    for ln in pdb_text.splitlines():
        if not ln.startswith('ATOM  ') or len(ln) < 54:
            continue
        if (ln[21].strip() or '_') != chain:
            continue
        alt = ln[16].strip()
        if not alt:
            continue
        residue = f"{chain}:{ln[22:26].strip()}{ln[26].strip()}"
        try:
            occupancy = float(ln[54:60])
        except (ValueError, IndexError):
            occupancy = 0.0
        alternatives.setdefault(residue, {}).setdefault(alt, []).append(occupancy)

    chosen = {}
    for residue, locations in alternatives.items():
        means = {k: sum(v) / len(v) for k, v in locations.items()}
        selected = 'A' if 'A' in locations else sorted(
            locations, key=lambda k: (-means[k], k)
        )[0]
        chosen[residue] = {
            'selected': selected,
            'available': sorted(locations),
            'occupancies': {k: round(v, 3) for k, v in means.items()},
        }
    return chosen


def extract_protein_chain(pdb_text: str, chain: str) -> str:
    """Keep one alternate conformation per residue and strip its altloc flag.

    Unselected conformer atoms are excluded, shared blank-altloc atoms remain.
    Clearing the column-17 altloc flag after selection avoids ambiguous Meeko
    template matching without deleting whole residues.
    """
    selected = selected_alternate_locations(pdb_text, chain)
    lines = []
    in_model = False
    for ln in pdb_text.splitlines():
        if ln.startswith('MODEL '):
            in_model = True
        if ln.startswith('ENDMDL') and in_model:
            break
        if not ln.startswith('ATOM  ') or len(ln) < 54:
            continue
        ch = ln[21].strip() or '_'
        if ch != chain:
            continue
        alt = ln[16].strip()
        if alt:
            residue = f"{chain}:{ln[22:26].strip()}{ln[26].strip()}"
            if alt != selected[residue]['selected']:
                continue
            # The preparation copy contains exactly one selected altloc.
            ln = ln[:16] + ' ' + ln[17:]
        try:
            float(ln[30:38]); float(ln[38:46]); float(ln[46:54])
        except ValueError:
            continue
        lines.append(ln)
    if len(lines) < 25:
        raise ValueError('Too few protein atoms for selected chain.')
    return '\n'.join(lines + ['TER', 'END', ''])

def check_docking_backend():
    checks={}
    try:
        import vina; checks['vina']=getattr(vina,'__version__','installed')
    except ImportError:checks['vina']='missing'
    try:
        import meeko;checks['meeko']=getattr(meeko,'__version__','installed')
    except ImportError:checks['meeko']='missing'
    checks['mk_prepare_receptor.py']='available' if shutil.which('mk_prepare_receptor.py') else 'missing'
    return checks

def prepare_receptor(pdb_text:str,chain:str,folder:Path,allow_delete_bad=False):
    """Prepare rigid protein receptor with Meeko; fail explicitly if chemistry incomplete."""
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
    alternates = selected_alternate_locations(pdb_text, chain)
    pdb=folder/'receptor_chain.pdb';pdb.write_text(extract_protein_chain(pdb_text,chain))
    out=folder/'receptor.pdbqt'
    cmd=shutil.which('mk_prepare_receptor.py')
    if not cmd:raise RuntimeError('Meeko executable unavailable: mk_prepare_receptor.py. Install requirements-full-linux.txt.')
    args=[cmd,'--read_pdb',str(pdb),'--write_pdbqt',str(out)]
    if allow_delete_bad:args.append('--delete_bad_res')
    try:p=subprocess.run(args,capture_output=True,text=True,timeout=120)
    except subprocess.TimeoutExpired as e:raise RuntimeError('Receptor preparation exceeded 120 s.') from e
    log=(p.stdout+'\n'+p.stderr)[-6000:]
    if alternates:
        choices = ', '.join(
            f"{residue}={info['selected']} (available {','.join(info['available'])})"
            for residue, info in sorted(alternates.items())
        )
        log = ('Alternative conformers resolved for chain '+chain+': '+choices+
               '. This selection is provisional and must be inspected.\n'+log)
    # Meeko versions differ in whether they append _rigid to PDBQT filenames.
    candidates=[out,folder/'receptor_rigid.pdbqt',*sorted(folder.glob('*_rigid.pdbqt'))]
    rigid=next((x for x in candidates if x.exists() and x.stat().st_size>=100),None)
    if p.returncode!=0 or rigid is None:
        raise RuntimeError('Meeko could not prepare this receptor. Inspect residue chemistry, missing atoms, protonation and cofactors.\n'+log)
    return rigid,log

def run_vina_batch(receptor_pdbqt:bytes,compounds:pd.DataFrame,center:list,size:list,exhaustiveness=8,seed=2026,max_seconds=180):
    if len(compounds)>12:raise ValueError('At most 12 ligands per classroom docking batch.')
    if len(receptor_pdbqt)>MAX_PDB_BYTES:raise ValueError('Receptor PDBQT too large.')
    if any(not(np.isfinite(v)) for v in [*center,*size]) or any(v<8 or v>42 for v in size):
        raise ValueError('Box dimensions must lie between 8 and 42 Å with finite values.')
    results=[]; pose_files={};logs=[]
    with tempfile.TemporaryDirectory(prefix='dds_dock_') as td:
        folder=Path(td)
        receptor=folder/'receptor.pdbqt';receptor.write_bytes(receptor_pdbqt)
        for i,r in enumerate(compounds.to_dict('records')):
            inp=folder/f'input_{i}.json';res=folder/f'out_{i}.json';pose=folder/f'pose_{i}.pdbqt'
            inp.write_text(json.dumps({'receptor':str(receptor),'smiles':r['SMILES'],'output_pose':str(pose),
                    'center':center,'size':size,'exhaustiveness':int(exhaustiveness),'seed':int(seed)}))
            try:
                p=subprocess.run([sys.executable,str(Path(__file__).with_name('vina_worker.py')),str(inp),str(res)],
                                 capture_output=True,text=True,timeout=max_seconds)
                if p.returncode==0 and res.exists():
                    d=json.loads(res.read_text());sc=float(d['score'])
                    results.append({'Name':r['Name'],'Vina score (kcal/mol)':round(sc,3),'Status':'OK',
                                    'Seed':seed,'Exhaustiveness':exhaustiveness})
                    if pose.exists():pose_files[r['Name']]=pose.read_bytes()
                else:
                    msg=(p.stderr+' '+p.stdout).strip()[-650:]
                    results.append({'Name':r['Name'],'Vina score (kcal/mol)':np.nan,'Status':'FAILED: '+msg[:200],
                                    'Seed':seed,'Exhaustiveness':exhaustiveness})
                logs.append((r['Name']+': '+(p.stdout+'\n'+p.stderr))[-1500:])
            except subprocess.TimeoutExpired:
                results.append({'Name':r['Name'],'Vina score (kcal/mol)':np.nan,'Status':f'TIMEOUT ({max_seconds}s)',
                                'Seed':seed,'Exhaustiveness':exhaustiveness})
                logs.append(r['Name']+': timeout')
    return pd.DataFrame(results),pose_files,'\n'.join(logs)

def pdbqt_contacts(pose_bytes: bytes,pdb_text: str,protein_chain:str, cutoff=4.0):
    """Proximity only, not formal H-bond or energetic decomposition."""
    ligand=[]
    for ln in pose_bytes.decode('utf-8',errors='replace').splitlines():
        if ln.startswith('ENDMDL'):break
        if not ln.startswith(('ATOM  ','HETATM')):continue
        el=ln[77:79].strip().upper() if len(ln)>79 else ln[12:16].strip()[0].upper()
        if el.startswith('H'):continue
        try:ligand.append([float(ln[i:i+8]) for i in [30,38,46]])
        except Exception:continue
    protein={}
    for ln in pdb_text.splitlines():
        if not ln.startswith('ATOM  ') or len(ln)<54:continue
        if (ln[21].strip() or '_')!=protein_chain:continue
        el=ln[76:78].strip().upper() if len(ln)>77 else ln[12:16].strip()[0].upper()
        if el=='H':continue
        try:xyz=np.array([float(ln[i:i+8]) for i in [30,38,46]])
        except Exception:continue
        ident=ln[17:20].strip()+' '+ln[22:26].strip()
        protein.setdefault(ident,[]).append(xyz)
    if not ligand:return pd.DataFrame(columns=['Residue','Closest distance (Å)','Ligand contacts < 4 Å'])
    lig=np.array(ligand);out=[]
    for k,points in protein.items():
        d=np.linalg.norm(np.array(points)[:,None,:]-lig[None,:,:],axis=2)
        if d.min()<=cutoff:out.append({'Residue':k,'Closest distance (Å)':round(float(d.min()),2),
                                     'Ligand contacts < 4 Å':int(np.sum(d<cutoff))})
    return pd.DataFrame(sorted(out,key=lambda r:r['Closest distance (Å)']))

def pocket_3d_figure(pose_bytes: bytes,pdb_text: str,protein_chain: str):
    """An honest, approximate 3D pocket depiction using atomic PDB/PDBQT coordinates."""
    import plotly.graph_objects as go
    ligand=[]
    for ln in pose_bytes.decode('utf-8',errors='replace').splitlines():
        if ln.startswith('ENDMDL'):break
        if not ln.startswith(('ATOM  ','HETATM')):continue
        elem=ln[77:79].strip().upper() if len(ln)>79 else ln[12:16].strip()[:1].upper()
        if elem.startswith('H'):continue
        try:ligand.append([float(ln[i:i+8]) for i in [30,38,46]])
        except Exception:continue
    if not ligand:raise ValueError('Pose contains no readable atomic coordinates.')
    L=np.asarray(ligand);P=[];ca=[];pnames=[]
    for ln in pdb_text.splitlines():
        if not ln.startswith('ATOM  ') or len(ln)<54 or (ln[21].strip() or '_')!=protein_chain:continue
        atom=ln[12:16].strip();elem=ln[76:78].strip().upper() if len(ln)>77 else atom[:1].upper()
        if elem=='H':continue
        try:coord=np.array([float(ln[i:i+8]) for i in [30,38,46]])
        except Exception:continue
        if atom=='CA':ca.append(coord)
        P.append(coord);pnames.append(ln[17:20].strip()+' '+ln[22:26].strip())
    p=np.asarray(P)
    mind=np.linalg.norm(p[:,None,:]-L[None,:,:],axis=2).min(axis=1)
    mask=mind<6
    fig=go.Figure()
    if len(ca)>3:
        ca=np.asarray(ca)
        fig.add_trace(go.Scatter3d(x=ca[:,0],y=ca[:,1],z=ca[:,2],mode='lines',
                                  line=dict(color='#A6BAC2',width=3),name='Protein Cα trace',hoverinfo='skip'))
    if mask.any():
        pn=p[mask];names=np.asarray(pnames)[mask]
        if len(pn)>1100:
            pn=pn[:1100];names=names[:1100]
        fig.add_trace(go.Scatter3d(x=pn[:,0],y=pn[:,1],z=pn[:,2],mode='markers',name='Pocket atoms ≤6 Å',
                marker=dict(size=2.8,color='#4A7A86',opacity=.64),text=names,hovertemplate='%{text}<extra></extra>'))
    fig.add_trace(go.Scatter3d(x=L[:,0],y=L[:,1],z=L[:,2],mode='markers',name='Docked ligand atoms',
                              marker=dict(size=5.5,color='#E19A49',opacity=.95)))
    fig.update_layout(template='plotly_white',title='Docked ligand and receptor neighbourhood (3D coordinates)',
                      scene=dict(xaxis_title='x (Å)',yaxis_title='y (Å)',zaxis_title='z (Å)',aspectmode='data'),
                      margin=dict(l=5,r=5,b=5,t=55),height=520,
                      legend=dict(orientation='h',y=-.12))
    return fig