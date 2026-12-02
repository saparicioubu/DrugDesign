"""Pure, testable scientific functions for DrugDesign Studio.
No experimental ADMET or biological activity is inferred from simple descriptors.
"""
from __future__ import annotations
import io, math, re, hashlib
from itertools import product
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Descriptors, Crippen, Lipinski, rdMolDescriptors, QED, BRICS, Draw
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.warning')
DONEPEZIL_SMILES = 'COc1cc2c(cc1OC)C(=O)CC2CC1CCN(Cc2ccccc2)CC1'
DEFAULT_INPUT = pd.DataFrame([{'Name':'Donepezil (reference)','SMILES':DONEPEZIL_SMILES}])
DESCRIPTOR_COLUMNS = ['Name','SMILES','Formula','MW (g/mol)','cLogP (RDKit)','TPSA (A2)','HBD','HBA','RotB','Aromatic rings','QED','Lipinski flags','Fraction Csp3','Heavy atoms']

def valid_mol(smiles: str):
    if not isinstance(smiles,str) or not smiles.strip(): return None
    if len(smiles)>800: return None
    try: return Chem.MolFromSmiles(smiles.strip())
    except Exception: return None

def standardize_input(df: pd.DataFrame, max_molecules: int=80):
    required={'Name','SMILES'}
    if not required.issubset(df.columns): raise ValueError('The table must contain Name and SMILES columns.')
    rows=[]; errors=[]; seen={}; names=set()
    for i,rec in df.iterrows():
        name=str(rec.get('Name','')).strip()
        smi=str(rec.get('SMILES','')).strip()
        if not name or not smi or name.lower()=='nan' or smi.lower()=='nan': continue
        if len(name)>90 or re.search(r'[\r\n\x00]',name):
            errors.append(f'Row {i+1}: invalid name.'); continue
        mol=valid_mol(smi)
        if mol is None:
            errors.append(f'{name}: invalid SMILES.'); continue
        can=Chem.MolToSmiles(mol,canonical=True,isomericSmiles=True)
        if can in seen:
            errors.append(f'{name}: duplicate of {seen[can]}.'); continue
        if name in names:
            errors.append(f'{name}: duplicate name.');continue
        names.add(name); seen[can]=name
        rows.append({'Name':name,'SMILES':can})
        if len(rows)>=max_molecules:
            errors.append(f'Limit {max_molecules} compounds; remaining entries ignored.');break
    return pd.DataFrame(rows,columns=['Name','SMILES']), errors

def calc_descriptors(df):
    rows=[]
    for r in df.to_dict('records'):
        m=valid_mol(r['SMILES'])
        if m is None:continue
        mw=Descriptors.MolWt(m); lp=Crippen.MolLogP(m);tpsa=rdMolDescriptors.CalcTPSA(m)
        hbd=Lipinski.NumHDonors(m);hba=Lipinski.NumHAcceptors(m)
        flags=sum([mw>500,lp>5,hbd>5,hba>10])
        rows.append({'Name':r['Name'],'SMILES':r['SMILES'],
                     'Formula':rdMolDescriptors.CalcMolFormula(m),'MW (g/mol)':round(mw,2),
                     'cLogP (RDKit)':round(lp,2),'TPSA (A2)':round(tpsa,2),'HBD':int(hbd),
                     'HBA':int(hba),'RotB':int(Lipinski.NumRotatableBonds(m)),
                     'Aromatic rings':int(Lipinski.NumAromaticRings(m)),
                     'QED':round(QED.qed(m),3),'Lipinski flags':int(flags),
                     'Fraction Csp3':round(rdMolDescriptors.CalcFractionCSP3(m),3),
                     'Heavy atoms':int(m.GetNumHeavyAtoms())})
    return pd.DataFrame(rows,columns=DESCRIPTOR_COLUMNS)

def _edited_mol(mol, op):
    """Simple transparent structural edits; no claims of synthetic feasibility."""
    matches=[]
    if op in ('O-methyl to OH','O-methyl to O-ethyl'):
        query=Chem.MolFromSmarts('[c][O][CH3]')
        for match in mol.GetSubstructMatches(query):
            aromatic_idx,oxygen_idx,carbon_idx=match
            rw=Chem.RWMol(mol)
            if op=='O-methyl to OH':rw.RemoveAtom(carbon_idx)
            else:
                x=rw.AddAtom(Chem.Atom('C'));rw.AddBond(carbon_idx,x,Chem.BondType.SINGLE)
            try:
                new=rw.GetMol();Chem.SanitizeMol(new);matches.append(new)
            except Exception:pass
    elif op in ('Aromatic C-H to C-F','Aromatic C-H to C-CH3'):
        for atom in mol.GetAtoms():
            if not atom.GetIsAromatic() or atom.GetSymbol()!='C' or atom.GetTotalNumHs()<1:continue
            rw=Chem.RWMol(mol);x=rw.AddAtom(Chem.Atom('F' if op.endswith('C-F') else 'C'))
            rw.AddBond(atom.GetIdx(),x,Chem.BondType.SINGLE)
            try:
                new=rw.GetMol();Chem.SanitizeMol(new);matches.append(new)
            except Exception:pass
    return matches

def generate_analogues(smiles, operations=None, max_new=25):
    operations=operations or ['O-methyl to OH','O-methyl to O-ethyl','Aromatic C-H to C-F','Aromatic C-H to C-CH3']
    m=valid_mol(smiles)
    if m is None:raise ValueError('Invalid seed SMILES.')
    ref=Chem.MolToSmiles(m,isomericSmiles=True)
    seen={ref};outs=[]
    for op in operations:
        for m2 in _edited_mol(m,op):
            smi=Chem.MolToSmiles(m2,isomericSmiles=True)
            if smi not in seen and m2.GetNumHeavyAtoms()<=90:
                seen.add(smi)
                outs.append({'Name':f'Analogue {len(outs)+1:02d} · {op}', 'SMILES':smi, 'Edit':op})
                if len(outs)>=max_new:return pd.DataFrame(outs)
    return pd.DataFrame(outs,columns=['Name','SMILES','Edit'])

def brics_candidates(seed_smiles: list[str], limit: int=25):
    """BRICS recombination across multiple compatible input molecules, capped for classroom use."""
    fragments=set()
    for s in seed_smiles:
        m=valid_mol(s)
        if m is not None:fragments |= BRICS.BRICSDecompose(m)
    frags=[]
    for f in sorted(fragments):
        mol=valid_mol(f)
        if mol is not None:frags.append(mol)
    results=[]; seen=set(seed_smiles)
    if len(frags)<2:return pd.DataFrame(columns=['Name','SMILES'])
    for m in BRICS.BRICSBuild(frags,onlyCompleteMols=True,scrambleReagents=False,maxDepth=3):
        if m.GetNumHeavyAtoms()>65 or m.GetNumHeavyAtoms()<12:continue
        try:
            Chem.SanitizeMol(m);s=Chem.MolToSmiles(m,isomericSmiles=True)
            if s not in seen:
                seen.add(s);results.append({'Name':f'BRICS {len(results)+1:02d}','SMILES':s})
            if len(results)>=limit: break
        except Exception: pass
    return pd.DataFrame(results,columns=['Name','SMILES'])

def molecule_grid_png(df, nperrow=4):
    mols=[]; legends=[]
    for row in df.to_dict('records')[:24]:
        m=valid_mol(row['SMILES'])
        if m is not None:mols.append(m);legends.append(row['Name'][:31])
    if not mols:return b''
    im=Draw.MolsToGridImage(mols,legends=legends,molsPerRow=nperrow,subImgSize=(285,225),useSVG=False)
    buf=io.BytesIO();im.save(buf,format='PNG');return buf.getvalue()

def smiles_similarity(smiles_1,smiles_2):
    a,b=valid_mol(smiles_1),valid_mol(smiles_2)
    if a is None or b is None:return float('nan')
    f1=AllChem.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint(a)
    f2=AllChem.GetMorganGenerator(radius=2,fpSize=2048).GetFingerprint(b)
    return float(DataStructs.TanimotoSimilarity(f1,f2))

def pk_profile(t_hours, dose_mg=50.,F=0.60,ka=1.,CL=5.,V=40.):
    t=np.asarray(t_hours,dtype=float)
    if any(v<=0 for v in (dose_mg,ka,CL,V)) or not(0<F<=1):raise ValueError('D, ka, CL, V > 0 and 0 < F <= 1 are required')
    ke=CL/V
    if np.isclose(ka,ke,rtol=1e-8,atol=1e-11): C=F*dose_mg/V*ka*t*np.exp(-ka*t)
    else: C=F*dose_mg*ka/(V*(ka-ke))*(np.exp(-ke*t)-np.exp(-ka*t))
    return np.maximum(C,0)

def pk_summary(dose=50.,F=.6,ka=1.,CL=5.,V=40.):
    times=np.linspace(0,120,2401)
    C=pk_profile(times,dose,F,ka,CL,V)
    tmax=(np.log(ka/(CL/V))/(ka-CL/V) if not np.isclose(ka,CL/V) else 1/ka)
    return {'ke (h-1)':CL/V,'t1/2 (h)':math.log(2)*V/CL,'AUC infinity (mg*h/L)':F*dose/CL,
            'AUC 0-120h (mg*h/L)':float(trapezoid(C,times)),'Cmax (mg/L)':float(pk_profile(np.array([tmax]),dose,F,ka,CL,V)[0]),'Tmax (h)':float(tmax)}

def pk_sensitivity(dose=50.,F=.6,ka=1.,CL=5.,V=40.,t_end=72.):
    t=np.linspace(0,float(t_end),600)
    sets={'Base':dict(dose_mg=dose,F=F,ka=ka,CL=CL,V=V),
          'CL +50%':dict(dose_mg=dose,F=F,ka=ka,CL=1.5*CL,V=V),
          'F -25%':dict(dose_mg=dose,F=.75*F,ka=ka,CL=CL,V=V)}
    rows=[]; summaries=[]
    for name,p in sets.items():
        cs=pk_profile(t,**p)
        rows.extend({'Scenario':name,'Time (h)':float(a),'Concentration (mg/L)':float(b)} for a,b in zip(t,cs))
        metrics=pk_summary(p['dose_mg'],p['F'],p['ka'],p['CL'],p['V'])
        metrics.update({'Scenario':name, 'D (mg)':p['dose_mg'],'F':p['F'],'ka (h-1)':p['ka'],'CL (L/h)':p['CL'],'V (L)':p['V']})
        summaries.append(metrics)
    return pd.DataFrame(rows),pd.DataFrame(summaries)

def pareto_mask(values: np.ndarray, minimize: list[bool]):
    data=np.asarray(values,dtype=float)
    if data.ndim!=2:raise ValueError('2-D array expected')
    if data.shape[1]!=len(minimize):raise ValueError('Objective count mismatch')
    z=data*np.array([1 if f else -1 for f in minimize])[None,:]
    valid=np.isfinite(z).all(axis=1)
    keep=np.zeros(len(z),dtype=bool)
    for i in np.flatnonzero(valid):
        dominates=np.all(z[valid]<=z[i],axis=1)&np.any(z[valid]<z[i],axis=1)
        keep[i]=not dominates.any()
    return keep

def evidence_table(df_desc,dock_df=None,pred_df=None):
    df=df_desc[['Name','MW (g/mol)','cLogP (RDKit)','TPSA (A2)','QED','Lipinski flags']].copy()
    df['Property evidence']='RDKit calculated'
    df['ADMET status']='Not measured / not predicted'
    df['Docking status']='Not performed'
    if dock_df is not None and not dock_df.empty:
        sub=dock_df[['Name','Vina score (kcal/mol)','Status']].drop_duplicates('Name')
        df=df.merge(sub,on='Name',how='left');df['Docking status']=df['Status'].fillna('Not performed');df=df.drop(columns=['Status'])
    if pred_df is not None and not pred_df.empty:
        names=set(pred_df['Name'].dropna());df.loc[df['Name'].isin(names),'ADMET status']='External predictions supplied; verify model/AD'
    return df