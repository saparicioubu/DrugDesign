"""Optional user-data QSAR/QSPR modelling: no pretrained biomedical claims."""
from __future__ import annotations
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors,Lipinski,rdMolDescriptors,AllChem,Crippen
from rdkit.Chem.Scaffolds import MurckoScaffold
from sklearn.pipeline import make_pipeline
from sklearn.impute import SimpleImputer
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupShuffleSplit,train_test_split,GroupKFold,KFold,cross_val_score
from sklearn.metrics import r2_score,mean_absolute_error,mean_squared_error
from core import valid_mol,standardize_input

FEATURES=['MW','TPSA','HBD','HBA','RotB','AromaticRings','HeavyAtoms','FractionCsp3','RingCount','NHOHCount','NOCount','HallKierAlpha']
def features_for(mol):
    return [Descriptors.MolWt(mol),rdMolDescriptors.CalcTPSA(mol),Lipinski.NumHDonors(mol),
            Lipinski.NumHAcceptors(mol),Lipinski.NumRotatableBonds(mol),Lipinski.NumAromaticRings(mol),
            mol.GetNumHeavyAtoms(),rdMolDescriptors.CalcFractionCSP3(mol),Lipinski.RingCount(mol),
            Lipinski.NHOHCount(mol),Lipinski.NOCount(mol),Descriptors.HallKierAlpha(mol)]

def train_user_qsar(dataset: pd.DataFrame,compound_library:pd.DataFrame,endpoint:str='Activity',unit:str='',seed:int=2026):
    if not {'SMILES','Value'}.issubset(dataset.columns):raise ValueError('Dataset must have SMILES and Value columns.')
    if len(dataset)>4000:raise ValueError('Maximum 4000 training data rows.')
    rows=[]; seen={}; invalid=0
    for r in dataset.to_dict('records'):
        m=valid_mol(str(r['SMILES']))
        if m is None:invalid+=1;continue
        try:y=float(r['Value'])
        except Exception:invalid+=1;continue
        if not np.isfinite(y):invalid+=1;continue
        can=Chem.MolToSmiles(m,isomericSmiles=True)
        if can in seen:
            if abs(seen[can]-y)>1e-8:raise ValueError('Conflicting measured endpoint values for same canonical SMILES: '+can[:45])
            continue
        seen[can]=y
        scaff=MurckoScaffold.MurckoScaffoldSmiles(mol=m,includeChirality=False) or can
        rows.append((can,features_for(m),y,scaff))
    if len(rows)<40:raise ValueError('At least 40 unique and valid labelled molecules are required for an illustrative model.')
    smiles=[r[0] for r in rows];X=np.asarray([r[1] for r in rows],float)
    Y=np.asarray([r[2] for r in rows],float);groups=np.asarray([r[3] for r in rows])
    groupcount=len(set(groups));idx=np.arange(len(Y))
    if groupcount>=10:
        train_id,test_id=next(GroupShuffleSplit(n_splits=1,test_size=.22,random_state=seed).split(X,Y,groups))
        split='Murcko scaffold-group split'
    else:
        train_id,test_id=train_test_split(idx,test_size=.25,random_state=seed)
        split='random (few distinct scaffolds; weak extrapolation test)'
    if len(test_id)<8:raise ValueError('Too few independent test compounds after split.')
    reg=make_pipeline(SimpleImputer(strategy='median'),RandomForestRegressor(n_estimators=140,
                         min_samples_leaf=2,max_features=.8,random_state=seed,n_jobs=1))
    reg.fit(X[train_id],Y[train_id]);pred=reg.predict(X[test_id])
    r2=float(r2_score(Y[test_id],pred));mae=float(mean_absolute_error(Y[test_id],pred))
    rmse=float(np.sqrt(mean_squared_error(Y[test_id],pred)))
    train_groups=groups[train_id]
    if len(set(train_groups))>=3 and split.startswith('Murcko'):
        cv=GroupKFold(n_splits=3)
        scores=cross_val_score(reg,X[train_id],Y[train_id],groups=train_groups,cv=cv,scoring='neg_mean_absolute_error',n_jobs=1)
    else:
        cv=KFold(n_splits=3,shuffle=True,random_state=seed)
        scores=cross_val_score(reg,X[train_id],Y[train_id],cv=cv,scoring='neg_mean_absolute_error',n_jobs=1)
    fps=[]
    gen=AllChem.GetMorganGenerator(radius=2,fpSize=2048)
    for i in train_id:fps.append(gen.GetFingerprint(Chem.MolFromSmiles(smiles[i])))
    pp=[]
    for r in compound_library.to_dict('records'):
        m=valid_mol(r['SMILES'])
        if m is None:continue
        model_pred=float(reg.predict(np.array([features_for(m)]))[0]);fp=gen.GetFingerprint(m)
        nearest=max(DataStructs.BulkTanimotoSimilarity(fp,fps)) if fps else 0.
        pp.append({'Name':r['Name'],'Endpoint':endpoint,'Prediction':model_pred,'Units':unit,
                   'Model':'Student-trained Random Forest','InDomain': 'Similarity proxy ≥0.35' if nearest>=.35 else 'Outside similarity proxy',
                   'Nearest train Tanimoto':round(nearest,3),'Uncertainty':'Not calibrated'})
    metrics={'Endpoint':endpoint,'Units':unit,'N labelled unique molecules':len(rows),'Invalid or incomplete':invalid,
            'Train N':len(train_id),'Test N':len(test_id),'Split':split,'Scaffold groups':groupcount,
            'Test R2':round(r2,3),'Test MAE':round(mae,3),'Test RMSE':round(rmse,3),
            'Train CV MAE (3-fold)':round(-np.mean(scores),3),
            'Important':'Exploratory; no external independent validation, uncertain chemical applicability domain. '
                        'Training labels must be measured and provenance documented.'}
    test_predictions=pd.DataFrame({'Actual':Y[test_id],'Predicted':pred})
    return metrics,pd.DataFrame(pp),test_predictions