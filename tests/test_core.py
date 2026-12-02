import sys, pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import math
import pandas as pd
import numpy as np
from core import *
def test_donepezil():
    x=calc_descriptors(DEFAULT_INPUT)
    assert x.iloc[0]['Formula']=='C24H29NO3'
    assert abs(x.iloc[0]['MW (g/mol)']-379.50)<.02
    assert x.iloc[0]['HBD']==0

def test_analogue_gen():
    d=generate_analogues(DONEPEZIL_SMILES)
    assert len(d)>=4
    assert d.SMILES.nunique()==len(d)
    for smi in d.SMILES: assert valid_mol(smi) is not None

def test_pk():
    s=pk_summary()
    assert abs(s['AUC infinity (mg*h/L)']-6)<1e-10
    assert abs(s['t1/2 (h)']-math.log(2)*8)<1e-10
    t=np.linspace(0,24,100)
    assert np.min(pk_profile(t,ka=.125,CL=5,V=40))>=0
    _,summ=pk_sensitivity()
    assert abs(summ.loc[summ.Scenario=='CL +50%','AUC infinity (mg*h/L)'].iloc[0]-4)<1e-10
    assert abs(summ.loc[summ.Scenario=='F -25%','AUC infinity (mg*h/L)'].iloc[0]-4.5)<1e-10

def test_pareto():
    arr=np.array([[1,1],[2,2],[.5,4],[1,1],[2,np.nan]])
    k=pareto_mask(arr,[True,True])
    assert k.tolist()==[True,False,True,True,False]

def test_validation():
    df=pd.DataFrame([{'Name':'test','SMILES':'CCO'},{'Name':'again','SMILES':'OCC'},{'Name':'invalid','SMILES':'NOT*A'}])
    x,err=standardize_input(df)
    assert len(x)==1 and len(err)==2