import sys,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
import pandas as pd
from qsar import train_user_qsar

def test_qsar_labels():
    # Synthetic labels used ONLY to test the software; never presented as measured ADMET data.
    lines=[]
    for a in range(3,14):
        for b in range(1,5):
            smi='C'*a+('N' if b==1 else 'O' if b==2 else 'F' if b==3 else 'Cl')
            lines.append({'SMILES':smi,'Value':a*.45+b*.1})
    data=pd.DataFrame(lines)
    metrics,points,test=train_user_qsar(data,pd.DataFrame([{'Name':'query','SMILES':'CCCCO'}]),endpoint='Synthetic test')
    assert len(points)==1 and len(test)>8 and metrics['Test MAE']>=0