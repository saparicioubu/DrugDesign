import sys,pathlib
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]))
from docking import pdb_chains,pdb_ligands,extract_protein_chain,check_docking_backend

def test_pdb_parse():
    protein='ATOM      1  CA  ALA A  10      12.000  13.000  14.000  1.00 20.00           C'
    lines=[protein.replace('      1 ','%7d '%i) for i in range(1,35)]
    ligand=[f'HETATM{i+1:5d}  C1  E20 A 604    {2.0+i:8.3f}{3.0:8.3f}{4.0:8.3f}  1.00 20.00           C' for i in range(6)]
    text='\n'.join(lines+ligand)
    assert pdb_chains(text)==['A']
    assert len(pdb_ligands(text))==1
    assert len(extract_protein_chain(text,'A').splitlines())==36