"""One-molecule docking in a separate process to limit classroom server hang time."""
import json, sys, traceback
from pathlib import Path

def main():
    inp=json.loads(Path(sys.argv[1]).read_text()); out=Path(sys.argv[2])
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    from vina import Vina
    mol=Chem.MolFromSmiles(inp['smiles'])
    if mol is None or '.' in inp['smiles']:raise ValueError('A single valid ligand is required (no fragments/salts).')
    mol=Chem.AddHs(mol)
    params=AllChem.ETKDGv3();params.randomSeed=int(inp['seed']);params.maxIterations=100
    code=AllChem.EmbedMolecule(mol,params)
    if code!=0:raise ValueError('3D conformer generation failed. Inspect stereochemistry and molecular flexibility.')
    if AllChem.MMFFHasAllMoleculeParams(mol):AllChem.MMFFOptimizeMolecule(mol,maxIters=250)
    else:AllChem.UFFOptimizeMolecule(mol,maxIters=250)
    prep=MoleculePreparation()
    setup=prep(mol)[0]
    pw=PDBQTWriterLegacy.write_string(setup)
    pdbqt=pw[0] if isinstance(pw,tuple) else pw
    if not pdbqt:raise RuntimeError('Meeko returned empty ligand PDBQT.')
    vina=Vina(sf_name='vina',cpu=1,seed=int(inp['seed']),verbosity=0)
    vina.set_receptor(inp['receptor'])
    vina.set_ligand_from_string(pdbqt)
    vina.compute_vina_maps(center=list(inp['center']),box_size=list(inp['size']))
    vina.dock(exhaustiveness=int(inp['exhaustiveness']),n_poses=3)
    energies=vina.energies(n_poses=3)
    if len(energies)<1:raise RuntimeError('No docking poses returned.')
    score=float(energies[0][0])
    vina.write_poses(inp['output_pose'],n_poses=3,overwrite=True)
    out.write_text(json.dumps({'score':score,'n_poses':len(energies)}))
    print(json.dumps({'score':score,'n_poses':len(energies)}))
if __name__=='__main__':
    try: main()
    except Exception:
        traceback.print_exc(file=sys.stderr);sys.exit(1)