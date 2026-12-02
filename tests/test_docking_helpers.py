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

def _atom(serial, residue, alt=' ', occupancy=1.0, x=1.0, atom='CA'):
    return (f"ATOM  {serial:5d} {atom:<4}{alt}ALA A{residue:4d}    "
            f"{x:8.3f}{2.0:8.3f}{3.0:8.3f}{occupancy:6.2f}{20.0:6.2f}           C")


def test_alternate_conformer_selection_and_normalization():
    from docking import selected_alternate_locations
    lines = [_atom(i, i) for i in range(1, 31)]
    lines += [_atom(31, 54, 'A', 0.60, 10.0),
              _atom(32, 54, 'B', 0.40, 99.0),
              _atom(33, 313, 'B', 0.75, 12.0),
              _atom(34, 313, 'C', 0.25, 99.0)]
    source = '\n'.join(lines)
    sel = selected_alternate_locations(source, 'A')
    assert sel['A:54']['selected'] == 'A'
    assert sel['A:313']['selected'] == 'B'
    extracted = extract_protein_chain(source, 'A')
    atoms = [ln for ln in extracted.splitlines() if ln.startswith('ATOM  ')]
    assert len(atoms) == 32
    assert all(ln[16] == ' ' for ln in atoms)
    assert not any(float(ln[30:38]) == 99.0 for ln in atoms)
    assert any(float(ln[30:38]) == 10.0 for ln in atoms)
    assert any(float(ln[30:38]) == 12.0 for ln in atoms)


def test_meeko_receives_resolved_altloc_without_bad_res_deletion(tmp_path, monkeypatch):
    from types import SimpleNamespace
    import docking
    lines = [_atom(i, i) for i in range(1, 31)]
    lines += [_atom(31, 54, 'A', .60, 11.0), _atom(32, 54, 'B', .40, 99.0)]
    commands = []
    def fake_run(args, capture_output, text, timeout):
        commands.append(args)
        receptor = pathlib.Path(args[args.index('--read_pdb') + 1])
        assert all(ln[16] == ' ' for ln in receptor.read_text().splitlines() if ln.startswith('ATOM  '))
        output = pathlib.Path(args[args.index('--write_pdbqt') + 1])
        output.write_text('REMARK Mock prepared receptor; NOT a real docking file\\n' * 8)
        return SimpleNamespace(returncode=0, stdout='Mock success', stderr='')
    monkeypatch.setattr(docking.shutil, 'which', lambda _: '/usr/bin/mk_prepare_receptor.py')
    monkeypatch.setattr(docking.subprocess, 'run', fake_run)
    outfile, log = docking.prepare_receptor('\n'.join(lines), 'A', tmp_path)
    assert outfile.is_file()
    assert '--delete_bad_res' not in commands[0]
    assert 'A:54=A' in log
