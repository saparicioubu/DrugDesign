import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import math
import pandas as pd
import pytest
from pk_evidence import (PK_COLUMNS, validate_pk_table, illustrative_pk_row,
                         compare_pk_profiles, PK_EVIDENCE_LEVELS)

NAMES = ['Donepezil (reference)', 'Analogue A', 'Analogue B']


def test_hypothetical_reference_means_no_structure_inference():
    row = illustrative_pk_row(NAMES[0])
    assert row['Evidence'] == 'Hypothetical (illustrative scenario)'
    data = validate_pk_table(pd.DataFrame([row]), NAMES)
    curves, summary = compare_pk_profiles(data, NAMES)
    assert len(curves) == 500
    s = summary.iloc[0]
    assert s['Name'] == NAMES[0]
    assert math.isclose(s['AUC infinity (mg*h/L)'], 6.0)
    assert math.isclose(s['t1/2 (h)'], math.log(2) * 8)
    assert s['Source'].startswith('Illustrative')
    assert curves['Concentration (mg/L)'].min() >= 0


def test_two_molecules_can_be_compared_at_identical_doses_with_different_hypotheses():
    a = illustrative_pk_row(NAMES[0])
    b = illustrative_pk_row(NAMES[1]); b['CL_L_h'] = 7.5
    curves, sums = compare_pk_profiles(pd.DataFrame([a,b]), NAMES, t_end=48)
    assert len(curves) == 1000
    assert set(sums.Name) == {NAMES[0], NAMES[1]}
    assert math.isclose(sums.loc[sums.Name==NAMES[1], 'AUC infinity (mg*h/L)'].iloc[0], 4.0)
    assert all(sums.Evidence.str.startswith('Hypothetical'))


def test_measured_requires_citable_source():
    row = illustrative_pk_row(NAMES[0]); row['Evidence'] = PK_EVIDENCE_LEVELS[0]; row['Source']=''
    with pytest.raises(ValueError, match='citable source'):
        validate_pk_table(pd.DataFrame([row]), NAMES)
    row['Source'] = 'DOI:10.0000/example (illustrative reference identifier)'
    assert len(validate_pk_table(pd.DataFrame([row]), NAMES)) == 1


def test_predicted_and_mixed_need_provenance_and_applicability():
    for evidence in PK_EVIDENCE_LEVELS[1:3]:
        row = illustrative_pk_row(NAMES[0]); row['Evidence'] = evidence
        row['Applicability_notes'] = ''
        with pytest.raises(ValueError, match='applicability|provenance'):
            validate_pk_table(pd.DataFrame([row]), NAMES)


@pytest.mark.parametrize('bad_update', [
    {'F':1.2}, {'F':0}, {'CL_L_h':0}, {'V_L':-1}, {'ka_h-1':float('nan')},
    {'Dose_mg':float('inf')}, {'Dose_mg':None}
])
def test_invalid_parameters_rejected(bad_update):
    row = illustrative_pk_row(NAMES[0]); row.update(bad_update)
    with pytest.raises(ValueError):
        validate_pk_table(pd.DataFrame([row]), NAMES)


def test_wrong_names_and_duplicates_and_columns_rejected():
    row = illustrative_pk_row('Unlisted compound')
    with pytest.raises(ValueError, match='not in the current molecular library'):
        validate_pk_table(pd.DataFrame([row]), NAMES)
    row = illustrative_pk_row(NAMES[0])
    with pytest.raises(ValueError, match='duplicate'):
        validate_pk_table(pd.DataFrame([row,row]), NAMES)
    with pytest.raises(ValueError, match='Missing required'):
        validate_pk_table(pd.DataFrame([{'Name':NAMES[0]}]), NAMES)


def test_pk_metadata_provenance_preserved():
    row = illustrative_pk_row(NAMES[0]); row['Evidence'] = PK_EVIDENCE_LEVELS[2]
    row['Source'] = 'F: measured reference A; CL: model B; V: model C; ka: fitted D'
    row['Applicability_notes'] = 'Separate sources, nonclinical assumptions, same oral formulation.'
    clean = validate_pk_table(pd.DataFrame([row]), NAMES)
    _,summ = compare_pk_profiles(clean, NAMES)
    for field in PK_COLUMNS:
        assert field in summ.columns
    assert summ.iloc[0]['Source'] == row['Source']
    assert summ.iloc[0]['Evidence'] == row['Evidence']