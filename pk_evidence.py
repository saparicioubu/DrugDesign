"""Evidence-labelled oral pharmacokinetic comparisons for DrugDesign Studio.

Inputs are user-provided; descriptors/docking NEVER imply pharmacokinetic values.
Single oral dose, one compartment, first-order absorption and elimination.
No automatic extrapolation to humans/patients, metabolites or multiple dosing.
"""
from __future__ import annotations

import math
import numpy as np
import pandas as pd
from core import pk_profile, pk_summary

PK_COLUMNS = [
    'Name', 'Dose_mg', 'F', 'ka_h-1', 'CL_L_h', 'V_L',
    'Evidence', 'Source', 'Applicability_notes'
]
PK_EVIDENCE_LEVELS = [
    'Measured / literature (cited)',
    'Predicted / fitted (documented model)',
    'Mixed (specify provenance per parameter)',
    'Hypothetical (illustrative scenario)',
]
PK_RANGES = {
    'Dose_mg': (0.0, 3000.0),
    'F': (0.0, 1.0),
    'ka_h-1': (0.0, 10.0),
    'CL_L_h': (0.0, 400.0),
    'V_L': (0.0, 1000.0),
}


def validate_pk_table(table: pd.DataFrame, known_names, *, max_rows: int = 24) -> pd.DataFrame:
    """Strictly validate all rows; never silently drop/convert dubious source data."""
    if not isinstance(table, pd.DataFrame):
        raise ValueError('PK parameters must be supplied as a table.')
    missing = [c for c in PK_COLUMNS if c not in table.columns]
    if missing:
        raise ValueError('Missing required PK columns: ' + ', '.join(missing))
    if table.empty:
        raise ValueError('No PK parameter rows provided.')
    if len(table) > max_rows:
        raise ValueError(f'At most {max_rows} molecular profiles can be compared.')
    valid_names = set(map(str, known_names))
    used_names = set()
    clean_rows = []
    for i, record in enumerate(table[PK_COLUMNS].to_dict('records'), start=1):
        label = f'Row {i}'
        name = str(record['Name']).strip()
        if name not in valid_names:
            raise ValueError(f'{label}: molecule {name!r} is not in the current molecular library.')
        if name in used_names:
            raise ValueError(f'{label}: duplicate molecule {name!r}. Only one profile per molecule is supported.')
        used_names.add(name)
        cleaned = {'Name': name}
        for col, (low, high) in PK_RANGES.items():
            value = record[col]
            if isinstance(value, bool):
                raise ValueError(f'{label} ({name}): invalid {col} value.')
            try:
                x = float(value)
            except (TypeError, ValueError):
                raise ValueError(f'{label} ({name}): {col} must be a number.') from None
            if not math.isfinite(x) or not (low < x <= high):
                raise ValueError(f'{label} ({name}): {col} must lie in ({low}, {high}].')
            cleaned[col] = x
        evidence = str(record['Evidence']).strip()
        if evidence not in PK_EVIDENCE_LEVELS:
            raise ValueError(f'{label} ({name}): choose one of the defined evidence levels.')
        source = str(record['Source']).strip()
        notes = str(record['Applicability_notes']).strip()
        if source.lower() == 'nan':
            source = ''
        if notes.lower() == 'nan':
            notes = ''
        if len(source) > 400 or len(notes) > 1500:
            raise ValueError(f'{label} ({name}): source or applicability notes are excessively long.')
        if evidence != 'Hypothetical (illustrative scenario)' and not source:
            raise ValueError(f'{label} ({name}): non-hypothetical parameters require a citable source/model.')
        if evidence in PK_EVIDENCE_LEVELS[1:3] and not notes:
            raise ValueError(f'{label} ({name}): document model applicability or each parameter’s provenance.')
        if evidence == 'Hypothetical (illustrative scenario)' and not source:
            source = 'Student-defined hypothetical scenario (no pharmacological evidence)'
        cleaned.update(Evidence=evidence, Source=source, Applicability_notes=notes)
        clean_rows.append(cleaned)
    return pd.DataFrame(clean_rows, columns=PK_COLUMNS)


def illustrative_pk_row(name: str) -> dict:
    """A reference scenario, not a PK estimate for the specified compound."""
    return {
        'Name': name,
        'Dose_mg': 50.0,
        'F': 0.60,
        'ka_h-1': 1.0,
        'CL_L_h': 5.0,
        'V_L': 40.0,
        'Evidence': 'Hypothetical (illustrative scenario)',
        'Source': 'Illustrative assumptions only; not derived from this molecule',
        'Applicability_notes': 'Independent teaching scenario. Values not inferred from molecular structure, docking, or observed human PK.'
    }


def compare_pk_profiles(table: pd.DataFrame, known_names, *, t_end: float = 72.0, n_times: int = 500):
    """Return time curves and per-compound metrics with provenance carried through."""
    clean = validate_pk_table(table, known_names)
    if not (math.isfinite(float(t_end)) and 1 <= t_end <= 240):
        raise ValueError('Time horizon must be within 1–240 hours.')
    if not (50 <= n_times <= 2000):
        raise ValueError('Time grid must contain 50–2000 points.')
    times = np.linspace(0.0, float(t_end), int(n_times))
    curves = []
    summaries = []
    for rec in clean.to_dict('records'):
        vals = dict(dose_mg=rec['Dose_mg'], F=rec['F'], ka=rec['ka_h-1'], CL=rec['CL_L_h'], V=rec['V_L'])
        c = pk_profile(times, **vals)
        curves.append(pd.DataFrame({
            'Name': rec['Name'], 'Time (h)': times, 'Concentration (mg/L)': c,
            'Evidence': rec['Evidence']
        }))
        summ = pk_summary(vals['dose_mg'], vals['F'], vals['ka'], vals['CL'], vals['V'])
        summaries.append({**rec, **summ})
    return pd.concat(curves, ignore_index=True), pd.DataFrame(summaries)