"""DrugDesign Studio | Teaching web app for reproducible drug candidate prioritisation.
Run: streamlit run app.py
"""
from __future__ import annotations
import io, json, zipfile, time, tempfile, hashlib
from urllib.parse import quote
import requests
from pathlib import Path
import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from core import (
    DONEPEZIL_SMILES,DEFAULT_INPUT, standardize_input,calc_descriptors,generate_analogues,
    brics_candidates,molecule_grid_png,pk_profile,pk_sensitivity,pk_summary,pareto_mask,
    evidence_table,smiles_similarity
)
from qsar import train_user_qsar
from pk_evidence import (PK_COLUMNS, PK_EVIDENCE_LEVELS, validate_pk_table,
                         illustrative_pk_row, compare_pk_profiles)
from docking import (PRESETS,fetch_pdb,pdb_chains,pdb_ligands,selected_alternate_locations,prepare_receptor,
                     check_docking_backend,run_vina_batch,pdbqt_contacts,pocket_3d_figure)

st.set_page_config(page_title='DrugDesign Studio | Health Sciences',page_icon='⚗️',layout='wide',
                   initial_sidebar_state='expanded')
st.markdown('''<style>
:root {--navy:#163A56; --teal:#127C89; --light:#EAF3F4;}
.block-container{max-width:1390px;padding-top:1.55rem;padding-bottom:3rem}
[data-testid="stSidebar"]{background:#F3F7F9}
h1,h2,h3{letter-spacing:-.025em}
h1{color:#14354F;font-weight:720}
h2{color:#14354F}
[data-testid="stMetric"]{border:1px solid #DCE7EA;border-radius:10px;padding:12px;background:#F7FAFC}
div.stButton>button[kind="primary"]{background:#126D7A;border-color:#126D7A}
.cardline{border-left:4px solid #168A99;padding:8px 14px;background:#F5F9FA;margin:10px 0}
.smallnote{font-size:.87rem;color:#596F7C}
</style>''',unsafe_allow_html=True)

APP_AUTHOR='Prof. Santiago Aparicio - Department of Chemistry / ICCRAM - University of Burgos'
LOGO_PATH=Path(__file__).with_name('logo_ubu_iccram.png')

if 'molecules' not in st.session_state:
    st.session_state.molecules=DEFAULT_INPUT.copy()
if 'edit_version' not in st.session_state:st.session_state.edit_version=1
if 'dock_results' not in st.session_state:st.session_state.dock_results=pd.DataFrame()
if 'pose_files' not in st.session_state:st.session_state.pose_files={}
if 'ext_predictions' not in st.session_state:st.session_state.ext_predictions=pd.DataFrame()
if 'qsar_predictions' not in st.session_state:st.session_state.qsar_predictions=pd.DataFrame()
if 'profile' not in st.session_state:st.session_state.profile={}
if 'protein_text' not in st.session_state:st.session_state.protein_text=''
if 'protein_id' not in st.session_state:st.session_state.protein_id=''
if 'receptor_pdbqt' not in st.session_state:st.session_state.receptor_pdbqt=b''
if 'dock_log' not in st.session_state:st.session_state.dock_log=''
if 'pk_records' not in st.session_state:st.session_state.pk_records=pd.DataFrame(columns=PK_COLUMNS)
if 'pk_mode_metadata' not in st.session_state:st.session_state.pk_mode_metadata={}

def reset_molecules(df):
    good,issues=standardize_input(df)
    if len(good)<1:return ['No valid molecules were retained.']+issues
    # Preserve previously cited PK sets only for molecules whose names AND
    # canonical SMILES are unchanged; never remap PK claims to a new structure.
    previous=st.session_state.molecules
    if not previous.empty:
        stable=set(map(tuple, previous[['Name','SMILES']].merge(
            good[['Name','SMILES']],on=['Name','SMILES'])[['Name','SMILES']].to_numpy()))
        preserve_names={name for name,_ in stable}
    else:
        preserve_names=set()
    existing_pk=st.session_state.pk_records
    st.session_state.pk_records=(existing_pk[existing_pk.Name.isin(preserve_names)].copy()
                                 if not existing_pk.empty else pd.DataFrame(columns=PK_COLUMNS))
    st.session_state.molecules=good
    st.session_state.edit_version+=1
    st.session_state.dock_results=pd.DataFrame()
    st.session_state.pose_files={}
    st.session_state.qsar_predictions=pd.DataFrame()
    st.session_state.pk_mode_metadata={}
    st.session_state.pop('pk_target',None)
    st.session_state.selected_candidates=[]
    return issues

library=st.session_state.molecules
desc=calc_descriptors(library)

with st.sidebar:
    if LOGO_PATH.exists():
        st.image(str(LOGO_PATH),use_container_width=True)
    st.markdown('### DRUGDESIGN STUDIO')
    st.caption('Computational Drug Design · Health Sciences')
    st.caption(APP_AUTHOR)
    st.divider()
    st.markdown('**Individual research project**')
    student=st.text_input('Student name',value=st.session_state.get('student',''),key='student')
    sid=st.text_input('Project code (optional)',value=st.session_state.get('project_code',''),key='project_code')
    st.caption('Your input remains in this browser session until you download the project ZIP. No accounts or database are used.')
    st.divider()
    st.metric('Valid molecules',len(library))
    st.metric('Docked successfully',int((st.session_state.dock_results.get('Status',pd.Series(dtype=str))=='OK').sum()))
    st.caption('Workflow: structure → descriptors → docking → evidence → PK → decision')
    st.divider()
    st.markdown('**Model limitations**')
    st.caption('RDKit descriptors are not ADMET predictions. Vina scores are not measured affinities. PK profiles use hypothetical values unless independently supported.')

head_left,head_right=st.columns([1.9,1],gap='large')
with head_left:
    st.title('DrugDesign Studio')
    st.markdown('**A modular, evidence-based platform for individual in silico drug-design projects.**  '
                'Choose molecules and any suitable protein target; the AChE–donepezil final assignment is one example.')
    st.caption(APP_AUTHOR)
with head_right:
    if LOGO_PATH.exists():
        st.image(str(LOGO_PATH),use_container_width=True)
st.info('**Evidence hierarchy:** measured data ≠ model predictions ≠ computed descriptors ≠ heuristic rules. '
        'A good research report explains both the results and their uncertainties.',icon='🔬')

tabs=st.tabs(['01  Molecular library','02  Protein & docking','03  Molecular evidence',
              '04  Pharmacokinetics','05  Candidate decision','06  Export & submission'])

with tabs[0]:
    st.subheader('Build your individual candidate library')
    st.write('Enter a reference compound plus your own variants. Each SMILES is checked, canonicalised and deduplicated. '
             'Use the provided structural edits as ideas, then justify your choices chemically.')
    left,right=st.columns([1.55,1],gap='large')
    with left:
        changed=st.data_editor(library,num_rows='dynamic',hide_index=True,use_container_width=True,
                               key=f'library_edit_{st.session_state.edit_version}',
                               column_config={'Name':st.column_config.TextColumn('Molecule name'),
                                              'SMILES':st.column_config.TextColumn('SMILES',width='large')})
        if st.button('Validate and save molecule table',type='primary'):
            errors=reset_molecules(changed)
            if errors:st.warning('Validation: '+' | '.join(errors[:8]))
            else:st.success('Molecular library saved; dependent docking results reset.')
            st.rerun()
        st.download_button('Download candidate library CSV',library.to_csv(index=False).encode(),
                           file_name='candidate_library.csv',mime='text/csv')
        st.markdown('**Lookup a molecule by name (PubChem)**')
        pname=st.text_input('PubChem compound name',value='',placeholder='e.g. donepezil, aspirin, ibuprofen')
        if st.button('Find structure in PubChem') and pname.strip():
            try:
                url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/'+quote(pname.strip(),safe='')+'/property/SMILES/JSON'
                answer=requests.get(url,timeout=12,headers={'User-Agent':'DrugDesignStudio/1.0 teaching'})
                answer.raise_for_status()
                values=answer.json()['PropertyTable']['Properties'][0]
                smi=values.get('SMILES') or values.get('IsomericSMILES')
                if not smi:raise ValueError('PubChem returned no SMILES for this entry.')
                new=pd.DataFrame([{'Name':pname.strip()+' (PubChem)','SMILES':smi}])
                issues=reset_molecules(pd.concat([library,new],ignore_index=True))
                if issues:st.warning(' | '.join(issues[:6]))
                else:st.success('PubChem compound loaded; verify form, protonation and stereochemistry.')
                st.rerun()
            except Exception as exc:st.error('PubChem lookup failed: '+str(exc))
        uploaded=st.file_uploader('Or import Name,SMILES CSV',type=['csv'],key='mol_upload')
        if uploaded is not None and st.button('Replace library with uploaded CSV'):
            try:
                x=pd.read_csv(uploaded)
                errors=reset_molecules(x)
                if errors:st.warning(' | '.join(errors[:8]))
                else:st.success('Library imported.')
                st.rerun()
            except Exception as exc:st.error(str(exc))
    with right:
        st.markdown('#### Propose chemical variants')
        seedname=st.selectbox('Parent molecule',library.Name.tolist(),key='seed_name')
        seed_smi=library.loc[library.Name==seedname,'SMILES'].iloc[0]
        mods=st.multiselect('Simple structural modifications',
          ['O-methyl to OH','O-methyl to O-ethyl','Aromatic C-H to C-F','Aromatic C-H to C-CH3'],
          default=['O-methyl to OH','O-methyl to O-ethyl','Aromatic C-H to C-F'],key='edits')
        if st.button('Generate and preview analogues'):
            st.session_state.generated=generate_analogues(seed_smi,mods,max_new=25)
        if st.button('BRICS fragment recombination (optional)'):
            st.session_state.generated=brics_candidates(library.SMILES.tolist(),limit=20)
        gen=st.session_state.get('generated',pd.DataFrame())
        if not gen.empty:
            st.dataframe(gen,hide_index=True,use_container_width=True,height=160)
            names=st.multiselect('Add these structures',gen['Name'].tolist(),key='select_gen')
            if st.button('Add selected analogues') and names:
                add=gen[gen.Name.isin(names)][['Name','SMILES']].copy()
                if seedname!='Donepezil (reference)': add['Name']=add['Name']+' from '+seedname[:12]
                issues=reset_molecules(pd.concat([library,add],ignore_index=True))
                if issues:st.warning(' | '.join(issues[:6]))
                st.rerun()
        st.caption('These rule-based changes are not a trained generative AI model and do not establish synthetic feasibility.')
    if len(library)>0:
        st.markdown('#### Chemical structures')
        st.image(molecule_grid_png(library),use_container_width=True)
        if len(library)>1:
            st.caption('A structural analogue may change solubility, protonation, selectivity and metabolic stability simultaneously.')

with tabs[1]:
    st.subheader('Select the protein target and run real AutoDock Vina')
    st.write('Choose a reference PDB entry or upload a PDB file. For docking, a rigid-receptor PDBQT file '
             'must be prepared and chemically checked. The selected native ligand helps define the search box.')
    src=st.radio('Protein source',['RCSB preset','Any RCSB PDB ID','Upload PDB file'],horizontal=True)
    c1,c2=st.columns([1,1])
    with c1:
        pid=''
        if src=='RCSB preset':
            preset=st.selectbox('Reference complexes',list(PRESETS))
            pid=PRESETS[preset][0]
            st.caption(f'RCSB accession: {pid}')
        elif src=='Any RCSB PDB ID': pid=st.text_input('RCSB PDB ID',value='4EY7',max_chars=4)
        else:
            up=st.file_uploader('Upload protein PDB (max 8 MB)',type='pdb',key='protein_upload')
        if src in ['RCSB preset','Any RCSB PDB ID']:
            if st.button('Download protein structure from RCSB',type='primary'):
                try:
                    with st.spinner('Fetching public protein structure…'):
                        txt=fetch_pdb(pid)
                    st.session_state.protein_text=txt;st.session_state.protein_id=pid.upper()
                    st.session_state.receptor_pdbqt=b'';st.session_state.dock_results=pd.DataFrame()
                    st.session_state.pose_files={}
                    st.success(f'Loaded {pid.upper()} · {len(txt):,} characters')
                except Exception as exc: st.error(f'RCSB download failed: {exc}')
        elif up is not None and st.button('Use uploaded PDB'):
            if up.size>8*1024*1024:st.error('PDB file too large.')
            else:
                txt=up.getvalue().decode('utf-8',errors='replace')
                if 'ATOM  ' not in txt:st.error('File does not contain a PDB protein ATOM record.')
                else:
                    st.session_state.protein_text=txt;st.session_state.protein_id=up.name
                    st.session_state.receptor_pdbqt=b'';st.session_state.dock_results=pd.DataFrame()
                    st.session_state.pose_files={}
                    st.success('Uploaded PDB loaded.')
    with c2:
        st.markdown('**Docking engine status**')
        status=check_docking_backend()
        st.dataframe(pd.DataFrame([{'Component':k,'Status':v} for k,v in status.items()]),
                     hide_index=True,use_container_width=True)
        st.caption('Docking is available only when Vina and Meeko are installed. Otherwise, other scientific modules remain fully usable.')
        st.markdown('[RCSB Protein Data Bank](https://www.rcsb.org/) · [AutoDock Vina](https://autodock-vina.readthedocs.io/)')
    pdb=st.session_state.protein_text
    if pdb:
        st.success(f'Current protein structure: {st.session_state.protein_id}')
        chains=pdb_chains(pdb)
        if not chains:
            st.error('No valid protein chains found.');st.stop()
        ch=st.selectbox('Protein chain for rigid receptor',chains,key='chain')
        ligands=pdb_ligands(pdb,ch)
        if not ligands:
            st.warning('No candidate co-crystal ligand detected for this chain. Specify box coordinates manually.')
        lig_labels=['Manual box']+[e['Label'] for e in ligands]
        ligand_choice=st.selectbox('Reference ligand for box centre',lig_labels)
        selected_lig=next((x for x in ligands if x['Label']==ligand_choice),None)
        center=selected_lig['center'] if selected_lig else [0.0,0.0,0.0]
        proposed=selected_lig['dimensions'] if selected_lig else [22.,22.,22.]
        b1,b2,b3=st.columns(3)
        center=[b1.number_input('Centre X (Å)',value=float(center[0]),step=1.0),
                b2.number_input('Centre Y (Å)',value=float(center[1]),step=1.0),
                b3.number_input('Centre Z (Å)',value=float(center[2]),step=1.0)]
        z1,z2,z3=st.columns(3)
        size=[z1.number_input('Box X size (Å)',min_value=8.0,max_value=42.0,value=float(np.clip(proposed[0],14,32)),step=1.0),
              z2.number_input('Box Y size (Å)',min_value=8.0,max_value=42.0,value=float(np.clip(proposed[1],14,32)),step=1.0),
              z3.number_input('Box Z size (Å)',min_value=8.0,max_value=42.0,value=float(np.clip(proposed[2],14,32)),step=1.0)]
        st.caption('Box geometry is in Ångströms. Confirm the pocket and co-crystallised ligand before running any docking.')
        altloc_choices = selected_alternate_locations(pdb, ch)
        if altloc_choices:
            selected_summary = ', '.join(
                f"{residue} → {info['selected']} ({'/'.join(info['available'])})"
                for residue, info in sorted(altloc_choices.items())
            )
            st.info('**Alternate protein conformations detected:** '+selected_summary+
                    '. The preparation keeps altloc A where present, otherwise the '
                    'highest-occupancy conformer; it preserves shared atoms and does not '
                    'delete entire residues. Verify the choices before interpreting docking.')
        with st.expander('Protein preparation and chemistry warnings',expanded=False):
            st.write('Meeko will parameterise one protein chain; waters, cofactors, metal ions, alternate conformers '
                     'and native ligands are not included in this standard receptor. Examine their role scientifically. '
                     'A protein lacking essential atoms or having unusual residues may not be suitable.')
            delete_bad=st.checkbox('Allow Meeko to delete residues it cannot parameterise (advanced; may invalidate the target)',value=False)
        a,b=st.columns(2)
        with a:
            if st.button('Prepare receptor automatically with Meeko'):
                try:
                    with st.spinner('Preparing receptor; validating chemistry…'):
                        with tempfile.TemporaryDirectory() as td:
                            out,log=prepare_receptor(pdb,ch,Path(td),allow_delete_bad=delete_bad)
                            st.session_state.receptor_pdbqt=out.read_bytes()
                            st.session_state.rec_prep_log=log
                    st.success('Receptor PDBQT generated. Review preparation assumptions before use.')
                except Exception as exc:st.error(str(exc))
        with b:
            external=st.file_uploader('Or provide a pre-prepared receptor PDBQT',type=['pdbqt'],key='receptor_upload')
            if external is not None and st.button('Use prepared receptor PDBQT'):
                buf=external.getvalue()
                if buf and len(buf)<8*1024*1024 and ('ATOM' in buf.decode('utf-8',errors='ignore')):
                    st.session_state.receptor_pdbqt=buf;st.success('PDBQT loaded; quality is the uploader’s responsibility.')
                else: st.error('Invalid or excessively large PDBQT file.')
        if st.session_state.receptor_pdbqt:
            st.download_button('Download prepared receptor PDBQT',st.session_state.receptor_pdbqt,
                               file_name='receptor.pdbqt',mime='text/plain')
        if st.session_state.get('rec_prep_log'):
            with st.expander('Meeko preparation log'):
                st.code(st.session_state.rec_prep_log[-3500:])
        st.divider()
        st.markdown('#### Dock the ligand library')
        st.caption('Only real calculations are reported. This classroom engine is noncovalent docking with a rigid receptor.')
        selected=st.multiselect('Ligands (maximum 12 per batch)',library.Name.tolist(),
                                default=library.Name.tolist()[:min(5,len(library))],key='dock_selection')
        da,db,dc=st.columns(3)
        ex=da.slider('Exhaustiveness',4,24,8,4)
        seed=db.number_input('Fixed random seed',min_value=1,max_value=9999999,value=2026)
        per=dc.selectbox('Max seconds per ligand',[60,120,180],index=1)
        if st.button('Run AutoDock Vina (real calculations)',type='primary',disabled=not(bool(st.session_state.receptor_pdbqt) and len(selected)>0 and len(selected)<=12)):
            df=library[library.Name.isin(selected)]
            with st.spinner('Docking; each ligand is handled in a time-limited subprocess…'):
                try:
                    out,poses,logs=run_vina_batch(st.session_state.receptor_pdbqt,df,center,size,int(ex),int(seed),int(per))
                    st.session_state.dock_results=out;st.session_state.pose_files=poses
                    st.session_state.dock_log=logs
                    st.session_state.dock_context={'Protein':st.session_state.protein_id,'Chain':ch,'Reference ligand':ligand_choice,
                        'Center (A)':center,'Size (A)':size,'Vina seed':seed,'Exhaustiveness':ex,
                        'Auto-redocking validated':False}
                    st.success(f'Completed {sum(out.Status=="OK")} / {len(out)} ligands. Inspect failures and preparation logs.')
                except Exception as exc:st.error(f'Docking failed: {exc}')
    else:
        st.caption('Load a protein to activate receptor preparation and docking. The rest of the app works without it.')
    dr=st.session_state.dock_results
    if not dr.empty:
        st.markdown('#### Docking results')
        st.dataframe(dr,hide_index=True,use_container_width=True)
        st.download_button('Download docking results CSV',dr.to_csv(index=False).encode(),
                           file_name='docking_results.csv',mime='text/csv')
        st.warning('**Docking control:** no automatic crystallographic redocking/RMSD validation is claimed. '
                   'For a defensible assignment, compare a correctly mapped experimental ligand pose externally '
                   'and report the limitations of flexible binding sites and protonation.')
        if st.session_state.pose_files:
            posed=st.selectbox('Inspect exported ligand pose',list(st.session_state.pose_files),key='inspect_pose')
            st.download_button('Download this ligand pose (PDBQT)',st.session_state.pose_files[posed],
                               file_name='pose_'+''.join(k if k.isalnum() else '_' for k in posed)[:40]+'.pdbqt',mime='text/plain')
            if st.session_state.protein_text:
                ct=pdbqt_contacts(st.session_state.pose_files[posed],st.session_state.protein_text,st.session_state.get('chain','A'))
                st.write('**Nearest residues (distance-based contact screening):**')
                st.dataframe(ct.head(20),hide_index=True,use_container_width=True)
                st.caption('Close atomic contacts are not automatically hydrogen bonds or favorable energetic interactions.')
                try:
                    pocket_fig=pocket_3d_figure(st.session_state.pose_files[posed],st.session_state.protein_text,
                                                st.session_state.get('chain','A'))
                    st.plotly_chart(pocket_fig,use_container_width=True)
                    st.download_button('Download interactive 3D pocket figure (HTML)',
                                       pocket_fig.to_html(include_plotlyjs='cdn').encode('utf-8'),
                                       file_name='binding_pocket_3d.html',mime='text/html')
                except Exception as exc:
                    st.warning('3D pocket view could not be generated: '+str(exc))
        with st.expander('Vina execution log'):
            st.code(st.session_state.dock_log[-7000:])

with tabs[2]:
    st.subheader('Molecular properties, drug-likeness and external ADMET evidence')
    if desc.empty:st.warning('Create valid molecules first.')
    else:
        st.dataframe(desc.drop(columns=['SMILES']),hide_index=True,use_container_width=True)
        st.download_button('Download descriptor table CSV',desc.to_csv(index=False).encode(),
                           file_name='descriptors.csv',mime='text/csv')
        c1,c2=st.columns(2)
        with c1:
            fig=px.scatter(desc,x='cLogP (RDKit)',y='TPSA (A2)',size='MW (g/mol)',hover_name='Name',
                           color='QED',color_continuous_scale=['#d0e8ec','#0d7180'],title='Polarity vs lipophilicity')
            fig.update_layout(template='plotly_white',height=390,coloraxis_colorbar_title='QED')
            st.plotly_chart(fig,use_container_width=True)
        with c2:
            plot=px.bar(desc,x='Name',y='QED',color='Lipinski flags',title='QED and rule-of-five flags',
                        color_continuous_scale=['#0f7b8c','#db8c52'])
            plot.update_layout(template='plotly_white',height=390,xaxis_tickangle=-30)
            st.plotly_chart(plot,use_container_width=True)
        st.markdown('<div class="cardline"><b>Interpretation:</b> cLogP is an RDKit calculated partitioning descriptor; '
                    'QED is a desirability heuristic, not efficacy or safety. Lipinski rules are screening heuristics, '
                    'not validated ADMET endpoints. Molecular structure and protonation matter.</div>',unsafe_allow_html=True)
    st.markdown('#### Optional: import independent QSAR/ADMET model outputs')
    st.write('If you used a separately documented predictor, upload its results. '
             'The app will not invent clearance, bioavailability, toxicity or potency from molecular descriptors.')
    ex_pred=pd.DataFrame(columns=['Name','Endpoint','Prediction','Units','Model','InDomain','Uncertainty'])
    st.download_button('Download required prediction CSV template',ex_pred.to_csv(index=False).encode(),
                       file_name='external_predictions_template.csv',mime='text/csv')
    u=st.file_uploader('Import external predictions CSV',type='csv',key='prediction_file')
    if u is not None and st.button('Validate and import endpoint predictions'):
        try:
            x=pd.read_csv(u)
            if not {'Name','Endpoint','Prediction','Units','Model','InDomain'}.issubset(x.columns):
                raise ValueError('Missing required Name,Endpoint,Prediction,Units,Model,InDomain columns.')
            if x['Model'].isna().any() or x['Units'].isna().any():
                raise ValueError('All imported predictions must specify model provenance and units.')
            if len(x)>300:raise ValueError('Maximum 300 prediction rows.')
            st.session_state.ext_predictions=x;st.success('External model data imported, explicitly labelled as predictions.')
        except Exception as exc:st.error(str(exc))
    if not st.session_state.ext_predictions.empty:
        st.dataframe(st.session_state.ext_predictions,hide_index=True,use_container_width=True)
    with st.expander('Optional: train an exploratory QSAR/QSPR model from YOUR measured dataset',expanded=False):
        st.write('Upload a properly documented set of ≥40 compounds with SMILES and measured numeric Value. '
                 'Model fitting, descriptor generation, scaffold-based separation where possible, test metrics and '
                 'similarity screening are automated. **Never train on the five molecules in your final candidate library.**')
        empty=pd.DataFrame(columns=['SMILES','Value'])
        st.download_button('Download measurement dataset template',empty.to_csv(index=False).encode(),
                           file_name='measured_training_data_template.csv')
        mdl=st.file_uploader('CSV with SMILES and Value columns (measured endpoint)',type=['csv'],key='measured_data')
        endpoint=st.text_input('Measured endpoint (e.g. pIC50, experimental logP)',value='Measured endpoint')
        units=st.text_input('Endpoint units (e.g. dimensionless pIC50)',value='')
        provenance=st.text_input('Experimental dataset provenance / DOI / URL (mandatory)',value='')
        if st.button('Train and evaluate local QSAR/QSPR model'):
            if mdl is None or not provenance.strip() or not units.strip():
                st.error('Please provide a measured dataset, units and its source.')
            else:
                try:
                    with st.spinner('Training a reproducible exploratory model…'):
                        training=pd.read_csv(mdl)
                        metrics,preds,tst=train_user_qsar(training,library,endpoint,units,seed=2026)
                    st.session_state.qsar_predictions=preds
                    st.session_state.qsar_test=tst
                    st.session_state.qsar_metrics={**metrics,'Source':provenance}
                    st.success('Model fitted and evaluated on held-out examples. Check applicability!')
                except Exception as exc:st.error(str(exc))
        if st.session_state.get('qsar_metrics'):
            st.json(st.session_state.qsar_metrics)
            predt=st.session_state.qsar_predictions
            st.dataframe(predt,hide_index=True,use_container_width=True)
            testt=st.session_state.qsar_test
            fig=px.scatter(testt,x='Actual',y='Predicted',title='Held-out test: observed vs predicted')
            fig.update_layout(template='plotly_white',height=330)
            st.plotly_chart(fig,use_container_width=True)
            st.caption('Nearest-neighbour similarity ≥0.35 is only a provisional coverage flag, NOT a validated '
                       'applicability domain. RF performance does not prove a mechanistic relation or clinical utility.')
    st.markdown('#### Evidence-status matrix')
    pieces=[x for x in [st.session_state.ext_predictions,st.session_state.qsar_predictions] if not x.empty]
    allpred=pd.concat(pieces,ignore_index=True) if pieces else pd.DataFrame()
    st.dataframe(evidence_table(desc,st.session_state.dock_results,allpred),hide_index=True,use_container_width=True)

with tabs[3]:
    st.subheader('Pharmacokinetics · teaching and molecule-specific evidence')
    st.write('Single oral dose, one-compartment model with first-order absorption and elimination. '
             '**No PK parameter is inferred from RDKit descriptors, QED or Vina scores.**')
    mode = st.radio('PK study mode',
        ['Teaching · hypothetical sensitivity', 'Molecule-specific · documented parameters'],
        key='pk_study_mode', horizontal=True)
    st.caption('Dose is a scenario input, not a molecular descriptor. Literature/model parameters must '
               'correspond to a consistent formulation, population and route. Apparent CL/F and V/F '
               'must NOT be entered as absolute CL and V while simultaneously applying F.')

    if mode.startswith('Teaching'):
        a,b,c,d,e=st.columns(5)
        dose=a.number_input('Dose D (mg)',min_value=.1,max_value=3000.,value=50.,step=10.,key='pk_demo_dose')
        F=b.number_input('Bioavailability F',min_value=.01,max_value=1.,value=.60,step=.05,key='pk_demo_F')
        ka=c.number_input('Absorption ka (h⁻¹)',min_value=.01,max_value=10.,value=1.,step=.1,key='pk_demo_ka')
        cl=d.number_input('Clearance CL (L/h)',min_value=.01,max_value=400.,value=5.,step=1.,key='pk_demo_cl')
        vol=e.number_input('Volume V (L)',min_value=.1,max_value=1000.,value=40.,step=5.,key='pk_demo_V')
        times,summary=pk_sensitivity(dose,F,ka,cl,vol,t_end=72)
        st.session_state.pk_times=times;st.session_state.pk_summary=summary
        st.session_state.pk_mode_metadata={
            'Mode':'Teaching / hypothetical sensitivity',
            'Parameter provenance':'All parameters assumed for teaching, not compound-specific',
            'Dose_mg':dose,'F':F,'ka_h-1':ka,'CL_L_h':cl,'V_L':vol,
            'Model':'Single oral dose; one compartment; first-order absorption and elimination'
        }
        chart=px.line(times,x='Time (h)',y='Concentration (mg/L)',color='Scenario',
                color_discrete_map={'Base':'#0e6980','CL +50%':'#dc8b54','F -25%':'#54718a'},
                title='Hypothetical plasma concentration · sensitivity scenarios')
        chart.update_layout(template='plotly_white',height=420)
        st.plotly_chart(chart,use_container_width=True)
        st.dataframe(summary.round(4),hide_index=True,use_container_width=True)
        f1,f2=st.columns(2)
        f1.download_button('Download simulated PK curves',times.to_csv(index=False).encode(),file_name='pk_curves.csv')
        f2.download_button('Download PK summary',summary.to_csv(index=False).encode(),file_name='pk_summary.csv')
        st.info('Teaching calculation: raising CL by 50% decreases AUC∞ by one-third; '
                'lowering F by 25% decreases AUC∞ by 25%. Neither scenario is attributed to a molecule.')
    else:
        st.info('**Molecule-specific does not mean predicted from molecular structure.** '
                'Choose a compound and enter published parameters, documented model outputs, '
                'or explicitly labelled hypothetical assumptions. Nothing is autofilled as real PK evidence.')
        st.markdown('#### 1 · Register a PK parameter set')
        choices=library.Name.tolist()
        selected_name=st.selectbox('Molecule from your current library',choices,key='pk_target')
        existing=st.session_state.pk_records
        matches=existing[existing['Name']==selected_name] if not existing.empty else pd.DataFrame()
        prior=matches.iloc[0].to_dict() if not matches.empty else {}
        st.caption('All quantities refer to a single oral dose and one-compartment approximation. '
                   'The evidence classification applies to the parameters as a set; '
                   'use Mixed when different parameters have different sources.')
        with st.form('pk_evidence_form'):
            evidence=st.selectbox('Evidence level for F, ka, CL and V',PK_EVIDENCE_LEVELS,
                    index=PK_EVIDENCE_LEVELS.index(prior['Evidence']) if prior else 0)
            cols=st.columns(5)
            numeric_specs=[
                ('Dose_mg','Dose (mg)',0.0,3000.0,10.0),
                ('F','Bioavailability F',0.0,1.0,0.05),
                ('ka_h-1','ka (h⁻¹)',0.0,10.0,0.1),
                ('CL_L_h','CL (L/h)',0.0,400.0,1.0),
                ('V_L','V (L)',0.0,1000.0,5.0),
            ]
            numbers={}
            for i,(field,title,low,high,step) in enumerate(numeric_specs):
                numbers[field]=cols[i].number_input(title,min_value=low,max_value=high,
                    value=float(prior[field]) if prior else None,step=step,
                    placeholder='Required',format='%.4f')
            source=st.text_input('Citable source / DOI / model name (required unless hypothetical)',
                value=str(prior.get('Source','')),placeholder='DOI, URL, article or documented prediction model')
            applicability=st.text_area('Parameter provenance, applicability, formulation, population and assumptions',
                value=str(prior.get('Applicability_notes','')),height=100,
                placeholder='For a Mixed set, identify the source and uncertainty of F, ka, CL and V separately.')
            submitted=st.form_submit_button('Validate and save molecule-specific parameters',type='primary')
        if submitted:
            try:
                fresh=pd.DataFrame([{**{'Name':selected_name},**numbers,
                                    'Evidence':evidence,'Source':source,'Applicability_notes':applicability}])
                fresh=validate_pk_table(fresh,choices)
                remaining=existing[existing['Name']!=selected_name] if not existing.empty else existing
                st.session_state.pk_records=validate_pk_table(pd.concat([remaining,fresh],ignore_index=True),choices)
                st.success('Saved with evidence classification and provenance. No PK parameter was inferred automatically.')
            except Exception as exc:
                st.error('Not saved: '+str(exc))
        c_example,c_remove=st.columns([1.2,1.2])
        if c_example.button('Add explicit hypothetical teaching scenario for this molecule'):
            try:
                demo=pd.DataFrame([illustrative_pk_row(selected_name)])
                rest=st.session_state.pk_records
                rest=rest[rest['Name']!=selected_name] if not rest.empty else rest
                st.session_state.pk_records=validate_pk_table(pd.concat([rest,demo],ignore_index=True),choices)
                st.warning('Illustrative values saved, NOT measured or predicted for '+selected_name+'.')
            except Exception as exc:st.error(str(exc))
        if c_remove.button('Remove this molecule’s saved PK profile'):
            t=st.session_state.pk_records
            st.session_state.pk_records=t[t['Name']!=selected_name].copy()
            st.info('Profile removed. No other molecular data were changed.')

        st.markdown('#### 2 · Optional: import parameter sets from a CSV')
        st.write('The CSV must contain one row per molecule. Names must match the molecular library exactly. '
                 'Source and applicability are mandatory for documented model/mixed evidence.')
        st.download_button('Download molecule-specific PK CSV template',
            pd.DataFrame(columns=PK_COLUMNS).to_csv(index=False).encode(),
            file_name='pk_molecule_parameters_template.csv',mime='text/csv')
        incoming=st.file_uploader('Choose PK parameter CSV',type=['csv'],key='pk_uploaded_csv')
        if incoming is not None and st.button('Validate and REPLACE all saved PK parameter sets'):
            try:
                candidate=pd.read_csv(incoming)
                validated=validate_pk_table(candidate,choices)
                st.session_state.pk_records=validated
                st.success(f'Imported {len(validated)} traceable PK parameter sets.')
            except Exception as exc:st.error('Import rejected; previous data preserved: '+str(exc))

        st.markdown('#### 3 · Compare the available compound profiles')
        st.session_state.pk_times=pd.DataFrame()
        st.session_state.pk_summary=pd.DataFrame()
        registered=st.session_state.pk_records
        if registered.empty:
            st.warning('No molecule-specific parameter sets yet. Enter at least one fully documented '
                       'set or explicitly add a hypothetical teaching scenario above.')
            st.session_state.pk_molecule_curves=pd.DataFrame()
            st.session_state.pk_molecule_summary=pd.DataFrame()
            st.session_state.pk_mode_metadata={'Mode':'Molecule-specific','Parameter sets':0}
        else:
            st.dataframe(registered,hide_index=True,use_container_width=True)
            t_end=st.slider('Simulation horizon (hours)',12,168,72,12,key='pk_evidence_horizon')
            try:
                curves,summary=compare_pk_profiles(registered,choices,t_end=float(t_end))
                st.session_state.pk_molecule_curves=curves
                st.session_state.pk_molecule_summary=summary
                st.session_state.pk_mode_metadata={
                    'Mode':'Molecule-specific documented/assumed parameter sets',
                    'Parameter sets':int(len(registered)),
                    'Evidence levels':registered[['Name','Evidence','Source','Applicability_notes']].to_dict('records'),
                    'Model':'Single oral dose; one compartment; first-order absorption and elimination',
                    'Time horizon (h)':t_end,
                }
                fig=px.line(curves,x='Time (h)',y='Concentration (mg/L)',color='Name',
                            line_dash='Evidence',title='Per-molecule oral PK scenarios · evidence-labelled inputs',
                            color_discrete_sequence=['#0f7b8c','#dc8b54','#5c7996','#798965','#996ab7'])
                fig.update_layout(template='plotly_white',height=450,
                        legend=dict(orientation='h',y=-.3))
                st.plotly_chart(fig,use_container_width=True)
                view_cols=['Name','Evidence','Dose_mg','F','ka_h-1','CL_L_h','V_L',
                        'AUC infinity (mg*h/L)','Cmax (mg/L)','Tmax (h)','t1/2 (h)','Source']
                st.dataframe(summary[view_cols].round(4),hide_index=True,use_container_width=True)
                a,b,c=st.columns(3)
                a.download_button('Download PK curves CSV',curves.to_csv(index=False).encode(),
                                  file_name='pk_molecule_curves.csv')
                b.download_button('Download PK summary CSV',summary.to_csv(index=False).encode(),
                                  file_name='pk_molecule_summary.csv')
                c.download_button('Download parameters/provenance CSV',registered.to_csv(index=False).encode(),
                                  file_name='pk_parameter_provenance.csv')
                if registered['Dose_mg'].nunique()>1:
                    st.warning('The doses differ. Direct comparisons of Cmax or AUC now combine dose and '
                               'molecule/parameter effects; compare like-for-like doses where scientifically appropriate.')
                if (registered['Evidence']=='Hypothetical (illustrative scenario)').any():
                    st.warning('One or more curves use hypothetical parameters. Similar curves or different '
                               'outcomes do not establish genuine pharmacokinetic differences between those compounds.')
            except Exception as exc:
                st.error('PK comparison failed: '+str(exc))
                st.session_state.pk_molecule_curves=pd.DataFrame()
                st.session_state.pk_molecule_summary=pd.DataFrame()
    st.markdown('**Model:** C(t) = (F·D·ka)/(V·(ka − ke)) · [exp(−ke·t) − exp(−ka·t)] with ke = CL/V; '
                'the continuous limit is used if ka = ke. AUC∞ = F·D/CL, t½ = ln(2)·V/CL.')
    st.caption('Single-dose linear oral model. No first-pass mechanism, saturable clearance, metabolites, '
               'absorption lag, multi-compartment behaviour, repeated dosing, or patient-specific inference. '
               'This module is a comparative research teaching tool, not a clinical dosing tool.')

with tabs[4]:
    st.subheader('Multiobjective comparison and an evidence-based decision')
    st.write('A Pareto-efficient molecule has no other candidate that is at least as good in all '
             'selected objectives and strictly better in at least one. This is a prioritisation tool, not a proof of efficacy.')
    if len(desc)<2:
        st.warning('Add at least two molecules to compare candidates.')
    else:
        t=desc.copy()
        t['Distance cLogP to 2.5']=abs(t['cLogP (RDKit)']-2.5)
        t['Distance TPSA to 70']=abs(t['TPSA (A2)']-70)
        t['Distance MW to 380']=abs(t['MW (g/mol)']-380)
        dd=st.session_state.dock_results
        if not dd.empty and (dd.Status=='OK').any():
            t=t.merge(dd[['Name','Vina score (kcal/mol)']],on='Name',how='left')
        opts={'QED (maximize)':('QED',False),'Rule-of-five flags (minimize)':('Lipinski flags',True),
              'Distance to target cLogP 2.5 (minimize)':('Distance cLogP to 2.5',True),
              'Distance to target TPSA 70 (minimize)':('Distance TPSA to 70',True),
              'Distance to target MW 380 (minimize)':('Distance MW to 380',True)}
        if 'Vina score (kcal/mol)' in t.columns:
            opts['Real Vina score (minimize; only successfully docked)']=('Vina score (kcal/mol)',True)
        keys=st.multiselect('Choose 2–3 transparent objectives',list(opts),
            default=['QED (maximize)','Distance to target cLogP 2.5 (minimize)'],max_selections=3)
        if len(keys)<2:st.warning('Choose at least two objectives for a Pareto comparison.')
        else:
            cols=[opts[k][0] for k in keys];direction=[opts[k][1] for k in keys]
            t['Pareto efficient']=pareto_mask(t[cols].to_numpy(dtype=float),direction)
            display_cols=['Name',*cols,'Pareto efficient']
            st.dataframe(t[display_cols],hide_index=True,use_container_width=True)
            fig=px.scatter(t,x=cols[0],y=cols[1],color='Pareto efficient',hover_name='Name',
                color_discrete_map={True:'#0f8291',False:'#b6c1ca'},title='Non-dominated candidates in selected objective space')
            fig.update_layout(template='plotly_white',height=430)
            st.plotly_chart(fig,use_container_width=True)
            st.session_state.pareto_table=t[display_cols]
            st.session_state.pareto_objectives=keys
            st.caption('If an objective contains missing docking scores, those molecules cannot be classified on this Pareto plot. '
                       'Missing evidence must not be interpreted as weak binding.')
        st.divider()
        st.markdown('#### Your final individual research decision')
        picks=st.multiselect('Select TWO candidates for experimental validation',library.Name.tolist(),
                             default=st.session_state.get('selected_candidates',[]),max_selections=2)
        st.session_state.selected_candidates=picks
        st.session_state.rationale=st.text_area('Justify the selected candidates (best and weakest evidence, trade-offs, uncertainty)',
                    value=st.session_state.get('rationale',''),height=135)
        st.session_state.rejected=st.text_area('Explain why at least one other candidate was not prioritised',
                    value=st.session_state.get('rejected',''),height=85)
        st.session_state.next_experiments=st.text_area('Name the next three decisive experiments and what each would resolve',
                    value=st.session_state.get('next_experiments',''),height=100)
        if len(picks)<2:st.warning('The assignment requires two individually justified candidates.')

with tabs[5]:
    st.subheader('Export a reproducible project package')
    st.write('Download your data, settings, molecular structures, Vina poses (where available), simulated PK '
             'results and a report outline. You still need to write your own scientific interpretation.')
    rubric=pd.DataFrame([
      ['Scientific framing and provenance',10],['Analogue design and descriptors',15],
      ['Docking setup, redocking and interactions',20],['QSAR/QSPR & ADMET evidence',15],
      ['Pharmacokinetics and interpretation',10],['Integrated decision & uncertainty',20],
      ['Presentation, reproducibility & integrity',10]],columns=['Criterion','Points'])
    st.dataframe(rubric,hide_index=True,use_container_width=True)
    st.markdown('#### Scientific controls to review')
    checks=['I verified the identity and source of every chemical and protein structure.',
            'I documented ligand/receptor preparation and experimental control limitations.',
            'I did not treat a Vina score as measured binding free energy or inhibitory potency.',
            'I distinguished calculated descriptors from evidence-based endpoint predictions.',
            'I documented PK parameter provenance and clearly labelled hypothetical scenarios.',
            'I discussed missing or out-of-domain predictions and competing objectives.',
            'I can explain my selected candidates without relying solely on one numerical score.']
    for i,check in enumerate(checks):st.checkbox(check,key=f'check_{i}')
    methodology={
        'App':'DrugDesign Studio 1.0', 'Student':st.session_state.student,
        'Project code':st.session_state.project_code, 'Protein':st.session_state.protein_id,
        'Docking':st.session_state.get('dock_context',{}),
        'Pareto objectives':st.session_state.get('pareto_objectives',[]),
        'Molecules':int(len(library)),
        'PK evidence/methodology':st.session_state.get('pk_mode_metadata',{}),
        'Local QSAR model metadata':st.session_state.get('qsar_metrics',{}),
        'Scientific limitations':['Vina needs independent redocking validation; no automatic RMSD.',
             'Rule-based descriptors are not ADMET predictions.',
             'PK curves require independent PK evidence; user-entered hypothetical parameters are not molecule-specific predictions.'],
    }
    outline=f'''# Final report · DrugDesign Studio
Student: {st.session_state.student or '[student name]'}
Protein source: {st.session_state.protein_id or '[protein PDB accession]'}

## Abstract
[Write your own concise summary.]

## 1. Biological target, reference ligand and research question
[Explain why this target matters. Cite the crystallographic complex.]

## 2. Methods and provenance
[Describe molecular changes, protein/ligand preparation, assumptions, software and docking box.]

## 3. Molecular design and computed properties
[Include structure grid, descriptor data, trade-offs, unusual or invalid candidates.]

## 4. Docking and validation
[Report real results or document backend failures. Native ligand redocking/RMSD must be validated independently.]

## 5. QSAR / ADMET evidence and uncertainty
[Distinguish model outputs, model provenance and missing endpoints from simple rules.]

## 6. Pharmacokinetics: evidence, sensitivity, and/or compound comparisons
[Identify the PK mode, parameter values, doses, experimental source or model for every compound.]
[Discuss validity, similarity of assumptions, AUC, Cmax, half-life and limits; never imply that hypothetical values are molecule-specific predictions.]

## 7. Multiobjective prioritisation
Two proposed candidates: {', '.join(st.session_state.get('selected_candidates',[])) or '[not selected]'}

### Scientific rationale
{st.session_state.get('rationale','[explain]')}

### Deprioritised compounds
{st.session_state.get('rejected','[explain]')}

### Next experiments
{st.session_state.get('next_experiments','[propose 3]')}

## 8. Limitations and conclusions
[State the strongest and weakest evidence and what cannot be concluded.]

## References / AI assistance statement
[Cite sources, code, pretrained models and any generative AI assistance.]
'''
    def package_zip():
        buf=io.BytesIO()
        with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
            z.writestr('metadata.json',json.dumps(methodology,indent=2,ensure_ascii=False,default=str))
            z.writestr('molecules.csv',library.to_csv(index=False))
            z.writestr('molecular_descriptors.csv',desc.to_csv(index=False))
            z.writestr('report_outline.md',outline)
            z.writestr('rubric.csv',rubric.to_csv(index=False))
            im=molecule_grid_png(library)
            if im:z.writestr('molecular_grid.png',im)
            dr=st.session_state.dock_results
            if not dr.empty:z.writestr('docking_results.csv',dr.to_csv(index=False))
            if st.session_state.dock_log:z.writestr('docking_log.txt',st.session_state.dock_log)
            for i,(name,bytes_) in enumerate(st.session_state.pose_files.items()):
                z.writestr(f'vina_poses/pose_{i+1:02d}.pdbqt',bytes_)
            if st.session_state.protein_text:
                z.writestr('protein_source.pdb',st.session_state.protein_text)
            if not st.session_state.ext_predictions.empty:
                z.writestr('external_model_predictions.csv',st.session_state.ext_predictions.to_csv(index=False))
            if not st.session_state.qsar_predictions.empty:
                z.writestr('student_QSAR_predictions.csv',st.session_state.qsar_predictions.to_csv(index=False))
            if st.session_state.get('qsar_metrics'):
                z.writestr('student_QSAR_validation.json',json.dumps(st.session_state.qsar_metrics,indent=2))
                z.writestr('student_QSAR_test_predictions.csv',st.session_state.qsar_test.to_csv(index=False))
            if 'pk_times' in st.session_state and not st.session_state.pk_times.empty:
                z.writestr('pk_sensitivity_curves.csv',st.session_state.pk_times.to_csv(index=False))
            if 'pk_summary' in st.session_state and not st.session_state.pk_summary.empty:
                z.writestr('pk_sensitivity_summary.csv',st.session_state.pk_summary.to_csv(index=False))
            if not st.session_state.pk_records.empty:
                z.writestr('pk_molecule_parameter_sources.csv',st.session_state.pk_records.to_csv(index=False))
            if 'pk_molecule_curves' in st.session_state and not st.session_state.pk_molecule_curves.empty:
                z.writestr('pk_molecule_curves.csv',st.session_state.pk_molecule_curves.to_csv(index=False))
            if 'pk_molecule_summary' in st.session_state and not st.session_state.pk_molecule_summary.empty:
                z.writestr('pk_molecule_summary.csv',st.session_state.pk_molecule_summary.to_csv(index=False))
            if 'pareto_table' in st.session_state:
                z.writestr('pareto_selection.csv',st.session_state.pareto_table.to_csv(index=False))
            z.writestr('READ_ME_FIRST.txt','DrugDesign Studio: reproducible data bundle. See metadata.json for settings.\n'
                'Vina results (if present) are actual scores, not validation of potency. '
                'Any omitted file indicates its calculation was not executed.\n')
        return buf.getvalue()
    st.download_button('DOWNLOAD COMPLETE PROJECT ZIP',package_zip(),file_name='DrugDesign_Studio_Project.zip',
                       mime='application/zip',type='primary')
    st.download_button('Download report outline (Markdown)',outline.encode('utf-8'),file_name='report_outline.md')
    st.caption('No reports are uploaded to an instructor automatically. Students must submit the ZIP and their written PDF separately.')

st.divider()
st.caption('DrugDesign Studio · Teaching software, not a clinical decision system · RDKit / Vina / Meeko / Streamlit · No simulated docking scores')