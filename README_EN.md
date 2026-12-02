# DRUGDESIGN STUDIO — Student quick start

**No coding needed.** Open the web address given by your instructor. Use the six tabs to build a project, then **DOWNLOAD COMPLETE PROJECT ZIP** and submit it with your own scientific report.

**Workflow:** (1) enter names/SMILES or retrieve PubChem structures → (2) select/upload a protein and define a pocket; perform Vina docking if enabled → (3) compare descriptors and authentic external ADMET evidence, optionally fit QSAR with independently measured data → (4) simulate illustrative oral PK scenarios → (5) propose two candidate molecules and explain uncertainties → (6) export.

### Assignment reference

For the proposed AChE project, use PDB **4EY7** and donepezil (E20) as reference. Create at least four unique analogues and justify their structural differences. Keep track of failed docking calculations; do not hide missing results.

### What your calculations do NOT mean

- A favorable docking score does not demonstrate drug potency, Ki or binding free energy.
- QED and Lipinski compliance are not validated ADMET predictions.
- Any PK parameters in the simulation are hypothetical, not properties of your designed molecules or a patient.
- Redocking pose RMSD needs independent validation; this app does **not** certify it.
- Pareto-efficient compounds still need experiments and reliable evidence.

### Save your work

Streamlit sessions do not automatically save results. Download your ZIP before closing the page and include your individual PDF report, data and methods in the submission. Do not upload personal patient information.

For technical installation/deployment instructions, see `README_ES.md`.