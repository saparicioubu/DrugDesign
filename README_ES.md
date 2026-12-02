# DRUGDESIGN STUDIO
## Plataforma docente Streamlit para diseño racional de fármacos

**Versión:** 1.0 · Universidad de Burgos · Máster en Ciencias de la Salud / Diseño de Fármacos

Herramienta educativa generalista: permite elegir moléculas y dianas, producir una biblioteca de análogos, calcular descriptores, realizar **docking real** si Vina y Meeko están instalados, incorporar resultados QSAR/ADMET externos, entrenar un modelo exploratorio con un conjunto experimental aportado por el usuario, simular escenarios farmacocinéticos ilustrativos, visualizar frentes de Pareto y descargar datos y un esquema de informe.

### Opción recomendada: uso online, SIN instalar nada en los ordenadores de los alumnos

**El profesor** despliega una única instancia en Streamlit Community Cloud. Los estudiantes entran desde el navegador y descargan al acabar su ZIP de proyecto. No se crea una base de datos de alumnos. Se requiere Internet para descargar estructuras del RCSB/PubChem.

1. Crear un repositorio en GitHub y subir **el contenido de esta carpeta**, con `app.py` en la raíz y `requirements.txt` (modo completo). Se recomienda un repositorio propio del profesor con código público, sin datos personales ni material confidencial.
2. Abrir https://share.streamlit.io/ (o Streamlit Community Cloud desde https://streamlit.io/cloud), entrar con GitHub y elegir **Create app / Deploy an app**.
3. Seleccionar repositorio y rama; indicar `app.py` como archivo principal. Seleccionar **Python 3.11** en opciones avanzadas si se ofrece.
4. La plataforma instalará las dependencias de `requirements.txt`, incluyendo `vina==1.2.7` y `meeko`. Si el despliegue informa de librerías nativas incompatibles, usar `requirements-lite.txt` renombrándolo a `requirements.txt` en el repositorio y proporcionar **PDBQT preparados previamente** o realizar el docking aparte. Este respaldo NO ejecuta docking.
5. Abrir la URL pública proporcionada por Streamlit; probar primero 4EY7 y la biblioteca de referencia. Entregar la URL a los alumnos. Si la instancia gratuita se satura, reducir a 1–3 ligandos por persona y distribuir turnos. Las cargas del servidor y los tiempos de docking dependen del plan y de los recursos disponibles.

**No es necesario que cada estudiante instale Python, RDKit, Vina ni AutoDockTools.**

### Instalación local (alternativa, no preferida)

Requisitos: Python **3.11/3.12** de 64 bits, conexión Internet para la instalación. En Linux o macOS:

```bash
cd DrugDesign_Studio
bash start_mac_linux.sh
```

En Windows, doble clic en `start_windows.bat`. Crea un entorno virtual y ejecuta la interfaz, **pero utiliza `requirements-lite.txt`** porque los bindings Vina pueden no estar disponibles como wheel nativo Windows. Los otros módulos sí funcionan; para docking real usar el despliegue Linux del profesor. Para iniciar manualmente:

```bash
python -m pip install -r requirements.txt  # Linux con docking
python -m streamlit run app.py
```

Al iniciarse, Streamlit muestra una dirección local, normalmente `http://localhost:8501`.

### Recorrido del alumno — seis pestañas

**01 Molecular library.** Introducir SMILES/nombres, consultar PubChem por nombre o importar `Name,SMILES`. Generar variantes por cambios estructurales sencillos o BRICS. Exportar las estructuras. Cada estudiante debe justificar sus modificaciones.

**02 Protein & docking.** Elegir 4EY7 (AChE–donepezilo), 1HVR, 1U72, 7SI9 o cualquier PDB; alternativamente subir un archivo PDB. Escoger cadena y ligando nativo; controlar centro/tamaño de la caja. Preparar con Meeko, o cargar un receptor PDBQT previamente preparado. Docking Vina limitado a 12 ligandos por lote con semillas explícitas, información de errores y descarga de poses. Visualización 3D de coordenadas y proximidad a residuos.

**03 Molecular evidence.** Tabla RDKit (MW, cLogP, TPSA, HBD, HBA, QED, anillos, flags Lipinski); gráficos. Importar predicciones *externas* de un predictor real indicando endpoint, unidades, origen y dominio de aplicabilidad. Opcional: entrenar un Random Forest exploratorio de QSAR/QSPR desde un CSV con `SMILES,Value` y **al menos 40 registros experimentales únicos**, con conjuntos entrenamiento/test separados y bandera provisional de similitud. **No es una QSAR regulatoriamente validada.**

**04 Pharmacokinetics.** Modelo oral monocompartimental hipotético. Caso base del trabajo final: 50 mg, F=0.60, ka=1 h⁻¹, CL=5 L/h, V=40 L. Comparar CL +50% y F −25%. Analizar AUC, Cmax, Tmax y semivida. Las curvas no son predicciones de las moléculas candidatas ni simulaciones personalizadas de pacientes.

**05 Candidate decision.** Frontera de Pareto sobre objetivos transparentes; elegir dos candidatos y justificar también uno descartado, incertidumbres y próximos experimentos. Sin datos externos, la decisión es necesariamente **preliminar**.

**06 Export & submission.** Descargar un ZIP con SMILES, descriptores, scores Vina reales si están disponibles, poses PDBQT, datos PK, tabla Pareto, controles metodológicos y plantilla Markdown del informe. Los estudiantes entregan el ZIP y su informe PDF según el enunciado.

### INSTRUCCIONES PARA EL DOCENTE — preparar la primera práctica

- Recomendar el complejo RCSB **4EY7**, proteína humana AChE y ligando de referencia **E20 / donepezilo**. Conviene verificar a mano la cadena y el ligando en la estructura descargada.
- Revisar en la instancia desplegada si Meeko prepara la cadena sin errores; algunos PDB tienen residuos incompletos, metales, ligandos auxiliares o estados de protonación que requieren intervención del profesor. Si falla, preparar un PDBQT de receptor verificado en una máquina Linux y permitir que los alumnos lo carguen.
- La búsqueda automática del centro de la caja usa el **centro geométrico del ligando co-cristalizado** y el alumno puede modificar las dimensiones. Esto **NO verifica automáticamente** la calidad del protocolo.
- **La aplicación no calcula un RMSD de redocking validado.** Para la parte evaluable del informe debe realizarse por una vía independiente y con mapeo atómico correcto, o documentarse por qué no fue factible. Una puntuación Vina favorable NO suple dicha validación.
- Para evitar saturar Streamlit Community Cloud, limitar a pocos ligandos y, si conviene, proporcionar poses calculadas por el docente; se mantienen en el ZIP las propias salidas donde existan.
- No se incluyen parámetros de pacientes ni datos personales de salud. La app no tiene almacenamiento persistente ni autenticación: los estudiantes deben guardar su proyecto mediante **DOWNLOAD COMPLETE PROJECT ZIP** al acabar.

### Distinciones científicas obligatorias

- **Descriptores RDKit:** valores calculados de estructura; no son medidas experimentales ni endpoints clínicos.
- **QED y Lipinski:** heurísticas de filtrado; no son evaluaciones de seguridad, biodisponibilidad o eficacia.
- **ADMET:** las predicciones solo aparecen si el alumno importa resultados auténticos de un modelo identificado o entrena de forma exploratoria con datos externos. No se simulan predicciones de toxicidad.
- **Docking:** calcula puntuaciones AutoDock Vina reales cuando funciona el backend; no identifica automáticamente Ki, IC50 ni afinidad experimental; receptor rígido y supuestos de protonación.
- **Fase PK:** D, F, CL, ka y V **son parámetros hipotéticos**, independientes de los SMILES y del docking. No permite ajustar dosis individuales ni aconsejar tratamientos.
- **Pareto:** compara los objetivos elegidos; no certifica un candidato farmacológico. Los objetivos arbitrarios de cercanía a cLogP=2.5 / TPSA=70 son ejercicios didácticos, no recomendaciones universales.

### Problemas frecuentes y alternativas

| Situación | Qué hacer |
|---|---|
| `mk_prepare_receptor.py` no existe | Verificar instalación de Meeko en el servidor Linux; cargar un PDBQT preparado si es necesario. |
| Fallo al preparar receptor | Inspeccionar átomos ausentes, heteroátomos, protonación, cadenas y terminales; no borrar residuos esenciales a ciegas. |
| Fallo al generar conformación del ligando | Simplificar SMILES, revisar sales, estereoquímica, protonación y tamaño. |
| Vina agota el tiempo | Disminuir número de ligandos, exhaustiveness y tamaño de la caja, sin presentarlo como validación. |
| RCSB / PubChem no responde | Subir PDB y CSV de SMILES ya descargados. |
| Pocos datos para QSAR | Utilizar únicamente los descriptores y un predictor externo con evidencia, o declarar ausencia de modelo fiable. |
| Sesión del navegador interrumpida | Reabrir y reimportar `molecules.csv`; conservar los CSV/ZIP descargados previamente. |

### Ejemplo de reproducibilidad independiente

Los tests científicos no requieren Streamlit/Vina y se pueden ejecutar con `pytest` en un entorno que lo tenga:

```bash
python -m pytest -q tests
```

`tests/` comprueba estructuras, fórmulas moleculares, generación de variantes, farmacocinética, cálculo de Pareto, separación QSAR y lectura de PDB. Para una prueba completamente funcional de docking, se necesita una instalación Linux con Vina/Meeko y una proteína correctamente preparada; **esa integración no se ha podido ejecutar en este entorno de elaboración**.

### Fuentes técnicas (consultadas en diciembre de 2026)

- Streamlit: https://docs.streamlit.io/deploy/streamlit-community-cloud/deploy-your-app/deploy
- RCSB PDB 4EY7: https://www.rcsb.org/structure/4EY7
- RDKit: https://www.rdkit.org/docs/
- AutoDock Vina: https://autodock-vina.readthedocs.io/en/latest/docking_python.html
- Meeko: https://meeko.readthedocs.io/en/develop/
- PubChem PUG REST: https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest

**Licencias:** RDKit, Vina, Meeko, Streamlit y otros componentes conservan sus licencias originales. La aplicación es código docente original, sin incorporar datos privados.

### NUEVO · Farmacocinética (sección 04, dos modalidades)

- **Teaching · hypothetical sensitivity:** conserva el simulador inicial con los escenarios CL +50 % y F −25 %. Los valores son supuestos y no corresponden automáticamente a ningún fármaco.
- **Molecule-specific · documented parameters:** selecciona un nombre de la biblioteca de moléculas. Introduce D (mg), biodisponibilidad F, ka (h⁻¹), CL (L/h) y V (L). Selecciona la categoría de evidencia, indica la fuente de literatura o el modelo y explica la aplicabilidad. Guarda el conjunto con el botón *Validate and save molecule-specific parameters*.
- Se pueden guardar varios perfiles, comparar sus curvas C(t) y los valores AUC∞, Cmax, Tmax y t½, y descargarlos como CSV. La importación CSV requiere **exactamente** las columnas `Name,Dose_mg,F,ka_h-1,CL_L_h,V_L,Evidence,Source,Applicability_notes`; hay un botón de descarga de la plantilla en la propia aplicación.
- Si faltan parámetros documentados, el botón *Add explicit hypothetical teaching scenario* inserta un ejemplo **claramente marcado como hipotético**, sin inferir propiedades farmacocinéticas del SMILES, QSAR o docking. Es válido únicamente como ejercicio de sensibilidad, no para recomendar un compuesto.
- Se diferencian **Measured / literature (cited)**, **Predicted / fitted (documented model)**, **Mixed (specify provenance per parameter)** y **Hypothetical (illustrative scenario)**. Se obliga a documentar modelos y fuentes y se rechazan parámetros incompletos o fisiológicamente imposibles dentro del modelo simple.
- Las curvas y los parámetros de procedencia se incluyen en el ZIP de proyecto. Si se trabaja a distintas dosis, la comparación de exposición no mide exclusivamente diferencias entre compuestos.
- Advertencia: los parámetros *apparent clearance* (CL/F) y *apparent volume* (V/F) publicados tras administración oral **no deben** introducirse como CL y V absolutos junto con F. El modelo es monocompartimental, oral, lineal y de dosis única, no una herramienta clínica.