@echo off
setlocal
cd /d "%~dp0"
if not exist .venv (py -3.11 -m venv .venv)
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
REM For Windows, the lite environment avoids unsupported Vina Python wheels.
REM Use the professor's hosted Linux Streamlit app for full docking.
python -m pip install -r requirements-lite.txt
python -m streamlit run app.py
pause