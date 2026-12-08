@echo off
cd /d "%~dp0"
set "GOVINDE_PUBLIC_BUILD=1"
python -m pip install -r requirements.txt pyinstaller
if errorlevel 1 exit /b 1
python build_app.py
if errorlevel 1 exit /b 1
echo Ready: dist\sidebar\GovindeGeneEditor\GovindeGeneEditor.exe
pause
