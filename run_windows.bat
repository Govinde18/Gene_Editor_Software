@echo off
cd /d "%~dp0"
python -c "import PySide6; import Bio" 2>NUL
if errorlevel 1 (
    python -m pip install -r requirements.txt
    if errorlevel 1 exit /b 1
)
start "" pythonw main.py %*
