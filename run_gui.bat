@echo off
setlocal EnableExtensions
cd /d "%~dp0"

if exist ".venv\Scripts\python.exe" goto :run

echo Virtual environment not found. Installing dependencies first...
call install.bat /quiet
if errorlevel 1 (
    echo.
    echo Setup failed. Run install.bat for details.
    pause
    exit /b 1
)

:run
echo Starting Steel CCT Predictor...
".venv\Scripts\python.exe" steel_cct_gui.py
if errorlevel 1 (
    echo.
    echo The GUI exited with an error.
    pause
)
