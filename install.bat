@echo off
setlocal EnableExtensions
cd /d "%~dp0"

set "PAUSE_AT_END=1"
if /i "%~1"=="/quiet" set "PAUSE_AT_END=0"

where uv >nul 2>nul
if errorlevel 1 (
    echo uv was not found. Installing uv...
    powershell -NoProfile -ExecutionPolicy Bypass -Command "irm https://astral.sh/uv/install.ps1 | iex"
    if errorlevel 1 goto :uv_failed
    set "PATH=%USERPROFILE%\.local\bin;%PATH%"
    where uv >nul 2>nul
    if errorlevel 1 goto :uv_failed
)

if exist ".venv\Scripts\python.exe" goto :install_deps

echo Creating virtual environment with uv...
uv venv --python 3.13 --clear .venv
if errorlevel 1 goto :install_failed

:install_deps
echo Installing dependencies with uv...
uv pip install --python ".venv\Scripts\python.exe" -r requirements.txt
if errorlevel 1 goto :install_failed

echo.
echo Installation complete.
if "%PAUSE_AT_END%"=="1" pause
exit /b 0

:uv_failed
echo.
echo Failed to install uv.
echo Install it manually from https://docs.astral.sh/uv/getting-started/installation/
if "%PAUSE_AT_END%"=="1" pause
exit /b 1

:install_failed
echo.
echo Installation failed.
if "%PAUSE_AT_END%"=="1" pause
exit /b 1
