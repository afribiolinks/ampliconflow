@echo off
rem AmpliconFlow: double-click this file to start. Keep the window open while you work.
cd /d "%~dp0"

where py >nul 2>nul
if not errorlevel 1 goto use_py
where python >nul 2>nul
if not errorlevel 1 goto use_python

echo Python was not found. Install it from https://www.python.org/downloads/
echo and tick "Add python.exe to PATH" during installation, then double-click this file again.
goto end

:use_py
py -3 app.py %*
goto end

:use_python
python app.py %*

:end
pause
