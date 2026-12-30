@echo off
setlocal
where pythonw.exe >nul 2>&1
if not errorlevel 1 (
    start "" pythonw.exe -B "%~dp0interface\gui\app.py"
    exit /b
)
where pyw.exe >nul 2>&1
if not errorlevel 1 (
    start "" pyw.exe -3 -B "%~dp0interface\gui\app.py"
    exit /b
)
echo CCR Reactor requires Python 3.10 or newer with Tkinter.
pause
