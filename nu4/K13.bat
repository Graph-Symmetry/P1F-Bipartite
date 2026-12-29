@echo off
REM Order 13: 15 hours with 8 threads. Ctrl+C stops, start again to continue.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
if not defined THR set THR=8
python run.py 13
:end
if not defined NOPAUSE pause
