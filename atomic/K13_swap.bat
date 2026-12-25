@echo off
REM Order 13, symmetry that exchanges columns and symbols: 17 minutes with 6 threads.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
if not defined THR set THR=6
python run.py swap 13
:end
if not defined NOPAUSE pause
