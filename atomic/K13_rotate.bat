@echo off
REM Order 13, symmetry of order 3 that rotates the roles: 2.2 hours with 8 threads.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
if not defined THR set THR=8
python run.py rotate 13
:end
if not defined NOPAUSE pause
