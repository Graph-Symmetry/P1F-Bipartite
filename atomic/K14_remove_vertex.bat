@echo off
REM Atomic squares from the 23 perfect 1-factorisations of K(14), some seconds.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python k14.py
:end
if not defined NOPAUSE pause
