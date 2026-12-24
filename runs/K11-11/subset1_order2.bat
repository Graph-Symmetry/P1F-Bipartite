@echo off
REM K(11,11), symmetry of order 2 that keeps the sides: 2,543 classes. About 15 minutes with 8 threads.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset1 11
:end
if not defined NOPAUSE pause
