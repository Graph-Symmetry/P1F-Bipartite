@echo off
REM K(13,13), symmetry of order 3: 20,448 classes. About 28 hours with 8 threads; can be stopped and continued.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset1 13
:end
if not defined NOPAUSE pause
