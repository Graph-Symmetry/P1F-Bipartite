@echo off
REM Order 11, all cases, some seconds: 4, 5 and 2 of the 7 known main classes.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python run.py side 11
python run.py swap 11
python run.py rotate 11
:end
if not defined NOPAUSE pause
