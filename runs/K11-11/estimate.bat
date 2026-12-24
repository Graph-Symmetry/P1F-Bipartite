@echo off
REM K(11,11), test of the estimate method, 2 minutes: the true number is 2,531.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py estimate 11 2
:end
if not defined NOPAUSE pause
