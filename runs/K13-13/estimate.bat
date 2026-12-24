@echo off
REM K(13,13), estimate of the number of classes with |Aut| = 2: 4 hours. Start again to add more samples.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py estimate 13 240
:end
if not defined NOPAUSE pause
