@echo off
REM K(11,11), two commuting symmetries, one exchanges the sides: 4 classes. Seconds.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset2 11
:end
if not defined NOPAUSE pause
