@echo off
REM K(13,13), symmetry of order 13: 9 classes. About a minute, one thread.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset5 13
:end
if not defined NOPAUSE pause
