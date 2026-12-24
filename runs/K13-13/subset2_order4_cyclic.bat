@echo off
REM K(13,13), cyclic group of order 4 that keeps the sides: 1,182 classes. About 10 minutes.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset2 13
:end
if not defined NOPAUSE pause
