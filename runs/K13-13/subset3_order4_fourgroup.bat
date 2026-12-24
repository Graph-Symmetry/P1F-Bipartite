@echo off
REM K(13,13), four-group that keeps the sides: 183 classes. About 5 minutes.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset3 13
:end
if not defined NOPAUSE pause
