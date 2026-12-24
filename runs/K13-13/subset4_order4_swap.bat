@echo off
REM K(13,13), two commuting symmetries, one exchanges the sides: 3,916 classes. About 70 minutes, one thread.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python ..\run.py subset4 13
:end
if not defined NOPAUSE pause
