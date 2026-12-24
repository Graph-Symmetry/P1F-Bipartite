@echo off
REM Checks all lists in ..\classes with a separate Python program: 1-factors, disjoint edges, perfect, |Aut|, no two
REM classes isomorphic. About 7 minutes.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python verify.py
:end
if not defined NOPAUSE pause
