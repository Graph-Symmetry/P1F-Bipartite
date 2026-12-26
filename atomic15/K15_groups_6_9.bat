@echo off
REM Atomic Latin squares of order 15 with a symmetry group of order 6 or 9 (order 4 is impossible).
REM Low priority. Ctrl+C stops; start it again to continue with the parts not finished.
cd /d "%~dp0"
if not defined THR set THR=8
python cases15.py
python run_grp.py
if not defined NOPAUSE pause
