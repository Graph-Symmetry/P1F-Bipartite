@echo off
REM Atomic Latin squares of order 15 with a symmetry of order 5, no fixed rows. About 4 hours with 8 threads.
REM Low priority. Ctrl+C stops; start it again to continue with the parts not finished.
cd /d "%~dp0"
if not defined THR set THR=8
python run.py 15 5 types 400 7
if not defined NOPAUSE pause
