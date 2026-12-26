@echo off
REM Order 15: symmetry of order 7, and of order 5 with 5 or 10 fixed rows. Some minutes. Low priority.
cd /d "%~dp0"
if not defined THR set THR=8
python run.py 15 7 1 60 6
python run.py 15 5 5 1 0
python run.py 15 5 10 1 0
if not defined NOPAUSE pause
