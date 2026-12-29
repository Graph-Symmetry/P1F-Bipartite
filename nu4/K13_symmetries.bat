@echo off
REM Order 13: table of the symmetries of all main classes with more than two symmetries, about a minute.
cd /d "%~dp0"
.\symtable.exe 13 ..\classes\K13_13_P1F_aut_gt2.txt ..\classes\K13_atomic_latin_squares.txt ..\classes\K13_nu4_latin_squares.txt
:end
if not defined NOPAUSE pause
