@echo off
REM Order 11, some seconds: 7 main classes, 3 with nu = 4 and 4 atomic. Then the table of symmetries.
cd /d "%~dp0"
where python >nul 2>&1 || (echo Python 3 is needed ^(no extra packages^) & goto end)
python run.py 11
.\symtable.exe 11 ..\classes\K11_11_P1F_aut_gt1.txt K11_exchange_squares.txt
:end
if not defined NOPAUSE pause
