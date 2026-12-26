@echo off
REM Order 15: symmetry of order 3 that keeps the roles, with 6, 9, 12 and 15 fixed rows. Complete searches, less than a minute.
cd /d "%~dp0"
python cases_prime.py
if not exist test mkdir test
for %%k in (6 9 12 15) do .\atgrp.exe grp_prime/3_autotopism_fixed%%k.grp search test/order3_fixed%%k.txt
if not defined NOPAUSE pause
