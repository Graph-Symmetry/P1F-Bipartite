@echo off
REM Build src\p1f_bip.exe and src\cyclic_p1f.exe. Needs Visual Studio (MSVC). Never rebuild while a run uses them.
cd /d "%~dp0src"
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul 2>&1
cl /nologo /O2 /EHsc /std:c++17 /Fe:p1f_bip.exe p1f_bip.cpp
cl /nologo /O2 /EHsc /std:c++17 /Fe:cyclic_p1f.exe cyclic_p1f.cpp
