@echo off
REM Build nu4.exe and symtable.exe. Needs Visual Studio (MSVC) and a processor with AVX2. Never rebuild while a run uses it.
cd /d "%~dp0"
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul 2>&1
cl /nologo /O2 /arch:AVX2 /EHsc /std:c++17 /Fe:nu4.exe nu4.cpp
cl /nologo /O2 /EHsc /std:c++17 symtable.cpp
