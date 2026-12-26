@echo off
REM Build the programs. Needs Visual Studio (MSVC) and a processor with AVX2. Never rebuild while a run uses them.
cd /d "%~dp0"
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul 2>&1
for %%f in (atomg atomt atgrp canon) do cl /nologo /O2 /arch:AVX2 /EHsc /std:c++17 /Fe:%%f.exe %%f.cpp
