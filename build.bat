@echo off
REM Build src\p1f_bip.exe and src\cyclic_p1f.exe. Needs Visual Studio (MSVC). Never rebuild while a run uses them.
cd /d "%~dp0src"
where cl >nul 2>&1 && goto build
set VSW="%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
set VSDIR=
if exist %VSW% for /f "usebackq delims=" %%I in (`%VSW% -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set VSDIR=%%I
if not defined VSDIR (echo Visual Studio with the C++ tools was not found & exit /b 1)
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul 2>&1
:build
cl /nologo /O2 /EHsc /std:c++17 /Fe:p1f_bip.exe p1f_bip.cpp
cl /nologo /O2 /EHsc /std:c++17 /Fe:cyclic_p1f.exe cyclic_p1f.cpp
