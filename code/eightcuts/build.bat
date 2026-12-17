@echo off
rem Builds verify_density.cpp with Microsoft C++ (Visual Studio 2022 Build Tools); run verify_density.exe 1790 2100 2400 1500 700 from this folder.
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_density.cpp /Feverify_density.exe /link /STACK:268435456
