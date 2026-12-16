@echo off
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
cl /nologo /std:c++20 /O2 /EHsc /J /bigobj /FIcompat.h /I. %1.cpp /Fe%1.exe /link /STACK:268435456
