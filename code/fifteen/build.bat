@echo off
rem Builds verify_fifteen.cpp with Microsoft C++ (Visual Studio 2022 Build Tools); run from any folder.
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_fifteen.cpp /Feverify_fifteen.exe /link /STACK:268435456
