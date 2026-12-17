@echo off
rem Builds verify_sixcuts.cpp with Microsoft C++ (Visual Studio 2022 Build Tools); run verify_sixcuts.exe from the folder main.
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. verify_sixcuts.cpp /Feverify_sixcuts.exe /link /STACK:268435456
