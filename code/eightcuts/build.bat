@echo off
rem Builds the C++ programs of this folder with Microsoft C++ (Visual Studio 2022 Build Tools).
rem Run from this folder: verify_density.exe 1790 2100 2400 1500 700, verify_general.exe 1112, verify_swaps.exe 1631, verify_exact.exe 1722, verify_phi.exe 21.
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
for %%p in (verify_density verify_general verify_swaps verify_exact verify_phi) do cl /nologo /std:c++17 /O2 /EHsc /bigobj /FI..\compat.h /I.. %%p.cpp /Fe%%p.exe /link /STACK:268435456
