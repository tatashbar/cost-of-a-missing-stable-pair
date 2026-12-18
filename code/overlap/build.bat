@echo off
rem Builds export.exe, upper.exe and beyond.exe with Microsoft C++ (Visual Studio 2022 Build Tools); run from this folder.
rem Runs: export.exe > export.log (writes ranks.txt); upper.exe > upper.txt 2> words.txt; python -I overlap.py > overlap.txt
rem (writes forced.txt); beyond.exe < forced.txt > beyond.txt 2> exceptions.txt; python -I exceptions.py; python -I gap.py.
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
for %%p in (export upper beyond) do cl /nologo /std:c++20 /O2 /EHsc /bigobj /FI..\compat.h /I.. %%p.cpp /Fe%%p.exe /link /STACK:268435456
