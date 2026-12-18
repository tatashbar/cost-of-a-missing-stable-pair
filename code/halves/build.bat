@echo off
rem Builds the C++ programs of this folder with Microsoft C++ (Visual Studio 2022 Build Tools); run from this folder.
rem Order of the runs: seven.exe > seven.txt; python -I low.py seven.txt; prefix.exe (writes w8); small.exe;
rem kernels.exe > pending.txt (check pending.sha256); compare_kernel_scores.exe w8 pending.txt; lift.exe < pending.txt;
rem python -I operators.py; python -I count_layers.py; gaps.exe; weighted.exe; shapes.exe; tails.exe; python -I triples.py (NumPy).
call "%ProgramFiles(x86)%\Microsoft Visual Studio\2022\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
cd /d "%~dp0"
for %%p in (seven prefix small kernels lift compare_kernel_scores gaps weighted shapes tails) do cl /nologo /std:c++20 /O2 /EHsc /bigobj /FI..\compat.h /I.. %%p.cpp /Fe%%p.exe /link /STACK:268435456
