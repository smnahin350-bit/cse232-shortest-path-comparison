@echo off
setlocal
set PATH=C:\mingw64\bin;%PATH%
cd /d "%~dp0"
if not exist bin mkdir bin
if not exist results mkdir results

echo Compiling...
g++ -O2 -std=c++17 src/validate.cpp    -o bin/validate.exe    || goto err
g++ -O2 -std=c++17 src/experiments.cpp -o bin/experiments.exe || goto err
g++ -O2 -std=c++17 src/demo.cpp        -o bin/demo.exe        || goto err

:menu
echo.
echo 1 = Validate (correctness check)
echo 2 = Demo
echo 3 = Quick experiment test
echo 4 = Full experiment (about 8 min)
echo 5 = Plots (python src\analyze.py)
echo 0 = Exit
set /p c=Choose: 
if "%c%"=="1" bin\validate.exe
if "%c%"=="2" bin\demo.exe
if "%c%"=="3" bin\experiments.exe --quick --out results\quick_test.csv
if "%c%"=="4" bin\experiments.exe
if "%c%"=="5" python src\analyze.py
if "%c%"=="0" goto end
goto menu

:err
echo.
echo Compile error. See messages above.
pause
:end
endlocal