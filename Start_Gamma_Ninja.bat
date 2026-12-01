@echo off
rem ==================================================================
rem  GAMMA-NINJA - double-click start for Windows
rem
rem  This file starts the analysis window (gui\hard_subtract_gui.py).
rem  Engine and window program stay plain editable files, nothing is
rem  frozen or bundled - a changed line takes effect immediately.
rem
rem  Needs on the PC:  Python 3.9 or newer (python.org installer, with
rem  "Add python.exe to PATH" ticked) and these packages once:
rem
rem       py -m pip install matplotlib numpy pillow
rem
rem  (tkinter comes with the Python installer. Spectra go into INPUT,
rem  results are written to OUTPUT - both next to this file.)
rem
rem  Repair note: the message blocks of the old version were written as
rem  "if not defined PYCMD ( echo 1) Install ... )". cmd ends a block at
rem  that unescaped bracket, so the word Install was run as a command and
rem  the real message was lost. Every message here is written without
rem  parentheses, and the window now always waits for a key: a message
rem  can no longer flash past unread, whatever the return code is.
rem ==================================================================
setlocal
cd /d "%~dp0"

set "SRC=gui\hard_subtract_gui.py"
if not exist "%SRC%" goto :missing_src

rem --- the first Python that has the picture libraries --------------
set "PYCMD="
set "VENVEXE=.venv\Scripts\python.exe"

rem 0. an environment of this own folder, if the user made one ---------
if not exist "%VENVEXE%" goto :probe_py
"%VENVEXE%" -c "import matplotlib, numpy, PIL, tkinter" >nul 2>nul
if not errorlevel 1 set PYCMD="%VENVEXE%"
if defined PYCMD goto :start

:probe_py
py -3 -c "import matplotlib, numpy, PIL, tkinter" >nul 2>nul
if not errorlevel 1 set "PYCMD=py -3"
if defined PYCMD goto :start

python -c "import matplotlib, numpy, PIL, tkinter" >nul 2>nul
if not errorlevel 1 set "PYCMD=python"
if defined PYCMD goto :start

python3 -c "import matplotlib, numpy, PIL, tkinter" >nul 2>nul
if not errorlevel 1 set "PYCMD=python3"
if defined PYCMD goto :start

goto :no_python

:start
echo Starting Gamma-Ninja with: %PYCMD%
echo (the analysis window opens; this window shows the log and any error)
echo.
%PYCMD% "%SRC%"
set "RC=%ERRORLEVEL%"
echo.
if not "%RC%"=="0" echo Gamma-Ninja stopped, return code %RC%. The lines above say what went wrong.
if "%RC%"=="0" echo Gamma-Ninja ended normally, return code 0.
echo.
echo This window stays open until you press a key.
pause
exit /b %RC%

:missing_src
echo Gamma-Ninja: %SRC% was not found next to this file.
echo Keep this launcher in the Gamma-Ninja project folder, together with
echo hard_subtract.py and the folders gui, INPUT and OUTPUT.
echo.
pause
exit /b 127

:no_python
echo Gamma-Ninja found no Python with matplotlib, numpy, Pillow and tkinter.
echo.
echo Interpreters this launcher can reach:
where py 2>nul
where python 2>nul
where python3 2>nul
echo.
echo Python versions the py launcher lists on this PC:
py -0p 2>nul
echo.
echo Package test of an interpreter - the one that prints libs ok is the right one:
echo     py -3 -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
echo     python -c "import matplotlib, numpy, PIL, tkinter; print('libs ok')"
echo.
echo If that test fails, install the libraries into that interpreter:
echo     py -3 -m pip install matplotlib numpy pillow
echo access denied:  py -3 -m pip install --user matplotlib numpy pillow
echo.
echo No Python on this PC at all - install one, then run the line above:
echo     winget install -e --id Python.Python.3.13
echo or the installer from python.org with "Add python.exe to PATH" ticked.
echo.
echo If pip is not allowed to write into your Python, make an environment of this
echo folder - this launcher looks for it first, so the double-click works after it:
echo     cd /d "%~dp0"
echo     py -3 -m venv .venv
echo     .venv\Scripts\python -m pip install -r requirements.txt
echo.
echo "No module named '_tkinter'" is not a pip matter: tkinter comes with the Python
echo installer, so install Python again with "tcl/tk and IDLE" ticked.
echo.
pause
exit /b 127
