@echo off
setlocal
title Particle Radical Diffusion Simulator - Install Julia Requirements
cd /d "%~dp0"

set "NO_PAUSE=0"
if /i "%~1"=="--no-pause" set "NO_PAUSE=1"

echo ==================================================================
echo  Particle Radical Diffusion Simulator - Windows Setup
echo ==================================================================

REM 1. Check if Julia is already available on PATH
where julia >nul 2>nul
if %ERRORLEVEL% EQU 0 goto :found_julia

REM Check common Juliaup / WindowsApps locations in case PATH has not refreshed
if exist "%USERPROFILE%\.julia\juliaup\bin\julia.exe" set "PATH=%USERPROFILE%\.julia\juliaup\bin;%PATH%"
where julia >nul 2>nul
if %ERRORLEVEL% EQU 0 goto :found_julia

if exist "%LOCALAPPDATA%\Microsoft\WindowsApps\julia.exe" set "PATH=%LOCALAPPDATA%\Microsoft\WindowsApps;%PATH%"
where julia >nul 2>nul
if %ERRORLEVEL% EQU 0 goto :found_julia

echo [INFO] Julia was not found on PATH.
where winget >nul 2>nul
if %ERRORLEVEL% NEQ 0 goto :no_winget

echo [INFO] Installing Julia automatically via Windows Package Manager (winget / Juliaup)...
winget install --id Julialang.Juliaup -e --accept-package-agreements --accept-source-agreements
if %ERRORLEVEL% NEQ 0 goto :install_failed

REM Refresh PATH for current session after winget installs Juliaup
if exist "%LOCALAPPDATA%\Microsoft\WindowsApps\julia.exe" set "PATH=%LOCALAPPDATA%\Microsoft\WindowsApps;%PATH%"
if exist "%USERPROFILE%\.julia\juliaup\bin\julia.exe" set "PATH=%USERPROFILE%\.julia\juliaup\bin;%PATH%"

where juliaup >nul 2>nul
if %ERRORLEVEL% EQU 0 juliaup add release >nul 2>nul
if %ERRORLEVEL% EQU 0 juliaup default release >nul 2>nul

where julia >nul 2>nul
if %ERRORLEVEL% EQU 0 goto :found_julia

echo.
echo [WARN] Juliaup was installed, but Windows needs a new terminal window to refresh PATH.
echo        Please close and re-run install.bat once to finish package verification.
goto :end_fail

:no_winget
echo.
echo [ERROR] Julia is not installed and 'winget' was not detected on this system.
echo         Please install Julia 1.10+ from https://julialang.org/downloads/
echo         (make sure "Add Julia to PATH" is checked), then re-run install.bat.
goto :end_fail

:install_failed
echo.
echo [ERROR] Automatic Julia installation via winget did not complete.
echo         Please install Julia 1.10+ manually from https://julialang.org/downloads/
echo         and re-run install.bat.
goto :end_fail

:found_julia
echo [INFO] Found Julia executable:
where julia
echo.

julia --threads=auto "%~dp0install.jl"
if %ERRORLEVEL% NEQ 0 goto :julia_failed

if "%NO_PAUSE%"=="0" pause
exit /b 0

:julia_failed
echo.
echo [ERROR] Julia requirements setup failed with exit code %ERRORLEVEL%.

:end_fail
if "%NO_PAUSE%"=="0" pause
exit /b 1
