@echo off
setlocal
title Particle Radical Diffusion Simulator (Julia Engine)
cd /d "%~dp0"

where julia >nul 2>nul
if %ERRORLEVEL% NEQ 0 goto :no_julia

echo Starting Multi-Threaded Julia Simulation Server...
julia --project=. --threads=auto ui\server.jl --open
pause
exit /b 0

:no_julia
echo [ERROR] Julia was not found on PATH. Please run install.bat first.
pause
exit /b 1
