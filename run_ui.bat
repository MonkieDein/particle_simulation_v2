@echo off
title Particle Radical Diffusion Simulator (Julia Engine)
echo Starting Multi-Threaded Julia Simulation Server...
cd /d "%~dp0"
julia --threads=auto ui\server.jl --open
pause
