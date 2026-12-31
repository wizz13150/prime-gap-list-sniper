@echo off
cd /d "%~dp0"
title Sniper
if exist hunt-output\STOP del hunt-output\STOP
"%~dp0python\python.exe" -B sniper.py %*
pause
