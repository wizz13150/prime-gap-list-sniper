@echo off
cd /d "%~dp0"
if not exist hunt-output mkdir hunt-output
echo stop > hunt-output\STOP
echo Stop requested. The engine finishes the windows already started, then stops (at most 20 seconds).
pause
