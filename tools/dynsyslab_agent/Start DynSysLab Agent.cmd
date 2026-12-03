@echo off
rem Starts the DynSysLab Agent in this console and keeps the window open after it exits, so its last message stays readable.
title DynSysLab Agent
cd /d "%USERPROFILE%\Documents"
"%~dp0DynSysLabAgent.exe" %*
echo.
pause
