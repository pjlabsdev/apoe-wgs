@echo off
rem apoe-wgs Start for Windows: double-click. Runs apoe-wgs-start.ps1 next to this file.
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0apoe-wgs-start.ps1" %*
