@echo off
chcp 65001 >nul
cd /d "%~dp0"
where py >nul 2>nul
if %errorlevel%==0 (py -3 ncbi_check_T435.py) else (python ncbi_check_T435.py)
pause
