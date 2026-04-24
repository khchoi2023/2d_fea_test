@echo off
cd /d "%~dp0"

if not exist ".venv\Scripts\activate.bat" (
    echo [ERROR] Virtual environment not found.
    echo Run create_venv.bat first.
    pause
    exit /b 1
)

call ".venv\Scripts\activate.bat"
echo.
echo [OK] Virtual environment activated.
cmd /k
