@echo off
REM ============================================================
REM  WaveCouple - lancement en un double-clic (Windows)
REM  1) cree l'environnement virtuel .venv (premiere fois)
REM  2) installe les bibliotheques de requirements.txt
REM  3) ouvre l'application dans une fenetre native (desktop.py)
REM     Mode navigateur :  run.cmd --browser
REM ============================================================
setlocal
cd /d "%~dp0"
title WaveCouple
chcp 65001 >nul

REM --- 1. trouver Python -------------------------------------
set "PY="
where py >nul 2>nul && set "PY=py -3"
if not defined PY (
  where python >nul 2>nul && set "PY=python"
)
if not defined PY (
  echo.
  echo [ERREUR] Python est introuvable.
  echo Installez Python 3.11 ou plus recent depuis https://www.python.org/downloads/
  echo et cochez "Add python.exe to PATH" pendant l'installation.
  echo.
  pause
  exit /b 1
)

REM --- 2. environnement virtuel ------------------------------
if not exist ".venv\Scripts\python.exe" (
  echo Creation de l'environnement virtuel .venv ...
  %PY% -m venv .venv
  if errorlevel 1 (
    echo [ERREUR] Impossible de creer l'environnement virtuel.
    pause
    exit /b 1
  )
)

REM --- 3. dependances ----------------------------------------
echo Verification des bibliotheques ...
".venv\Scripts\python.exe" -m pip install --disable-pip-version-check -q -r requirements.txt
if errorlevel 1 (
  echo [ERREUR] Installation des bibliotheques impossible. Verifiez votre connexion Internet.
  pause
  exit /b 1
)

REM --- 4. lancer l'application (fenetre native) --------------
echo.
echo  WaveCouple demarre dans sa propre fenetre ...
echo  (fermez la fenetre de l'application pour tout arreter)
echo.
".venv\Scripts\python.exe" desktop.py %*

echo.
echo WaveCouple s'est arrete.
pause
