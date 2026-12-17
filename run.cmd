@echo off
REM ============================================================
REM  WaveCouple - lancement en un double-clic (Windows)
REM  1) cree l'environnement virtuel .venv (premiere fois)
REM  2) installe les bibliotheques de requirements.txt
REM  3) demarre le serveur et ouvre le navigateur
REM ============================================================
setlocal
cd /d "%~dp0"
title WaveCouple - serveur local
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
  echo Installez Python 3.10 ou plus recent depuis https://www.python.org/downloads/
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

REM --- 4. ouvrir le navigateur puis lancer le serveur --------
echo.
echo  WaveCouple demarre sur  http://127.0.0.1:5000
echo  (fermez cette fenetre ou faites Ctrl+C pour arreter)
echo.
start "" cmd /c "timeout /t 3 /nobreak >nul && start http://127.0.0.1:5000"
".venv\Scripts\python.exe" app.py

echo.
echo Le serveur s'est arrete.
pause
