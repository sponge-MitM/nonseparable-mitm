@echo off
REM 5-round Ascon-XOF preimage: search for the matching relations and the characteristic.
setlocal
set PYTHONPATH=%~dp0
set THREADS=10
set NR=3
set TIER=1
set FAM=two_round
set TL=60000
set OUT=F2_xof5
cd /d %~dp0
python -u m2_xof5.py
echo exit code = %errorlevel%
endlocal
