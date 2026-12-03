@echo Assure running the Docker daemon (Docker Desktop)
@if "%DATAGROK_ADMIN_PASSWORD%"=="" findstr /b /c:"DATAGROK_ADMIN_PASSWORD=" .env > nul 2>&1 || call :new_admin_password
docker compose --project-name datagrok -f="localhost.docker-compose.yaml" --profile all up
@exit /b

:new_admin_password
@for /f "usebackq delims=" %%P in (`powershell -NoProfile -Command "$b = New-Object byte[] 15; [Security.Cryptography.RandomNumberGenerator]::Create().GetBytes($b); -join ($b | ForEach-Object { $_.ToString('x2') })"`) do @(
  >>.env echo DATAGROK_ADMIN_PASSWORD=%%P
  echo Login: admin  Password: %%P  ^(kept in .env^)
)
@exit /b
