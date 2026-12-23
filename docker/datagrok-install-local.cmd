@echo off

REM The single entry point of a Datagrok Docker Compose installation: install, start, update,
REM back up, restore and inspect it. Run "datagrok-install-local.cmd help" for the commands.

setlocal enabledelayedexpansion

set GREEN=[0;32m
set RED=[0;31m
set YELLOW=[0;33m
set RESET=[0m
set timeout=30

REM Any tag of datagrok/datagrok: `latest` for the newest stable release, an exact `X.Y.Z`,
REM `bleeding-edge` to track master, or an `X.Y.Z-rc` candidate.
set datagrok_default_version=latest

REM A compose file and the images it starts must come from the same release: the compose file
REM carries the GROK_PARAMETERS that the datlas build inside datagrok/datagrok parses, and the
REM two evolve together. So the compose file is not taken from whatever master happens to hold
REM -- it is taken from the branch the requested image was actually built from, which the image
REM records in its `branch` label. That works for every tag, including moving ones like
REM `latest`, and it means the pairing is derived from the image rather than guessed from the
REM tag's name. resolve_release fills in resolved_ref and resolved_release.
if "%DATAGROK_VERSION%"=="" set DATAGROK_VERSION=%datagrok_default_version%

set compose_config_name=localhost.docker-compose.yaml
set datagrok_image=datagrok/datagrok:%DATAGROK_VERSION%
set datagrok_local_url=http://localhost:8080/
set "resolved_ref="
set "resolved_release="
set image_stale=false

set script_name=%~f0
for %%I in ("%script_name%") do set "script_dir=%%~dpI"
set compose_config_path="%script_dir%%compose_config_name%"

REM One installation per project name; its volumes are <project>_datagrok_db, _data and _cfg.
if "%DATAGROK_PROJECT%"=="" (set project_name=datagrok) else (set project_name=%DATAGROK_PROJECT%)
if "%DATAGROK_DB_ADMIN%"=="" (set db_admin=postgres) else (set db_admin=%DATAGROK_DB_ADMIN%)
if "%DATAGROK_DB_NAME%"=="" (set db_name=datagrok) else (set db_name=%DATAGROK_DB_NAME%)
if "%DATAGROK_BACKUPS_DIR%"=="" (set "backups_dir=%script_dir%backups") else (set "backups_dir=%DATAGROK_BACKUPS_DIR%")
if "%DATAGROK_START_TIMEOUT%"=="" (set start_timeout=1800) else (set start_timeout=%DATAGROK_START_TIMEOUT%)

REM Filled in from the command line (see :help).
set "action="
set "extra_compose_args="
set "assume_yes=false"
set "do_backup="
set "dry_run="
set "last_backup_dir="
set "arg1="
set "rest_args="

:parse_args
  if "%~1"=="" goto :args_done
  if /i "%~1"=="-f" goto :opt_file
  if /i "%~1"=="--file" goto :opt_file
  if /i "%~1"=="--env-file" goto :opt_env_file
  if /i "%~1"=="-e" goto :opt_env
  if /i "%~1"=="--env" goto :opt_env
  if /i "%~1"=="-y" goto :opt_yes
  if /i "%~1"=="--yes" goto :opt_yes
  if /i "%~1"=="--backup" goto :opt_backup
  if /i "%~1"=="--no-backup" goto :opt_no_backup
  if /i "%~1"=="--dry-run" goto :opt_dry_run
  if "!action!"=="" (
    set "action=%~1"
  ) else (
    if "!arg1!"=="" set "arg1=%~1"
    set rest_args=!rest_args! %1
  )
  shift
  REM logs and compose take the rest of the line as it is
  if /i "!action!"=="logs" if "!arg1!"=="" goto :take_rest
  if /i "!action!"=="compose" if "!arg1!"=="" goto :take_rest
  goto :parse_args
:take_rest
  if "%~1"=="" goto :args_done
  set rest_args=!rest_args! %1
  shift
  goto :take_rest
:opt_file
  set extra_compose_args=!extra_compose_args! -f "%~2"
  shift & shift
  goto :parse_args
:opt_env_file
  set extra_compose_args=!extra_compose_args! --env-file "%~2"
  shift & shift
  goto :parse_args
:opt_env
  REM cmd splits an unquoted NAME=VALUE in two: quote it, -e "NAME=VALUE"
  set "%~2"
  shift & shift
  goto :parse_args
:opt_yes
  set "assume_yes=true"
  shift
  goto :parse_args
:opt_backup
  set "do_backup=yes"
  shift
  goto :parse_args
:opt_no_backup
  set "do_backup=no"
  shift
  goto :parse_args
:opt_dry_run
  set "dry_run=true"
  shift
  goto :parse_args
:args_done
if defined DATAGROK_COMPOSE_FILES for %%F in (%DATAGROK_COMPOSE_FILES%) do set extra_compose_args=!extra_compose_args! -f "%%~F"
if "%DATAGROK_PORT%"=="" (set datagrok_local_url=http://localhost:8080/) else (set datagrok_local_url=http://localhost:%DATAGROK_PORT%/)

if /i "!action!"=="help" goto :help
if /i "!action!"=="-h" goto :help
if /i "!action!"=="--help" goto :help

call :check_docker_daemon
if %errorlevel% neq 0 (
    call :message "Docker daemon is not running, please launch Docker Desktop application."
    if "!action!"=="" pause
    exit /b 255
)

if "!action!"=="" goto :start
if /i "!action!"=="compose" goto :compose_command
for %%A in (start stop purge install reset update backup restore status logs version) do if /i "!action!"=="%%A" goto :%%A
call :error "Unknown command: !action!"
goto :help

:start
  call :datagrok_start
  exit /b %errorlevel%
:stop
  call :datagrok_stop
  exit /b %errorlevel%
:purge
  call :datagrok_purge
  exit /b %errorlevel%
:install
  call :datagrok_install
  exit /b %errorlevel%
:reset
  call :datagrok_reset
  exit /b %errorlevel%
:update
  call :datagrok_update
  exit /b %errorlevel%
:backup
  call :datagrok_backup "!arg1!"
  exit /b %errorlevel%
:restore
  call :datagrok_restore "!arg1!"
  exit /b %errorlevel%
:status
  call :datagrok_status
  exit /b %errorlevel%
:logs
  call :compose logs !rest_args! datagrok
  exit /b %errorlevel%
:compose_command
  call :compose !rest_args!
  exit /b %errorlevel%
:version
  call :resolve_release
  echo %DATAGROK_VERSION% -^> !resolved_release! (!resolved_ref!)
  exit /b

REM Every docker compose call goes through here, so the main file, the extra files and options
REM given on the command line, the project name and the profile are always the same.
:compose
  docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all %*
  exit /b %errorlevel%

:user_query_yn_default_yes
  echo.%YELLOW%
  set "answer="
  set /p "answer=%~1 (Y/n)"
  echo.%RESET%
  if /i "!answer!"=="n" (
    exit /b 1
  ) else (
    exit /b 0
  )

:timestamp
  for /f "delims=" %%I in ('powershell -NoProfile -Command "Get-Date -Format yyyyMMdd-HHmmss"') do set "timestamp=%%I"
  exit /b 0

:server_container
  set "server_container="
  for /f "delims=" %%I in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all ps -a -q datagrok 2^>nul') do set "server_container=%%I"
  exit /b 0

:db_container
  set "db_container="
  for /f "delims=" %%I in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all ps -a -q db 2^>nul') do set "db_container=%%I"
  exit /b 0

:wait_for_db
  set /a db_tries=0
:wait_for_db_loop
  call :compose exec -T db pg_isready -U %db_admin% > nul 2>&1
  if not errorlevel 1 exit /b 0
  set /a db_tries+=1
  if !db_tries! geq 60 (
    call :error "The database container is not ready"
    exit /b 1
  )
  ping -n 3 127.0.0.1 > nul
  goto :wait_for_db_loop

:report_start_failure
  set "failure_text=!failure:*Datlas failed to start: =!"
  call :error "Datagrok did not start"
  echo %RED%!failure_text!%RESET%
  if "!failure_text:~0,9!"=="Migration" (
    call :message "A database migration failed and was rolled back: the database is as it was before this start."
    call :message "The server retries the migration every few minutes; it will not start until it succeeds."
  )
  REM The script of the migration that failed, as the server printed it after the error.
  if "!failure_text:~0,9!"=="Migration" docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all logs --no-log-prefix --since !since! datagrok 2>&1 | powershell -NoProfile -Command "$p=$false; $o=@(); $input | ForEach-Object { if ($_ -match 'Text of the failed migration:') { $p=$true; $b=@() } elseif ($p) { $b+=$_; if ($_ -match '^----- end of ') { $p=$false; $o=$b } } }; if ($o) { 'The migration script that failed:'; $o }"
  call :message "Full server log:        %script_name% logs"
  call :message "Failed migrations:      %script_name% status"
  if defined last_backup_dir (
    call :message "Back to the backup:     %script_name% restore !last_backup_dir!"
  ) else (
    call :message "Back to a backup:       %script_name% restore [backup directory]"
  )
  exit /b 0

REM Waits until the server answers, and tells why when it does not: 0 started, 3 start failure
REM reported by the server (a failed migration), 1 the container stopped, 2 still starting.
:wait_for_start
  if defined DATAGROK_NO_WAIT exit /b 0
  REM Only this start's log lines count: an earlier failure may still be in the container's log.
  call :server_container
  set "since=1970-01-01T00:00:00Z"
  if defined server_container for /f "delims=" %%I in ('docker inspect --format "{{.State.StartedAt}}" !server_container! 2^>nul') do set "since=%%I"
  call :message "Waiting for the Datagrok server. Database migrations run first; after an update this can take a while."
  set /a waited=0
:wait_for_start_loop
  curl -fsS -o nul --max-time 5 "%datagrok_local_url%api/admin/health" > nul 2>&1
  if not errorlevel 1 exit /b 0
  set "failure="
  for /f "delims=" %%L in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all logs --no-log-prefix --since !since! datagrok 2^>^&1 ^| findstr /c:"Datlas failed to start:"') do set "failure=%%L"
  if defined failure (
    call :report_start_failure
    exit /b 3
  )
  call :server_container
  set "state="
  if defined server_container for /f "delims=" %%S in ('docker inspect --format "{{.State.Status}}" !server_container! 2^>nul') do set "state=%%S"
  set "stopped="
  if "!state!"=="exited" set stopped=1
  if "!state!"=="dead" set stopped=1
  if "!state!"=="restarting" set stopped=1
  if defined stopped (
    call :error "The Datagrok server container is !state!"
    call :compose logs --no-log-prefix --tail 20 datagrok
    call :message "Full server log: %script_name% logs"
    exit /b 1
  )
  ping -n 6 127.0.0.1 > nul
  set /a waited+=5
  if !waited! lss %start_timeout% goto :wait_for_start_loop
  call :message "The server is still starting after %start_timeout% s. Follow it with: %script_name% logs"
  exit /b 2

:datagrok_install
  call :resolve_release
  if errorlevel 1 exit /b 255
  REM A file left over from another release is replaced, not reused.
  call :compose_release
  if not exist %compose_config_path% (
    call :download_compose
    if errorlevel 1 exit /b 255
  ) else if /i not "!compose_release!"=="!resolved_release!" (
    if not "!compose_release!"=="" (
      call :download_compose
      if errorlevel 1 exit /b 255
    )
  )
  call :verify_compose_release
  if errorlevel 1 exit /b 255
  call :message "Pulling Datagrok !resolved_release! images (this can take a while depending on your Internet connection speed)"
  call :compose pull
  exit /b

:datagrok_start
  call :check_installation
  if errorlevel 1 (
    call :datagrok_install
    if errorlevel 1 exit /b 255
  )
  call :resolve_release
  if errorlevel 1 exit /b 255
  call :verify_compose_release
  if errorlevel 1 exit /b 255
  REM The tag moved since this image was pulled; take the new one so the running server
  REM matches the compose file about to configure it.
  if "!image_stale!"=="true" (
    call :message "%DATAGROK_VERSION% has moved to !resolved_release!; pulling"
    call :compose pull
  )
  call :message "Starting Datagrok containers"
  call :compose up -d
  call :wait_for_start
  if errorlevel 1 exit /b !errorlevel!
  call :report_started
  exit /b 0

REM update -- pulls the release DATAGROK_VERSION names and starts it; the new server migrates the
REM database before it serves. Asks whether to back up first.
:datagrok_update
  call :resolve_release
  if errorlevel 1 exit /b 255
  if defined dry_run goto :datagrok_update_dry_run
  if "!do_backup!"=="" (
    if "!assume_yes!"=="true" (
      set "do_backup=yes"
    ) else (
      call :user_query_yn_default_yes "Back up the database and files before updating? Database migrations only go forward: a backup is the way back"
      if errorlevel 1 (set "do_backup=no") else (set "do_backup=yes")
    )
  )
  if "!do_backup!"=="yes" (
    call :datagrok_backup "" keep-stopped
    if errorlevel 1 call :message "Continuing without a backup"
  )
  call :download_compose
  if errorlevel 1 exit /b 255
  call :message "Updating Datagrok to !resolved_release!"
  call :compose pull
  call :compose up -d --force-recreate
  call :wait_for_start
  if errorlevel 1 exit /b !errorlevel!
  call :report_started
  call :message "Removing old images"
  docker image prune -f
  exit /b 0

REM update --dry-run -- shows the database migrations the release would apply, with their scripts.
REM The new image runs once against the database in the migrate-dry-run mode: nothing is changed,
REM and the running server and the installed compose file are not touched.
:datagrok_update_dry_run
  set "db_running="
  for /f "delims=" %%I in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all ps -q --status running db 2^>nul') do set "db_running=1"
  if not defined db_running (
    call :compose up -d db
    call :wait_for_db
    if errorlevel 1 exit /b 1
  )
  set dry_compose="%script_dir%dry-run.%compose_config_name%"
  call :message "Downloading Datagrok config file for !resolved_release!"
  curl -fsSL -o !dry_compose! !datagrok_public_repo_url!
  if errorlevel 1 (
    call :error "Could not download the config file"
    call :message "Tried: !datagrok_public_repo_url!"
    exit /b 255
  )
  call :message "Database migrations of !resolved_release! (dry run: nothing is changed)"
  docker compose -f !dry_compose! !extra_compose_args! --project-name %project_name% --profile all run --rm --no-deps -T -e GROK_MODE=migrate-dry-run datagrok
  set "dry_rc=!errorlevel!"
  del !dry_compose! > nul 2>&1
  if not "!dry_rc!"=="0" (
    call :error "The dry run failed"
    call :message "Older Datagrok images have no dry run mode."
  )
  exit /b !dry_rc!

:report_started
  echo Use the following credentials to log in:
  echo ------------------------------
  echo %GREEN%Login:    admin
  echo Password: admin
  echo %RESET%------------------------------
  if not defined DATAGROK_NO_WAIT if not defined DATAGROK_NO_BROWSER (
    call :message "Running browser"
    start "" "%datagrok_local_url%"
  )
  call :message "Datagrok is at %datagrok_local_url%"
  call :message "To extend Datagrok functionality, install extension packages on the Manage, Packages page"
  exit /b

REM backup [directory] -- the database (with its roles), the file storage and the configuration
REM (server keys included). The server is stopped meanwhile so that the three agree.
REM With "keep-stopped" as the second argument the server is left stopped.
:datagrok_backup
  call :check_installation
  if errorlevel 1 goto :backup_nothing
  call :db_container
  if not defined db_container goto :backup_nothing
  set "backup_dir=%~1"
  if "!backup_dir!"=="" (
    call :timestamp
    set "backup_dir=%backups_dir%\!timestamp!"
  )
  if not exist "!backup_dir!" mkdir "!backup_dir!"
  for %%D in ("!backup_dir!") do set "backup_dir=%%~fD"
  set "was_running=false"
  for /f "delims=" %%I in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all ps -q --status running datagrok 2^>nul') do set "was_running=true"
  if "!was_running!"=="true" (
    call :message "Stopping the Datagrok server for a consistent backup"
    call :compose stop datagrok
  )
  call :compose up -d db
  call :wait_for_db
  if errorlevel 1 exit /b 1
  call :db_container
  REM The database image has tar and a shell, and is already on disk: no extra image to pull.
  for /f "delims=" %%I in ('docker inspect --format "{{.Config.Image}}" !db_container!') do set "helper_image=%%I"
  call :message "Backing up the database"
  call :compose exec -T db sh -c "pg_dumpall -U %db_admin% --roles-only > /tmp/roles.sql && pg_dump -U %db_admin% -Fc -f /tmp/database.dump %db_name%"
  if errorlevel 1 exit /b 1
  docker cp !db_container!:/tmp/roles.sql "!backup_dir!\roles.sql" > nul
  if errorlevel 1 exit /b 1
  docker cp !db_container!:/tmp/database.dump "!backup_dir!\database.dump" > nul
  if errorlevel 1 exit /b 1
  call :compose exec -T db rm -f /tmp/roles.sql /tmp/database.dump
  call :message "Backing up files and configuration"
  docker run --rm --entrypoint tar -v %project_name%_datagrok_data:/volume:ro -v "!backup_dir!:/backup" !helper_image! czf /backup/data.tar.gz -C /volume .
  if errorlevel 1 exit /b 1
  docker run --rm --entrypoint tar -v %project_name%_datagrok_cfg:/volume:ro -v "!backup_dir!:/backup" !helper_image! czf /backup/cfg.tar.gz -C /volume .
  if errorlevel 1 exit /b 1
  call :server_container
  set "server_image="
  if defined server_container for /f "delims=" %%I in ('docker inspect --format "{{.Config.Image}}" !server_container! 2^>nul') do set "server_image=%%I"
  call :compose_release
  > "!backup_dir!\backup.info" (
    echo date=%date% %time%
    echo image=!server_image!
    echo release=!compose_release!
  )
  set "last_backup_dir=!backup_dir!"
  call :message "Backup saved to !backup_dir!"
  if "!was_running!"=="true" if /i not "%~2"=="keep-stopped" call :compose start datagrok
  exit /b 0
:backup_nothing
  call :message "The Datagrok installation was not found. Nothing to back up."
  exit /b 1

REM restore [directory] -- puts the database, files and configuration back from a backup (the
REM latest one by default). The current state is backed up first, so a restore can itself be undone.
:datagrok_restore
  set "restore_dir=%~1"
  REM The latest regular backup: names start with the year; before-restore-* copies are not taken by default.
  if "!restore_dir!"=="" (
    for /f "delims=" %%D in ('dir /b /ad /on "%backups_dir%\2*" 2^>nul') do set "restore_dir=%backups_dir%\%%D"
  )
  if "!restore_dir!"=="" goto :restore_none
  if not exist "!restore_dir!\database.dump" goto :restore_none
  for %%D in ("!restore_dir!") do set "restore_dir=%%~fD"
  call :check_installation
  if errorlevel 1 goto :restore_no_install
  call :db_container
  if not defined db_container goto :restore_no_install
  call :message "Backup: !restore_dir!"
  if exist "!restore_dir!\backup.info" type "!restore_dir!\backup.info"
  if not "!assume_yes!"=="true" (
    call :user_query_yn "This replaces the current database, files and configuration with that backup. Continue?"
    if errorlevel 1 exit /b 1
  )
  if not "!do_backup!"=="no" (
    call :message "Saving the current state first"
    call :timestamp
    call :datagrok_backup "%backups_dir%\before-restore-!timestamp!" keep-stopped
    if errorlevel 1 exit /b 1
  )
  call :compose stop datagrok
  call :compose up -d db
  call :wait_for_db
  if errorlevel 1 exit /b 1
  call :db_container
  for /f "delims=" %%I in ('docker inspect --format "{{.Config.Image}}" !db_container!') do set "helper_image=%%I"
  call :message "Restoring the database"
  docker cp "!restore_dir!\roles.sql" !db_container!:/tmp/roles.sql > nul
  docker cp "!restore_dir!\database.dump" !db_container!:/tmp/database.dump > nul
  if errorlevel 1 exit /b 1
  REM Roles that already exist are reported and skipped.
  call :compose exec -T db psql -U %db_admin% -d postgres -q -f /tmp/roles.sql > nul 2>&1
  call :compose exec -T db psql -U %db_admin% -d postgres -q -v ON_ERROR_STOP=1 -c "drop database if exists \"%db_name%\" with (force)"
  if errorlevel 1 exit /b 1
  call :compose exec -T db pg_restore -U %db_admin% -d postgres --create --exit-on-error /tmp/database.dump
  if errorlevel 1 exit /b 1
  call :compose exec -T db rm -f /tmp/roles.sql /tmp/database.dump
  call :message "Restoring files and configuration"
  docker run --rm --entrypoint sh -v %project_name%_datagrok_data:/volume -v "!restore_dir!:/backup:ro" !helper_image! -c "find /volume -mindepth 1 -delete && tar xzf /backup/data.tar.gz -C /volume"
  if errorlevel 1 exit /b 1
  docker run --rm --entrypoint sh -v %project_name%_datagrok_cfg:/volume -v "!restore_dir!:/backup:ro" !helper_image! -c "find /volume -mindepth 1 -delete && tar xzf /backup/cfg.tar.gz -C /volume"
  if errorlevel 1 exit /b 1
  call :message "Restored. The server is stopped."
  set "backup_release="
  if exist "!restore_dir!\backup.info" for /f "tokens=1,* delims==" %%A in ('findstr /b /c:"release=" "!restore_dir!\backup.info"') do set "backup_release=%%B"
  call :compose_release
  if defined backup_release if /i not "!backup_release!"=="!compose_release!" (
    call :message "The backup was taken on !backup_release!. Start that version:"
    call :message "  set DATAGROK_VERSION=!backup_release!"
    call :message "  %script_name% update --no-backup"
    exit /b 0
  )
  call :message "Start it with: %script_name% start"
  exit /b 0
:restore_none
  call :error "No backup found"
  call :message "Usage: %script_name% restore [backup directory]   (backups are kept in %backups_dir%)"
  exit /b 255
:restore_no_install
  call :error "The Datagrok installation was not found: run 'install' and 'start' first"
  exit /b 255

:datagrok_status
  call :compose ps -a
  call :compose exec -T db pg_isready -U %db_admin% > nul 2>&1
  if errorlevel 1 exit /b 0
  set "failed_migrations="
  echo.
  for /f "delims=" %%L in ('docker compose -f %compose_config_path% !extra_compose_args! --project-name %project_name% --profile all exec -T db psql -U %db_admin% -d %db_name% -At -F " | " -c "select name, result, coalesce(error, '') from db_ups where result in ('error', 'started') order by date" 2^>nul') do (
    if not defined failed_migrations call :error "Database migrations that did not finish"
    set "failed_migrations=1"
    echo %%L
  )
  if not defined failed_migrations call :message "Database migrations: none failed"
  exit /b 0

:datagrok_stop
  call :check_installation
  if errorlevel 1 (
    call :message "The Datagrok installation was not found. Nothing to stop."
    exit /b 255
  )
  call :message "Stopping Datagrok containers"
  call :compose stop
  call :compose rm -f
  exit /b

:datagrok_reset
  call :check_installation
  if errorlevel 1 (
    call :message "The Datagrok installation was not found. Nothing to reset."
    exit /b 255
  )
  call :user_query_yn "This action will stop Datagrok, remove all user settings, data, and installed packages. Are you sure?"
  if not errorlevel 1 (
    call :compose stop
    call :compose down --volumes
  )
  exit /b

:datagrok_purge
  call :check_installation
  if errorlevel 1 (
    call :message "The Datagrok installation was not found. Nothing to remove."
    exit /b 255
  )
  call :user_query_yn "This action will stop Datagrok and COMPLETELY remove the Datagrok installation. Are you sure?"
  if not errorlevel 1 (
    call :compose down --volumes
    for /f "delims=" %%I in ('docker images -q datagrok/*') do docker rmi %%I
  )
  exit /b

:help
  echo usage: %script_name% [command] [options]
  echo.
  echo commands:
  echo   start (default)   install if needed, start, and wait until the server answers
  echo   install           download the compose file and pull the images
  echo   update            pull DATAGROK_VERSION and start it; asks whether to back up first
  echo   backup [dir]      back up the database, files and configuration (default: backups\^<time^>)
  echo   restore [dir]     restore a backup (default: the latest); the current state is saved first
  echo   status            containers, and database migrations that failed
  echo   logs [args]       server log (docker compose logs arguments, e.g. --tail 200 -f)
  echo   stop              stop the containers
  echo   compose ^<args^>    run any docker compose command against this installation
  echo   reset ^| purge     remove data ^| remove everything
  echo   version           show what DATAGROK_VERSION resolves to
  echo.
  echo options (any command; they are passed to every docker compose call):
  echo   -f, --file FILE         an additional compose file (repeatable), e.g. your overrides
  echo       --env-file FILE     an environment file for docker compose
  echo   -e, --env "NAME=VALUE"  set an environment variable (repeatable; keep the quotes)
  echo       --backup            update: back up without asking
  echo       --no-backup         update, restore: do not back up
  echo       --dry-run           update: only show the database migrations the release would apply,
  echo                           with their scripts; nothing is changed
  echo   -y, --yes               do not ask questions (update backs up, restore proceeds)
  echo.
  echo environment:
  echo   DATAGROK_VERSION        any tag of datagrok/datagrok (default %datagrok_default_version%):
  echo                             latest         newest stable release
  echo                             ^<X.Y.Z^>        that exact release
  echo                             ^<X.Y.Z^>-rc     that release candidate
  echo                             bleeding-edge  latest build from master
  echo   DATAGROK_PORT           port of the server on this machine (default 8080)
  echo   DATAGROK_COMPOSE_FILES  additional compose files, space-separated (same as -f)
  echo   DATAGROK_START_TIMEOUT  seconds to wait for the server (default 1800)
  echo   DATAGROK_NO_BROWSER     set to any value to not open the browser
  echo.
  echo   The compose file is taken from the branch the chosen image was built from,
  echo   so the configuration always matches the images.
  echo.
  echo exit codes: 0 ok, 3 the server did not start (a failed database migration is reported
  echo with its error), 1 the server container stopped, 2 still starting after the timeout.
  exit /b 1

:message
  echo %YELLOW%%~1%RESET%
  exit /b

:error
  echo %RED%ERROR: %~1%RESET%
  exit /b

:user_query_yn
  echo.%YELLOW%
  set /p "answer=%~1 (y/N)"
  echo.%RESET%
  if /i "!answer!"=="y" (
    exit /b 0
  ) else (
    exit /b 1
  )

:count_down
  echo Waiting:
  setlocal enabledelayedexpansion
  for /l %%I in (%1,-1,1) do (
    echo %%I
    timeout 1 > nul
  )
  echo 0
  endlocal
  exit /b

:check_docker
  where docker > nul 2>&1
  if errorlevel 1 (
    call :error "Docker engine is not installed"
    call :message "Please install Docker and Docker Compose plugin manually: https://docs.docker.com/engine/install/"
    exit /b 255
  )
  exit /b

REM What the registry says, into registry_branch. For a moving tag like `latest` this is the
REM only authority -- a copy on disk may point at an older release. imagetools reads the image
REM config straight from the registry, so this costs no download.
:registry_branch
  set "registry_branch="
  for /f "delims=" %%I in ('docker buildx imagetools inspect %datagrok_image% --format "{{ index .Image.Config.Labels \"branch\" }}" 2^>nul') do set "registry_branch=%%I"
  if /i "!registry_branch!"=="<no value>" set "registry_branch="
  exit /b 0

REM What the copy on disk says, into local_branch. Empty if it is absent or predates the label.
:local_branch
  set "local_branch="
  for /f "delims=" %%I in ('docker image inspect %datagrok_image% --format "{{.Config.Labels.branch}}" 2^>nul') do set "local_branch=%%I"
  if /i "!local_branch!"=="<no value>" set "local_branch="
  exit /b 0

REM Work out which branch built the image this tag names. Registry first; a local image is the
REM fallback for when the registry cannot be reached, so an existing install still starts offline.
:resolve_release
  if not "!resolved_ref!"=="" exit /b 0
  call :registry_branch
  call :local_branch
  set "image_branch=!registry_branch!"
  REM A local copy older than the tag now points at has to be replaced: running it against the
  REM newer release's compose file is exactly the pairing this all exists to prevent.
  if not "!registry_branch!"=="" if not "!local_branch!"=="" (
    if /i not "!registry_branch!"=="!local_branch!" set image_stale=true
  )
  if "!image_branch!"=="" set "image_branch=!local_branch!"
  if "!image_branch!"=="" (
    call :message "Resolving %DATAGROK_VERSION%"
    docker pull %datagrok_image% > nul
    if errorlevel 1 (
      call :error "Could not pull %datagrok_image%"
      call :message "Check that '%DATAGROK_VERSION%' is a published tag of datagrok/datagrok."
      exit /b 255
    )
    call :local_branch
    set "image_branch=!local_branch!"
  )
  if "!image_branch!"=="" (
    REM Images built before the label existed: read the tag instead.
    if /i "%DATAGROK_VERSION%"=="bleeding-edge" (
      set "resolved_ref=master"
      set "resolved_release=bleeding-edge"
    ) else (
      for /f "tokens=1 delims=-" %%V in ("%DATAGROK_VERSION%") do (
        set "resolved_ref=release/%%V"
        set "resolved_release=%%V"
      )
    )
    call :message "Note: %datagrok_image% has no branch label; assuming !resolved_release!."
  ) else (
    echo !image_branch! | findstr /b /c:"release/" > nul
    if errorlevel 1 (
      REM A build from master or a feature branch: those track master's compose file.
      set "resolved_ref=master"
      set "resolved_release=bleeding-edge"
    ) else (
      set "resolved_ref=!image_branch!"
      set "resolved_release=!image_branch:release/=!"
    )
  )
  set datagrok_public_repo_url=https://raw.githubusercontent.com/datagrok-ai/public/!resolved_ref!/docker/%compose_config_name%
  REM A mirror or a local copy (file:///C:/path/file.yaml) of the compose file, e.g. without Internet access.
  if defined DATAGROK_COMPOSE_URL set "datagrok_public_repo_url=%DATAGROK_COMPOSE_URL%"
  if /i not "%DATAGROK_VERSION%"=="!resolved_release!" (
    call :message "%DATAGROK_VERSION% is !resolved_release! (built from !resolved_ref!)"
  )
  exit /b 0

REM Reads the release a compose file on disk was cut from into compose_release.
:compose_release
  set "compose_release="
  if not exist %compose_config_path% exit /b 0
  for /f "tokens=1,* delims=:" %%A in ('findstr /b /c:"x-datagrok-release:" %compose_config_path%') do (
    for /f "tokens=* delims= " %%C in ("%%B") do set "compose_release=%%C"
  )
  exit /b 0

REM Refuse to start a compose file from one release against images from another. The
REM comparison is against the release the image resolved to, not the tag the user typed, so a
REM moving tag like `latest` is checked against what it currently points at. Files cut before
REM the marker existed have nothing to compare; those are only warned about.
:verify_compose_release
  call :compose_release
  if "!compose_release!"=="" (
    call :message "Note: %compose_config_name% predates release binding; assuming !resolved_release!."
    exit /b 0
  )
  if /i not "!compose_release!"=="!resolved_release!" (
    call :error "Version mismatch"
    call :message "%compose_config_name% is built for '!compose_release!', but %DATAGROK_VERSION% is '!resolved_release!'."
    call :message "Running them together makes the Datagrok server fail to start."
    call :message "Delete %compose_config_path% and re-run this script to download the matching file."
    exit /b 255
  )
  exit /b 0

:download_compose
  call :message "Downloading Datagrok config file for !resolved_release!"
  curl -fsSL -o %compose_config_path% !datagrok_public_repo_url!
  if errorlevel 1 (
    call :error "Could not download the config file"
    call :message "Tried: !datagrok_public_repo_url!"
    call :message "%datagrok_image% was built from !resolved_ref!, but that branch has no compose file."
    exit /b 255
  )
  call :verify_compose_release
  exit /b %errorlevel%

:check_installation
  if not exist %compose_config_path% (
    exit /b 1
  ) else (
    for /f "delims=" %%I in ('docker images -q "datagrok/datagrok"') do (
      if not "%%I"=="" (
        exit /b 0
      )
    )
    exit /b 1
  )

:check_docker_daemon
  docker info > nul 2>&1
  if %errorlevel% neq 0 (
    exit /b 1
  )
  exit /b 0
