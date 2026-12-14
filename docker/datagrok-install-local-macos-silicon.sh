#!/bin/bash

# The single entry point of a Datagrok Docker Compose installation: install, start, update,
# back up, restore and inspect it. Run "./datagrok-install-local-macos-silicon.sh help" for the commands.

set -o errexit

GREEN='\033[0;32m'
RED='\033[0;31m'
YELLOW='\033[0;33m'
RESET='\033[0m'
timeout=30

# Any tag of datagrok/datagrok: `latest` for the newest stable release, an exact `X.Y.Z`,
# `bleeding-edge` to track master, or an `X.Y.Z-rc` candidate.
datagrok_default_version="latest"

# A compose file and the images it starts must come from the same release: the compose file
# carries the GROK_PARAMETERS that the datlas build inside datagrok/datagrok parses, and the
# two evolve together. So the compose file is not taken from whatever master happens to hold
# — it is taken from the branch the requested image was actually built from, which the image
# records in its `branch` label. That works for every tag, including moving ones like
# `latest`, and it means the pairing is derived from the image rather than guessed from the
# tag's name.
DATAGROK_VERSION="${DATAGROK_VERSION:-$datagrok_default_version}"

compose_config_name="localhost.macos-silicon.docker-compose.yaml"
datagrok_local_url="http://localhost:8080/"
datagrok_image="datagrok/datagrok:${DATAGROK_VERSION}"

script_name="$0"
script_dir=$(cd -- "$(dirname -- "$0")" && pwd)
compose_config_path="${script_dir}/${compose_config_name}"

# One installation per project name; its volumes are <project>_datagrok_db, _data and _cfg.
project_name="${DATAGROK_PROJECT:-datagrok}"
db_admin="${DATAGROK_DB_ADMIN:-postgres}"
db_name="${DATAGROK_DB_NAME:-datagrok}"
backups_dir="${DATAGROK_BACKUPS_DIR:-${script_dir}/backups}"
start_timeout="${DATAGROK_START_TIMEOUT:-1800}"

# Filled in from the command line (see usage).
extra_compose_args=()
assume_yes=false
do_backup=""
dry_run=false
start_since=""
last_backup_dir=""
helper_image=""

# Filled in by resolve_release: the git ref to take the compose file from, the release that
# ref's compose file declares, and whether the copy on disk is older than the tag it carries.
resolved_ref=""
resolved_release=""
image_stale=false

function message() {
    echo -e "${YELLOW}$1${RESET}"
}

function error() {
    echo -e "${RED}!!!$1!!!${RESET}"
}

function clean_label() {
    local v
    v=$(tr -d '\r' | tail -1)
    [ "$v" = "<no value>" ] && v=""
    echo "$v"
}

# What the registry says, which for a moving tag like `latest` is the only authority — a copy
# on disk may point at an older release. imagetools reads the image config straight from the
# registry, so this costs no download.
function registry_branch() {
    docker buildx imagetools inspect "${datagrok_image}" \
        --format '{{ index .Image.Config.Labels "branch" }}' 2>/dev/null | clean_label
}

function local_branch() {
    docker image inspect "${datagrok_image}" \
        --format '{{index .Config.Labels "branch"}}' 2>/dev/null | clean_label
}

# Work out which branch built the image this tag names. Registry first; a local image is the
# fallback for when the registry can't be reached, so an existing install still starts offline.
function resolve_release() {
    [ -n "${resolved_ref}" ] && return 0
    local branch local_b
    branch=$(registry_branch)
    local_b=$(local_branch)
    # A local copy older than the tag now points at has to be replaced: running it against the
    # newer release's compose file is exactly the pairing this all exists to prevent.
    if [ -n "$branch" ] && [ -n "$local_b" ] && [ "$branch" != "$local_b" ]; then
        image_stale=true
    fi
    if [ -z "$branch" ]; then
        branch="$local_b"
    fi
    if [ -z "$branch" ]; then
        message "Resolving ${DATAGROK_VERSION}"
        docker pull "${datagrok_image}" >/dev/null || {
            error "Could not pull ${datagrok_image}"
            message "Check that '${DATAGROK_VERSION}' is a published tag of datagrok/datagrok."
            exit 255
        }
        branch=$(local_branch)
    fi
    case "$branch" in
        release/*)
            resolved_ref="$branch"
            resolved_release="${branch#release/}"
            ;;
        "")
            # Images built before the label existed. Fall back to reading the tag, which is
            # right for the two shapes those old tags came in.
            if [ "${DATAGROK_VERSION}" = "bleeding-edge" ]; then
                resolved_ref="master"; resolved_release="bleeding-edge"
            elif [[ ${DATAGROK_VERSION} =~ ^[0-9]+\.[0-9]+\.[0-9]+ ]]; then
                resolved_ref="release/${DATAGROK_VERSION%%-*}"
                resolved_release="${DATAGROK_VERSION%%-*}"
            else
                error "Cannot tell which release ${datagrok_image} belongs to"
                message "The image carries no 'branch' label and '${DATAGROK_VERSION}' is not a version."
                message "Install an explicit version instead: DATAGROK_VERSION=1.27.7"
                exit 255
            fi
            message "Note: ${datagrok_image} has no branch label; assuming ${resolved_release}."
            ;;
        *)
            # A build from master or a feature branch: those track master's compose file.
            resolved_ref="master"
            resolved_release="bleeding-edge"
            ;;
    esac
    if [ "${DATAGROK_VERSION}" != "${resolved_release}" ]; then
        message "${DATAGROK_VERSION} is ${resolved_release} (built from ${resolved_ref})"
    fi
}

# DATAGROK_COMPOSE_URL: a mirror or a local copy (file:///path/file.yaml) of the compose file,
# e.g. without Internet access.
function compose_url() {
    echo "${DATAGROK_COMPOSE_URL:-https://raw.githubusercontent.com/datagrok-ai/public/${resolved_ref}/docker/${compose_config_name}}"
}

# The release a compose file on disk was cut from, or empty if it predates the marker.
function compose_release() {
    [ -f "${compose_config_path}" ] || return 0
    grep -E '^x-datagrok-release:' "${compose_config_path}" | head -1 | sed 's/^[^:]*:[[:space:]]*//' | tr -d '\r'
}

# Refuse to start a compose file from one release against images from another. The comparison
# is against the release the image resolved to, not the tag the user typed, so a moving tag
# like `latest` is checked against what it currently points at. Files cut before the marker
# existed have nothing to compare; those are only warned about, since a compose file taken
# from release/X.Y.Z already matches X.Y.Z by construction.
function verify_compose_release() {
    local found
    found=$(compose_release)
    if [ -z "$found" ]; then
        message "Note: ${compose_config_name} predates release binding; assuming ${resolved_release}."
        return 0
    fi
    if [ "$found" != "${resolved_release}" ]; then
        error "Version mismatch"
        message "${compose_config_name} is built for '${found}', but ${DATAGROK_VERSION} is '${resolved_release}'."
        message "Running them together makes the Datagrok server fail to start."
        message "Delete ${compose_config_path} and re-run this script to download the matching file."
        exit 255
    fi
}

function download_compose() {
    message "Downloading Datagrok config file for ${resolved_release}"
    curl -fsSL -o "${compose_config_path}" "$(compose_url)" || {
        error "Could not download the config file"
        message "Tried: $(compose_url)"
        message "${datagrok_image} was built from ${resolved_ref}, but that branch has no compose file."
        exit 255
    }
    verify_compose_release
}

function user_query_yn() {
    echo -ne "${YELLOW}"
    read -r -p "${1} (y/N)" answer
    echo -ne "${RESET}"
    if [[ $answer =~ ^(Y|y) ]]; then
        return 0 # 0 = True
    else
        return 1 # 1 = False
    fi
}

function count_down() {
    echo -n "Waiting:"
    for ((i = ${1}; i > 0; i--)); do
        echo -n " $i"
        sleep 1
    done
    echo " 0"
}

function check_docker() {
    if [ ! -x "$(command -v docker)" ]; then
        error "Docker engine is not installed"
        message "Please install Docker and Docker Compose plugin by manual: https://docs.docker.com/engine/install/"
        exit 255
    fi
}

function check_docker_daemon() {
    docker info >/dev/null || {
        error "Docker daemon is not running"
        message "Please launch Docker Desktop application"
        exit 255
    }
}

function check_installation() {
    if [ ! -f "${compose_config_path}" ]; then
        return 1 # False
    else
        docker_image=$(docker images -q "datagrok/datagrok")
        if [ ! -n "$docker_image" ]; then
            return 1 # False
        fi
    fi
    return 0 # True
}

# Every docker compose call goes through here, so the main file, the extra files and options
# given on the command line, the project name and the profile are always the same.
function compose() {
    docker compose -f "${compose_config_path}" "${extra_compose_args[@]}" \
        --project-name "${project_name}" --profile all "$@"
}

function user_query_yn_default_yes() {
    echo -ne "${YELLOW}"
    read -r -p "${1} (Y/n)" answer
    echo -ne "${RESET}"
    if [[ $answer =~ ^(N|n) ]]; then
        return 1
    else
        return 0
    fi
}

function server_container() {
    compose ps -a -q datagrok 2>/dev/null | head -1
}

function wait_for_db() {
    local i
    for ((i = 0; i < 60; i++)); do
        if compose exec -T db pg_isready -U "${db_admin}" >/dev/null 2>&1; then
            return 0
        fi
        sleep 2
    done
    error "The database container is not ready"
    return 1
}

# The server prints this line when it cannot start; a failed database migration is the usual cause.
function start_failure_text() {
    compose logs --no-log-prefix --since "$1" datagrok 2>&1 | grep -F 'Datlas failed to start:' | tail -1 | tr -d '\r'
}

# The script of the migration that failed, as the server printed it after the error.
function failed_migration_script() {
    compose logs --no-log-prefix --since "$1" datagrok 2>&1 | tr -d '\r' | awk '
        /Text of the failed migration:/ { p = 1; buf = ""; next }
        p { buf = buf $0 "\n" }
        p && /^----- end of / { p = 0; out = buf }
        END { printf "%s", out }'
}

function report_start_failure() {
    local text="${1#*Datlas failed to start: }"
    error "Datagrok did not start"
    echo -e "${RED}${text}${RESET}"
    if [[ $text == Migration* ]]; then
        message "A database migration failed and was rolled back: the database is as it was before this start."
        message "The server retries the migration every few minutes; it will not start until it succeeds."
        local script
        script=$(failed_migration_script "${start_since}")
        if [ -n "${script}" ]; then
            message "The migration script that failed:"
            echo "${script}"
        fi
    fi
    message "Full server log:        ${script_name} logs"
    message "Failed migrations:      ${script_name} status"
    if [ -n "${last_backup_dir}" ]; then
        message "Back to the backup:     ${script_name} restore \"${last_backup_dir}\""
    else
        message "Back to a backup:       ${script_name} restore <backup directory>"
    fi
}

# Waits until the server answers, and tells why when it does not: 0 started, 3 start failure
# reported by the server (a failed migration), 1 the container stopped, 2 still starting.
function wait_for_start() {
    if [ -n "${DATAGROK_NO_WAIT:-}" ]; then
        return 0
    fi
    local since waited=0 failure state
    # Only this start's log lines count: an earlier failure may still be in the container's log.
    since=$(docker inspect --format '{{.State.StartedAt}}' "$(server_container)" 2>/dev/null || true)
    since="${since:-1970-01-01T00:00:00Z}"
    start_since="${since}"
    message "Waiting for the Datagrok server. Database migrations run first; after an update this can take a while."
    while [ "${waited}" -lt "${start_timeout}" ]; do
        if curl -fsS -o /dev/null --max-time 5 "${datagrok_local_url}api/admin/health" 2>/dev/null; then
            echo
            return 0
        fi
        failure=$(start_failure_text "${since}")
        if [ -n "${failure}" ]; then
            echo
            report_start_failure "${failure}"
            return 3
        fi
        state=$(docker inspect --format '{{.State.Status}}' "$(server_container)" 2>/dev/null || true)
        if [ "${state}" = "exited" ] || [ "${state}" = "dead" ] || [ "${state}" = "restarting" ]; then
            echo
            error "The Datagrok server container is ${state}"
            compose logs --no-log-prefix --tail 20 datagrok 2>&1 || true
            message "Full server log: ${script_name} logs"
            return 1
        fi
        echo -n "."
        sleep 5
        waited=$((waited + 5))
    done
    echo
    message "The server is still starting after ${start_timeout} s. Follow it with: ${script_name} logs"
    return 2
}

function report_started() {
    echo "Use the following credentials to log in:"
    echo "------------------------------"
    echo -ne "${GREEN}"
    echo "Login:    admin"
    echo "Password: admin"
    echo -ne "${RESET}"
    echo "------------------------------"
    if [ -z "${DATAGROK_NO_WAIT:-}" ] && [ -z "${DATAGROK_NO_BROWSER:-}" ]; then
        message "Running browser"
        open ${datagrok_local_url} 2>/dev/null || true
    fi
    message "Datagrok is at ${datagrok_local_url}"
    message "To extend Datagrok functionality, install extension packages on the 'Manage -> Packages' page"
}

function datagrok_install() {
    resolve_release
    # A file left over from another release is replaced, not reused.
    if [ ! -f "${compose_config_path}" ] || [ "$(compose_release)" != "${resolved_release}" ]; then
        download_compose
    fi
    verify_compose_release
    message "Pulling Datagrok ${resolved_release} images (this can take a while depending on your Internet connection speed)"
    compose pull
}

function datagrok_start() {
    if ! check_installation; then
        datagrok_install
    fi
    resolve_release
    verify_compose_release
    # The tag moved since this image was pulled; take the new one so the running server
    # matches the compose file about to configure it.
    if [ "${image_stale}" = true ]; then
        message "${DATAGROK_VERSION} has moved to ${resolved_release}; pulling"
        compose pull
    fi
    message "Starting Datagrok containers"
    compose up -d
    local rc=0
    wait_for_start || rc=$?
    if [ "${rc}" -ne 0 ]; then
        exit "${rc}"
    fi
    report_started
}

# Copies a named volume of the installation into an archive, through a short-lived container.
function backup_volume() {
    docker run --rm --entrypoint tar -v "${project_name}_$1:/volume:ro" -v "$2:/backup" \
        "${helper_image}" czf "/backup/$3" -C /volume .
}

function restore_volume() {
    docker run --rm --entrypoint sh -v "${project_name}_$1:/volume" -v "$2:/backup:ro" \
        "${helper_image}" -c "find /volume -mindepth 1 -delete && tar xzf /backup/$3 -C /volume"
}

# The database image has tar and a shell, and is already on disk: no extra image to pull.
function find_helper_image() {
    helper_image=$(docker inspect --format '{{.Config.Image}}' "$(compose ps -q db | head -1)")
}

# backup [directory] — the database (with its roles), the file storage and the configuration
# (server keys included). The server is stopped meanwhile so that the three agree.
# With "keep-stopped" as the second argument the server is left stopped.
function datagrok_backup() {
    if ! check_installation || [ -z "$(compose ps -a -q db 2>/dev/null)" ]; then
        message "The Datagrok installation was not found. Nothing to back up."
        return 1
    fi
    local dir="${1:-${backups_dir}/$(date +%Y%m%d-%H%M%S)}" was_running=false
    mkdir -p "${dir}"
    dir=$(cd -- "${dir}" && pwd)
    if [ -n "$(compose ps -q --status running datagrok 2>/dev/null)" ]; then
        was_running=true
        message "Stopping the Datagrok server for a consistent backup"
        compose stop datagrok
    fi
    compose up -d db
    wait_for_db
    find_helper_image
    message "Backing up the database"
    compose exec -T db pg_dumpall -U "${db_admin}" --roles-only > "${dir}/roles.sql"
    compose exec -T db pg_dump -U "${db_admin}" -Fc "${db_name}" > "${dir}/database.dump"
    message "Backing up files and configuration"
    backup_volume datagrok_data "${dir}" data.tar.gz
    backup_volume datagrok_cfg "${dir}" cfg.tar.gz
    {
        echo "date=$(date -u +%Y-%m-%dT%H:%M:%SZ)"
        echo "image=$(docker inspect --format '{{.Config.Image}}' "$(server_container)" 2>/dev/null || true)"
        echo "release=$(compose_release)"
    } > "${dir}/backup.info"
    last_backup_dir="${dir}"
    message "Backup saved to ${dir}"
    if [ "${was_running}" = true ] && [ "${2:-}" != "keep-stopped" ]; then
        compose start datagrok
    fi
}

# restore [directory] — puts the database, files and configuration back from a backup (the latest
# one by default). The current state is backed up first, so a restore can itself be undone.
function datagrok_restore() {
    local dir="${1:-}"
    if [ -z "${dir}" ]; then
        # The latest regular backup: names start with the year; before-restore-* copies are not taken by default.
        dir=$(ls -d "${backups_dir}"/[0-9]*/ 2>/dev/null | sort | tail -1)
    fi
    if [ -z "${dir}" ] || [ ! -f "${dir%/}/database.dump" ]; then
        error "No backup found"
        message "Usage: ${script_name} restore <backup directory>   (backups are kept in ${backups_dir})"
        exit 255
    fi
    dir=$(cd -- "${dir}" && pwd)
    if ! check_installation || [ -z "$(compose ps -a -q db 2>/dev/null)" ]; then
        error "The Datagrok installation was not found: run '${script_name} install' and '${script_name} start' first"
        exit 255
    fi
    message "Backup: ${dir}"
    cat "${dir}/backup.info" 2>/dev/null || true
    if [ "${assume_yes}" != true ] && ! user_query_yn "This replaces the current database, files and configuration with that backup. Continue?"; then
        exit 1
    fi
    if [ "${do_backup}" != "no" ]; then
        message "Saving the current state first"
        datagrok_backup "${backups_dir}/before-restore-$(date +%Y%m%d-%H%M%S)" keep-stopped
    fi
    compose stop datagrok
    compose up -d db
    wait_for_db
    find_helper_image
    message "Restoring the database"
    # Roles that already exist are reported and skipped.
    compose exec -T db psql -U "${db_admin}" -d postgres -q < "${dir}/roles.sql" >/dev/null 2>&1 || true
    compose exec -T db psql -U "${db_admin}" -d postgres -q -v ON_ERROR_STOP=1 \
        -c "drop database if exists \"${db_name}\" with (force)"
    compose exec -T db pg_restore -U "${db_admin}" -d postgres --create --exit-on-error < "${dir}/database.dump"
    message "Restoring files and configuration"
    restore_volume datagrok_data "${dir}" data.tar.gz
    restore_volume datagrok_cfg "${dir}" cfg.tar.gz
    message "Restored. The server is stopped."
    local release
    release=$(grep -E '^release=' "${dir}/backup.info" 2>/dev/null | sed 's/^release=//')
    if [ -n "${release}" ] && [ "${release}" != "$(compose_release)" ]; then
        message "The backup was taken on ${release}. Start that version:"
        message "  DATAGROK_VERSION=${release} ${script_name} update --no-backup"
    else
        message "Start it with: ${script_name} start"
    fi
}

# update — pulls the release DATAGROK_VERSION names and starts it; the new server migrates the
# database before it serves. Asks whether to back up first.
# update --dry-run -- shows the database migrations the release would apply, with their scripts.
# The new image runs once against the database in the migrate-dry-run mode: nothing is changed,
# and the running server and the installed compose file are not touched.
function datagrok_update_dry_run() {
    local installed_compose="${compose_config_path}" rc=0
    if [ -z "$(compose ps -q --status running db 2>/dev/null)" ]; then
        compose up -d db
        wait_for_db
    fi
    compose_config_path="${compose_config_path%.yaml}.dry-run.yaml"
    download_compose
    message "Database migrations of ${resolved_release} (dry run: nothing is changed)"
    compose run --rm --no-deps -T -e GROK_MODE=migrate-dry-run datagrok || rc=$?
    rm -f "${compose_config_path}"
    compose_config_path="${installed_compose}"
    if [ "${rc}" -ne 0 ]; then
        error "The dry run failed"
        message "Older Datagrok images have no dry run mode."
    fi
    return "${rc}"
}

function datagrok_update() {
    resolve_release
    if [ "${dry_run}" = true ]; then
        datagrok_update_dry_run
        return
    fi
    if [ -z "${do_backup}" ]; then
        if [ "${assume_yes}" = true ] || [ ! -t 0 ]; then
            do_backup=yes
        elif user_query_yn_default_yes "Back up the database and files before updating? Database migrations only go forward: a backup is the way back"; then
            do_backup=yes
        else
            do_backup=no
        fi
    fi
    if [ "${do_backup}" = yes ]; then
        datagrok_backup "" keep-stopped || message "Continuing without a backup"
    fi
    download_compose
    message "Updating Datagrok to ${resolved_release}"
    compose pull
    compose up -d --force-recreate
    local rc=0
    wait_for_start || rc=$?
    if [ "${rc}" -ne 0 ]; then
        exit "${rc}"
    fi
    report_started
    message "Removing old images"
    docker image prune -f
}

function datagrok_status() {
    compose ps -a
    if compose exec -T db pg_isready -U "${db_admin}" >/dev/null 2>&1; then
        local failed
        failed=$(compose exec -T db psql -U "${db_admin}" -d "${db_name}" -At -F ' | ' \
            -c "select name, result, coalesce(error, '') from db_ups where result in ('error', 'started') order by date" 2>/dev/null | tr -d '\r' || true)
        echo
        if [ -n "${failed}" ]; then
            error "Database migrations that did not finish"
            echo "${failed}"
        else
            message "Database migrations: none failed"
        fi
    fi
}

function datagrok_stop() {
    if ! check_installation; then
        message "The Datagrok installation not found. Nothing to stop."
        exit 255
    fi
    message "Stopping Datagrok containers"
    compose stop
    compose rm -f
}

function datagrok_reset() {
    if ! check_installation; then
        message "The Datagrok installation not found. Nothing to reset."
        exit 255
    fi
    if user_query_yn "This action will stop Datagrok, remove all user settings, data and installed packages. Are you sure?"; then
        compose stop
        compose down --volumes
    fi
}

function datagrok_purge() {
    if ! check_installation; then
        message "The Datagrok installation not found. Nothing to remove."
        exit 255
    fi
    if user_query_yn "This action will stop Datagrok and COMPLETELY remove Datagrok installation. Are you sure?"; then
        compose down --volumes
        docker rmi $(docker images -q datagrok/*)
    fi
}

function usage() {
    cat >&2 <<EOF
usage: $script_name [command] [options]

commands:
  start (default)   install if needed, start, and wait until the server answers
  install           download the compose file and pull the images
  update            pull DATAGROK_VERSION and start it; asks whether to back up first
  backup [dir]      back up the database, files and configuration (default: backups/<time>)
  restore [dir]     restore a backup (default: the latest); the current state is saved first
  status            containers, and database migrations that failed
  logs [args]       server log (docker compose logs arguments, e.g. --tail 200 -f)
  stop              stop the containers
  compose <args>    run any docker compose command against this installation
  reset | purge     remove data | remove everything
  version           show what DATAGROK_VERSION resolves to

options (any command; they are passed to every docker compose call):
  -f, --file FILE       an additional compose file (repeatable), e.g. your overrides
      --env-file FILE   an environment file for docker compose
  -e, --env NAME=VALUE  set an environment variable (repeatable)
      --backup          update: back up without asking
      --no-backup       update, restore: do not back up
      --dry-run         update: only show the database migrations the release would apply,
                        with their scripts; nothing is changed
  -y, --yes             do not ask questions (update backs up, restore proceeds)

environment:
  DATAGROK_VERSION      any tag of datagrok/datagrok (default ${datagrok_default_version}):
                          latest         newest stable release
                          <X.Y.Z>        that exact release
                          <X.Y.Z>-rc     that release candidate
                          bleeding-edge  latest build from master
  DATAGROK_PORT         port of the server on this machine (default 8080)
  DATAGROK_COMPOSE_FILES  additional compose files, space-separated (same as -f)
  DATAGROK_START_TIMEOUT  seconds to wait for the server (default 1800)
  DATAGROK_NO_BROWSER     set to any value to not open the browser

  The compose file is taken from the branch the chosen image was built from,
  so the configuration always matches the images.

exit codes: 0 ok, 3 the server did not start (a failed database migration is reported
with its error), 1 the server container stopped, 2 still starting after the timeout.
EOF
}

# === Main part of the script starts from here ===
command=""
args=()
while [ $# -gt 0 ]; do
    case "$1" in
    -f | --file)
        extra_compose_args+=(-f "$2")
        shift 2
        ;;
    --env-file)
        extra_compose_args+=(--env-file "$2")
        shift 2
        ;;
    -e | --env)
        export "$2"
        shift 2
        ;;
    -y | --yes)
        assume_yes=true
        shift
        ;;
    --backup)
        do_backup=yes
        shift
        ;;
    --no-backup)
        do_backup=no
        shift
        ;;
    --dry-run)
        dry_run=true
        shift
        ;;
    *)
        if [ -z "${command}" ]; then
            command="$1"
            shift
            # logs and compose take the rest of the line as it is
            if [ "${command}" = "logs" ] || [ "${command}" = "compose" ]; then
                args=("$@")
                break
            fi
        else
            args+=("$1")
            shift
        fi
        ;;
    esac
done
for f in ${DATAGROK_COMPOSE_FILES:-}; do
    extra_compose_args+=(-f "$f")
done
datagrok_local_url="http://localhost:${DATAGROK_PORT:-8080}/"

case "${command}" in
help | "-h" | "--help")
    usage
    exit 1
    ;;
esac

check_docker
check_docker_daemon

case "${command}" in
install) datagrok_install ;;
start | "") datagrok_start ;;
stop) datagrok_stop ;;
reset) datagrok_reset ;;
update) datagrok_update ;;
backup) datagrok_backup "${args[0]:-}" ;;
restore) datagrok_restore "${args[0]:-}" ;;
status) datagrok_status ;;
logs) compose logs "${args[@]}" datagrok ;;
compose) compose "${args[@]}" ;;
purge) datagrok_purge ;;
version)
    resolve_release
    echo "${DATAGROK_VERSION} -> ${resolved_release} (${resolved_ref})"
    ;;
*)
    error "Unknown command: ${command}"
    usage
    exit 1
    ;;
esac
