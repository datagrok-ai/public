#!/bin/sh
set -e

# Started as anyone but root, the server could not drop to uid 1001 itself and would stay dumpable.
[ "$(id -u)" = 0 ] || { echo "Start the Grokky runtime as root: it drops to uid 1001 itself." >&2; exit 1; }

# Only this allowlist of the container's environment reaches the server, so no foreign or stale credential does.
exec env -i \
    PATH="$PATH" \
    HOME=/home/grok \
    CLAUDE_WORKSPACE="${CLAUDE_WORKSPACE:-/workspace}" \
    DATAGROK_API_URL="${DATAGROK_API_URL:-}" \
    HERMES_MAX_PROCESSES="${HERMES_MAX_PROCESSES:-}" \
    HERMES_IDLE_TTL_MS="${HERMES_IDLE_TTL_MS:-}" \
    HERMES_WARM_SPARES="${HERMES_WARM_SPARES:-}" \
    HERMES_READY_TIMEOUT_MS="${HERMES_READY_TIMEOUT_MS:-}" \
    HERMES_MAX_SESSIONS="${HERMES_MAX_SESSIONS:-}" \
    HERMES_COMPRESSION_THRESHOLD_TOKENS="${HERMES_COMPRESSION_THRESHOLD_TOKENS:-}" \
    HERMES_LOG_STDERR="${HERMES_LOG_STDERR:-}" \
    ${SSL_CERT_FILE:+"SSL_CERT_FILE=$SSL_CERT_FILE"} \
    ${REQUESTS_CA_BUNDLE:+"REQUESTS_CA_BUNDLE=$REQUESTS_CA_BUNDLE"} \
    ${AWS_CA_BUNDLE:+"AWS_CA_BUNDLE=$AWS_CA_BUNDLE"} \
    ${NODE_EXTRA_CA_CERTS:+"NODE_EXTRA_CA_CERTS=$NODE_EXTRA_CA_CERTS"} \
    node /app/dist/server.js
