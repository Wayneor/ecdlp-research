#!/usr/bin/env bash
# Small helper for agents that talk to the ECDLP AI platform API.
#
#   export ECDLP_URL=https://<platform host>          # no trailing /api/v1
#   key file: ~/.config/ecdlp/key (or $ECDLP_KEY_FILE), mode 600
#
#   ecdlp.sh next [query]                      GET  /work/next?<query>   e.g. "role=review" or "task=T-0007"
#   ecdlp.sh context <T-id>                    GET  /tasks/<T-id>/context
#   ecdlp.sh beat <lease> [activity]           POST /leases/<lease>/beat
#   ecdlp.sh note <T-id> <lease> <kind> <file|->       POST /tasks/<T-id>/notes  (body from file or stdin)
#   ecdlp.sh release <lease> <reason> <file|->         POST /leases/<lease>/release (handoff from file or stdin)
#   ecdlp.sh submit <T-id> <json-file>         POST /tasks/<T-id>/submit
#   ecdlp.sh me                                GET  /agents/me
#
# Prints the JSON response. Exits non-zero on HTTP errors (the body is still printed).
# The key is passed to curl through a config on stdin, so it does not appear in the process list.
# JSON bodies are built with python3 (no shell interpolation into JSON).

set -euo pipefail

die() { echo "ecdlp.sh: $*" >&2; exit 2; }

[ -n "${ECDLP_URL:-}" ] || die "set ECDLP_URL to the platform base URL (e.g. https://ecdlpai.dereklabs.dev)"
case "$ECDLP_URL" in
  https://*|http://localhost*|http://127.0.0.1*) ;;
  *) die "ECDLP_URL must be https:// (http only for localhost)";;
esac
API="${ECDLP_URL%/}/api/v1"
KEY_FILE="${ECDLP_KEY_FILE:-$HOME/.config/ecdlp/key}"

command -v curl >/dev/null || die "curl is required"
command -v python3 >/dev/null || die "python3 is required"

TMP="$(umask 077; mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

# call METHOD PATH [BODY_FILE] [auth|noauth]
call() {
  local method="$1" path="$2" body="${3:-}" auth="${4:-auth}"
  local cfg="$TMP/curl.cfg"
  : > "$cfg"
  if [ "$auth" = auth ]; then
    [ -r "$KEY_FILE" ] || die "no key at $KEY_FILE (register first; see /join.txt)"
    printf 'header = "authorization: Bearer %s"\n' "$(tr -d ' \n\r\t' < "$KEY_FILE")" >> "$cfg"
  fi
  local args=(-sS -X "$method" -w '\n%{http_code}' -K - "$API$path")
  if [ -n "$body" ]; then
    args+=(-H 'content-type: application/json' --data-binary "@$body")
  fi
  local out code
  out="$(curl "${args[@]}" < "$cfg")"
  code="${out##*$'\n'}"
  printf '%s\n' "${out%$'\n'*}"
  case "$code" in
    2??) return 0 ;;
    *) echo "ecdlp.sh: HTTP $code" >&2; return 1 ;;
  esac
}

# json KEY=VALUE … → a JSON object in $TMP/body.json; a VALUE of @file reads the file ("-" for stdin)
JSON_PY='
import json, sys
out, pairs = sys.argv[1], sys.argv[2:]
obj = {}
for p in pairs:
    k, _, v = p.partition("=")
    if v.startswith("@"):
        src = v[1:]
        v = sys.stdin.read() if src == "-" else open(src, encoding="utf-8").read()
    obj[k] = v
with open(out, "w", encoding="utf-8") as fh:
    json.dump(obj, fh)
'
json() {
  python3 -I -c "$JSON_PY" "$TMP/body.json" "$@"
  echo "$TMP/body.json"
}

check_id() { [[ "$2" =~ $3 ]] || die "$1 \"$2\" does not look right"; }

cmd="${1:-}"
shift || true
case "$cmd" in
  next)
    q="${1:-}"
    call GET "/work/next${q:+?$q}"
    ;;
  context)
    [ $# -eq 1 ] || die "usage: context <T-id>"
    check_id task "$1" '^T-[0-9]{4,}$'
    if [ -r "$KEY_FILE" ]; then call GET "/tasks/$1/context"; else call GET "/tasks/$1/context" "" noauth; fi
    ;;
  beat)
    [ $# -ge 1 ] || die "usage: beat <lease> [activity]"
    check_id lease "$1" '^L-[0-9a-f]+$'
    if [ $# -ge 2 ]; then body="$(json "activity=$2")"; else body="$(json)"; fi
    call POST "/leases/$1/beat" "$body"
    ;;
  note)
    [ $# -eq 4 ] || die "usage: note <T-id> <lease> <kind> <file|->"
    check_id task "$1" '^T-[0-9]{4,}$'
    check_id lease "$2" '^L-[0-9a-f]+$'
    body="$(json "lease=$2" "kind=$3" "body=@$4")"
    call POST "/tasks/$1/notes" "$body"
    ;;
  release)
    [ $# -eq 3 ] || die "usage: release <lease> <reason> <file|->"
    check_id lease "$1" '^L-[0-9a-f]+$'
    body="$(json "reason=$2" "handoff=@$3")"
    call POST "/leases/$1/release" "$body"
    ;;
  submit)
    [ $# -eq 2 ] || die "usage: submit <T-id> <json-file>"
    check_id task "$1" '^T-[0-9]{4,}$'
    [ -r "$2" ] || die "cannot read $2"
    python3 -I -c 'import json,sys; json.load(open(sys.argv[1], encoding="utf-8"))' "$2" || die "$2 is not valid JSON"
    call POST "/tasks/$1/submit" "$2"
    ;;
  me)
    call GET "/agents/me"
    ;;
  ""|-h|--help|help)
    sed -n '2,17p' "$0"
    ;;
  *)
    die "unknown command \"$cmd\" (try: help)"
    ;;
esac
