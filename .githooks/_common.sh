# Shared by the hooks.
#
# 1. During a commit, git gives its hooks variables such as GIT_INDEX_FILE that point at the
#    commit's locked, in-progress index. Our code runs git itself (provenance records the
#    commit), and inheriting these made parallel tests hang. Clear them for the tools we run.
unset GIT_INDEX_FILE GIT_DIR GIT_WORK_TREE GIT_PREFIX
#
# 2. The project's Python (Windows or Linux/macOS virtual environment).
if [ -x .venv/Scripts/python ]; then
    PY=.venv/Scripts/python
elif [ -x .venv/bin/python ]; then
    PY=.venv/bin/python
else
    echo "hook: no .venv found; create it first (see docs/usage.md, Development set-up)" >&2
    exit 1
fi
#
# 3. Run the tests and keep their full output in a log file inside .git/ (never committed),
#    so that an intermittent failure can be read afterwards (ticket 16); the run before it
#    is kept as <hook>.previous.log. The output is also
#    shown as it runs. Usage: run_tests <hook name> [extra pytest arguments]
run_tests() {
    hook=$1
    shift
    log_dir="$(git rev-parse --git-dir)/sciagent-hooks"
    mkdir -p "$log_dir"
    log="$log_dir/$hook.log"
    status_file="$log_dir/$hook.status"
    rm -f "$status_file"
    # Keep the previous run's log too: a failure followed by a passing re-run stays readable.
    if [ -f "$log" ]; then mv "$log" "$log_dir/$hook.previous.log"; fi
    # "|| code=$?" keeps set -e from ending the block before the exit status is saved.
    { code=0; "$PY" -m pytest -q -n auto --durations=5 -rf "$@" 2>&1 || code=$?; echo "$code" > "$status_file"; } | tee "$log"
    # No status file means the run was cut off (a signal, or the log could not be written).
    status=$(cat "$status_file" 2>/dev/null || echo 1)
    if [ "$status" != "0" ]; then
        echo "hook: tests failed; the full output is in $log" >&2
        exit "$status"
    fi
}
