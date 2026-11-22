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
    echo "hook: no .venv found; create it first (see README, Development set-up)" >&2
    exit 1
fi
