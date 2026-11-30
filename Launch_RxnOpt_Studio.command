#!/bin/zsh
cd "$(dirname "$0")"
echo "Starting RxnOpt Chemist Studio..."
./.venv/bin/rxnopt-ui --port 8501
