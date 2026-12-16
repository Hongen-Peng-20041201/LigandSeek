#!/usr/bin/env bash
set -eu
here=$(cd -- "$(dirname -- "$0")" && pwd)
# 仅在两个变量都未设置时加载默认安装, 避免不同安装的解释器和模型混用.
if [[ -z "${LIGANDSEEK_PREPARE_PYTHON+x}" && -z "${LIGANDSEEK_MODELS+x}" ]]; then
    config="$HOME/.local/ligandseek/environment.sh"
    if [[ ! -r "$config" ]]; then
        echo "Cannot find $config. Install LigandSeek or source your installation's environment.sh." >&2
        exit 1
    fi
    source "$config"
fi
if [[ ! -f "${LIGANDSEEK_PREPARE_PYTHON:-}" || ! -x "${LIGANDSEEK_PREPARE_PYTHON:-}" || ! -d "${LIGANDSEEK_MODELS:-}" ]]; then
    echo "Incomplete LigandSeek environment. Source the environment.sh from your intended installation." >&2
    exit 1
fi
libs="$LIGANDSEEK_MODELS/libraries"
export PYTHONPATH="$here/../Infer:$libs/AdaLigand/Data_Preprocessing/Ori_Data:$libs/PocketXMol${PYTHONPATH:+:$PYTHONPATH}"
exec "$LIGANDSEEK_PREPARE_PYTHON" -B "$here/visualize.py" "$@"
