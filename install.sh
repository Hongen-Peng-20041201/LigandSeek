#!/usr/bin/env bash
# 从同一份源码和固定附件安装公开的 Prepare + Infer, 用法见 install/README.md.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
prefix=${LIGANDSEEK_PREFIX:-"$HOME/.local/ligandseek"}
assets= find_dir= match_dir= build_dir= models_root=${LIGANDSEEK_MODELS:-}
find_python=${LIGANDSEEK_FIND_PYTHON:-}
chem_python=${LIGANDSEEK_PREPARE_PYTHON:-}
build_python=${LIGANDSEEK_BUILD_PYTHON:-}
ca2_python=${LIGANDSEEK_CA2_PYTHON:-}
smi_python=${LIGANDSEEK_SMITED_PYTHON:-}
smi_model=${LIGANDSEEK_SMITED_MODEL:-}
chimera=${LIGANDSEEK_CHIMERA:-}
accept_license=0
while (($#)); do
    case "$1" in
        --prefix) prefix=$2 ;;
        --assets) assets=$2 ;;
        --models) models_root=$2 ;;
        --find) find_dir=$2 ;;
        --match) match_dir=$2 ;;
        --build) build_dir=$2 ;;
        --find-python) find_python=$2 ;;
        --chemistry-python) chem_python=$2 ;;
        --build-python) build_python=$2 ;;
        --cryoatom-python) ca2_python=$2 ;;
        --smi-ted-python) smi_python=$2 ;;
        --smi-ted-model) smi_model=$2 ;;
        --chimera) chimera=$2 ;;
        --accept-chimera-noncommercial-license) accept_license=1; shift; continue ;;
        -h|--help) cat "$root/install/README.md"; exit 0 ;;
        *) printf 'Unknown option: %s\n' "$1" >&2; exit 2 ;;
    esac
    shift 2
done
# 与 environment.sh 的运行条件一致，避免把用户目录或其他环境中的包当作已安装依赖。
export PYTHONNOUSERSITE=1
unset PYTHONPATH
mkdir -p "$prefix"
prefix=$(cd "$prefix" && pwd)
printf 'Installing LigandSeek in %s\n' "$prefix" >&2
exec 9>"$prefix/.install.lock"
flock -x 9
release=v1.0.0
base_url="https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/$release"
cache="$prefix/downloads/$release"
models="$prefix/models"
mkdir -p "$cache" "$models" "$prefix/envs" "$prefix/bin"
export CONDA_PKGS_DIRS=${CONDA_PKGS_DIRS:-"$prefix/downloads/conda"}
export PIP_CACHE_DIR=${PIP_CACHE_DIR:-"$prefix/downloads/pip"}
scratch=$(mktemp -d "$prefix/.install.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT

# 日志写入标准错误, 避免混入 choose_python 等命令替换返回的路径.
progress() {
    printf '%s\n' "$*" >&2
}

# 跟随重定向时只采用最后一组响应头. Retry-After 可以是十进制秒数或 HTTP 日期.
smi_retry_delay() {
    local headers=$1 fallback=$2 after when delay
    after=$(awk '
        /^HTTP\// { value = "" }
        tolower($0) ~ /^retry-after:/ {
            sub(/^[^:]+:[[:space:]]*/, "")
            sub(/[[:space:]]+$/, "")
            value = $0
        }
        # 超长秒数只需判断是否超限, 避免直接交给 Bash 做整数运算.
        END {
            if (value ~ /^[0-9]+$/) value = (value + 0 > 300 ? 301 : value + 0)
            print value
        }
    ' "$headers") || return 1
    if [[ $after =~ ^[0-9]+$ ]]; then
        delay=$after
    elif [[ $after =~ ^[A-Za-z]{3}.*[0-9]{2}:[0-9]{2}:[0-9]{2} ]] && when=$(LC_ALL=C date -u -d "$after" +%s 2>/dev/null); then
        delay=$((when - $(date +%s)))
        if (( delay < 0 )); then delay=0; fi
    else
        delay=$fallback
    fi
    if (( delay > 300 )); then
        progress "Retry-After exceeds 300 seconds. Please retry the installation later."
        return 1
    fi
    printf '%s\n' "$((delay + 2 + RANDOM % 9))"
}

# curl 7.29 的 --fail 可能在读到 Retry-After 前退出. 先取最终状态码, 只有 2xx 才允许 fetch 移交文件.
# 三个 SMI-TED 文件各自最多重试三次, 由同一循环处理限流和临时故障, 不叠加 curl 的内置重试.
smi_ted_transfer() {
    local headers="$scratch/smi.headers" status rc attempt delay
    for attempt in 0 1 2 3; do
        rc=0
        status=$(curl --retry 0 --dump-header "$headers" --write-out '%{http_code}' "$@") || rc=$?
        if (( rc == 0 )); then
            case "$status" in
                2??) return 0 ;;
                429) progress "HTTP 429: SMI-TED download rate limit reached." ;;
                408|500|502|503|504|522|524) progress "Temporary HTTP error $status." ;;
                *) progress "Unexpected HTTP status $status for SMI-TED."; return 22 ;;
            esac
            rc=22
        elif (( rc != 28 )); then
            return "$rc"
        fi
        if (( attempt == 3 )); then
            progress "SMI-TED download failed after 3 retries. Please retry the installation later."
            return "$rc"
        fi
        if [[ $status == 429 ]]; then
            delay=$(smi_retry_delay "$headers" "$((30 << attempt))") || return 22
        else
            delay=$((1 << attempt))
        fi
        progress "Retrying in $delay seconds ($((attempt + 1))/3)."
        sleep "$delay" || return $?
    done
}

# 仅显示资源名和初始主机, 不打印可能带有凭据或签名的完整 URL.
download() {
    local name=$1 url=$2 host meter=--silent rc
    local -a transfer
    shift 2
    host=${url#*://}
    host=${host%%[/?#]*}
    host=${host##*@}
    progress "Downloading $name from $host"
    if [[ -t 2 ]]; then meter=--progress-bar; fi
    if [[ "$url" == */ibm-research/materials.smi-ted/resolve/* ]]; then
        transfer=(smi_ted_transfer --show-error "$meter")
    else
        transfer=(curl --fail --show-error "$meter" --retry 3)
    fi
    "${transfer[@]}" "$@" "$url" || {
        rc=$?
        progress "Failed to download $name from $host (curl exit code $rc)."
        case "$rc" in
            5|6|7|18|28|56)
                progress "Check network access to $host and any redirect destination."
                if [[ "$host" == huggingface.co ]]; then
                    progress "To try the SMI-TED mirror, prefix your install command with HF_ENDPOINT=https://hf-mirror.com"
                elif [[ "$host" == hf-mirror.com ]]; then
                    progress "To try huggingface.co, unset HF_ENDPOINT and omit the mirror prefix."
                fi ;;
            22) progress "Check the HTTP error above and whether the resource is available." ;;
            23) progress "Check free space, quota, and write permissions in $prefix." ;;
            35|60) progress "Check the system clock and TLS certificate configuration." ;;
            *) progress "See the curl error above and install/README.md for troubleshooting." ;;
        esac
        return "$rc"
    }
}

check_sha256() {
    local sha=$1 path=$2 name=$3
    printf '%s  %s\n' "$sha" "$path" | sha256sum --status -c - || {
        progress "SHA-256 verification failed for $name. Check the source and download the file again."
        return 1
    }
    progress "Verified SHA-256 for $name"
}

# 下载、核验与解包只发生在安装阶段. 每个归档内的首级目录与安装目录名相同.
fetch() {
    local url=$1 destination=$2 name=${3:-${1##*/}}
    download "$name" "$url" --location --connect-timeout 20 --speed-time 120 --speed-limit 512 \
        --output "$scratch/download" || return $?
    mv -f -- "$scratch/download" "$destination"
}
asset() {
    local name=$1 checksum
    if [[ -z "${inventory:-}" ]]; then
        if [[ -n "$assets" ]]; then inventory="$(cd "$assets" && pwd)/SHA256SUMS"
        else inventory="$scratch/SHA256SUMS"; fetch "$base_url/SHA256SUMS" "$inventory"; fi
    fi
    checksum=$(awk -v f="$name" '$2==f || $2=="*"f {print $1}' "$inventory")
    [[ $checksum =~ ^[0-9a-fA-F]{64}$ ]] || { echo "Missing release checksum: $name" >&2; return 1; }
    if [[ -n "$assets" ]]; then archive="$(dirname "$inventory")/$name"
    else
        archive="$cache/$name"
        if [[ ! -f "$archive" ]] || ! printf '%s  %s\n' "$checksum" "$archive" | sha256sum --status -c -; then
            fetch "$base_url/$name" "$archive"
        fi
    fi
    check_sha256 "$checksum" "$archive" "$name"
}
directory_asset() {
    local role=$1 dest=$2
    if [[ -d "$dest/$role" ]]; then
        progress "Using existing directory $dest/$role"
        return 0
    fi
    asset "$role.tar.gz"
    progress "Extracting $role.tar.gz"
    tar -xzf "$archive" -C "$scratch"
    mv -T -- "$scratch/$role" "$dest/$role"
}

# 已解压的目录可能只剩部分文件. 检查运行入口和固定资产, 不要求按需生成的 CCD 模板齐全.
check_model_files() {
    local base=$1 file failed=0
    local ada=libraries/AdaLigand/Data_Preprocessing
    local -a required=(
        find/{config.yaml,runtime.yaml,model.ckpt}
        find/calibration/{ca2,deposited}/{F2_semantic,F2_gaussian}.json
        match/BEST.pt build/{train.yml,step=24800.ckpt}
        libraries/Pocket_Plus/src/datasets/{stage1_dataset,stage1_requests}.py
        libraries/Pocket_Plus/src/inference/{artifacts,blobs,centered,checkpoint,full_map,scoring}.py
        libraries/Matcher/matcher/{data/smiles_graph,datasets/candidate_data,model/config,model/ligand_matcher,training/checkpointing}.py
        libraries/Matcher/ops/matcher/build_smiles_assets.py
        libraries/PocketXMol/docking/{assets,dataset,evaluation,sampling,smiles}.py
        "$ada"/Ori_Data/adaligand_preprocessing/external_tools/{chimera,model_cif}.py
        "$ada"/Ori_Data/adaligand_preprocessing/geometry/mrc.py
        "$ada"/Ori_Data/adaligand_preprocessing/stages/{stage_a,stage_c/constants,stage_c/pipeline,stage_c/receptor}.py
        "$ada"/Ori_Data_upgrade/ligand_language_model/{artifacts,encode_smi_ted,model_results}.py
        ccd/components.cif.gz
    )
    for file in "${required[@]}"; do
        if [[ ! -f "$base/$file" || ! -r "$base/$file" || ! -s "$base/$file" ]]; then
            progress "Missing, unreadable, or empty model file: $base/$file"
            failed=1
        fi
    done
    if (( failed )); then
        progress "Restore the listed files from the matching release or check your model paths and permissions."
        progress "Rerun the same installer command. See install/README.md for recovery instructions."
        return 1
    fi
}

progress "[1/6] Python environments for Find, Match, chemistry, Build, and SMI-TED"
source "$root/install/environments.sh"
source "$root/install/external.sh"
progress "[5/6] LigandSeek models, libraries, and CCD data (release assets $release)"
for role in find match build libraries ccd; do
    variable="${role}_dir"
    source_dir=${!variable:-}
    if [[ -z "$source_dir" && -n "$models_root" ]]; then source_dir="$models_root/$role"; fi
    if [[ -n "$source_dir" ]]; then
        source_dir=$(cd "$source_dir" && pwd -P) || {
            progress "Cannot access the $role model directory. Check the model path and permissions."
            exit 1
        }
        progress "Using $role from $source_dir"
        if [[ "$role" == ccd && "$source_dir" != "$models/ccd" ]]; then
            if [[ ! -d "$models/ccd" ]]; then
                cp -rL -- "$source_dir" "$scratch/ccd"
                mv -T -- "$scratch/ccd" "$models/ccd"
            fi
        elif [[ -d "$models/$role" ]]; then
            if [[ $(cd "$models/$role" && pwd -P) != "$source_dir" ]]; then
                progress "Existing $models/$role does not point to $source_dir. Check your model paths or use another --prefix."
                exit 1
            fi
        else ln -s "$source_dir" "$models/$role"; fi
    else directory_asset "$role" "$models"; fi
done
# 词典单独发布. 仅在尚未安装时取回, 已有的空文件或失效链接交给下方检查报告.
if [[ ! -e "$models/ccd/components.cif.gz" && ! -L "$models/ccd/components.cif.gz" ]]; then
    asset components.cif.gz
    cp "$archive" "$scratch/components.cif.gz"
    mv "$scratch/components.cif.gz" "$models/ccd/"
fi
progress "Checking required model files in $models"
check_model_files "$models"

# 公开的两个纯 Python 包集中放在一个目录, 各解释器可以独立复用, 无须更改用户已有环境.
progress "[6/6] Installing LigandSeek packages and writing environment.sh"
cp -R -- "$root/Infer" "$root/Prepare" "$scratch/"
"$find_python" -m pip install --no-index --no-deps --no-build-isolation --upgrade \
    --target "$prefix/packages" "$scratch/Infer" "$scratch/Prepare"
configuration="$prefix/environment.sh"
{
    printf 'export LIGANDSEEK_MODELS=%q\n' "$models"
    printf 'export LIGANDSEEK_FIND_PYTHON=%q\n' "$find_python"
    printf 'export LIGANDSEEK_PREPARE_PYTHON=%q\n' "$chem_python"
    printf 'export LIGANDSEEK_BUILD_PYTHON=%q\n' "$build_python"
    printf 'export LIGANDSEEK_CA2_PYTHON=%q\n' "$ca2_python"
    printf 'export LIGANDSEEK_SMITED_PYTHON=%q\n' "$smi_python"
    printf 'export LIGANDSEEK_SMITED_MODEL=%q\n' "$smi_model"
    printf 'export LIGANDSEEK_CHIMERA=%q\n' "$chimera"
    printf 'export PYTHONPATH=%q\n' "$prefix/packages"
    printf 'export PYTHONNOUSERSITE=1\n'
    printf 'export PATH=%q:$PATH\n' "$prefix/bin"
} > "$configuration"
printf '#!/usr/bin/env bash\nsource %q\nexec %q -m ligandseek "$@"\n' \
    "$configuration" "$find_python" > "$prefix/bin/ligandseek"
chmod +x "$prefix/bin/ligandseek"
printf 'Installed. To use this installation: source %q\n' "$configuration"
