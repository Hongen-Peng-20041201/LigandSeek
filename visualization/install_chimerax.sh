#!/usr/bin/env bash
# 仅在用户明确接受 ChimeraX 许可时向 UCSF 请求安装包. 自备安装包和已有安装不联网.
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)
target="$root/ChimeraX"
file=1.3/linux/ChimeraX-1.3.tar.gz
endpoint=https://www.rbvi.ucsf.edu/chimerax/cgi-bin/secure/chimerax-get.py
sha256=2e95e4da2408d0dcf0540bc0f4b71cbd61eaa5d9aba92e8c94d0f341a6612734
accept=--accept-chimerax-noncommercial-license
usage="Review the UCSF license at $endpoint?file=$file
If you accept it, run: bash visualization/install_chimerax.sh $accept
For a local archive, run: bash visualization/install_chimerax.sh ARCHIVE [PATH_TO_libGLU.so.1]"

if [[ ${1:-} == --help || ${1:-} == -h ]]; then
    echo "$usage"
    exit 0
fi
if [[ -f "$target/bin/ChimeraX" && -x "$target/bin/ChimeraX" ]]; then
    echo "Reusing $target/bin/ChimeraX"
    exit 0
fi
if [[ -e "$target" || -L "$target" ]]; then
    echo "Cannot install over $target. Move it first or use --chimerax with an existing executable." >&2
    exit 1
fi
if [[ ${1:-} == "$accept" && $# == 1 ]]; then
    online=1
elif [[ $# == 1 || $# == 2 ]] && [[ $1 != -* && -f "$1" && -r "$1" ]]; then
    online=0
    archive=$1
else
    echo "$usage" >&2
    exit 2
fi

if [[ -z "${LIGANDSEEK_PREPARE_PYTHON+x}" && -z "${LIGANDSEEK_MODELS+x}" && -r "$HOME/.local/ligandseek/environment.sh" ]]; then
    source "$HOME/.local/ligandseek/environment.sh"
fi
if [[ -n "${LIGANDSEEK_PREPARE_PYTHON+x}" || -n "${LIGANDSEEK_MODELS+x}" ]]; then
    if [[ ! -f "${LIGANDSEEK_PREPARE_PYTHON:-}" || ! -x "${LIGANDSEEK_PREPARE_PYTHON:-}" || ! -d "${LIGANDSEEK_MODELS:-}" ]]; then
        echo "Incomplete LigandSeek environment. Source the environment.sh from your intended installation." >&2
        exit 1
    fi
fi
stage=$(mktemp -d "$root/.chimerax-XXXXXXXX")
trap 'rm -rf -- "$stage"' EXIT
if (( online )); then
    python=${LIGANDSEEK_PREPARE_PYTHON:-python3}
    if ! command -v "$python" >/dev/null; then
        echo "Python 3 is required for the UCSF download. Source your LigandSeek environment.sh first." >&2
        exit 1
    fi
    archive="$stage/${file##*/}"
    cookies="$stage/cookies"
    meter=--silent
    if [[ -t 2 ]]; then meter=--progress-bar; fi
    # curl 7.29 也支持这些参数. 许可应答可能直接给文件, 也可能用 HTML 刷新跳转.
    transfer=(curl --disable --fail --show-error "$meter" --location --proto '=https' --proto-redir '=https'
              --connect-timeout 20 --speed-time 120 --speed-limit 512 --retry 3 --output "$archive")
    echo "Downloading ${file##*/} from www.rbvi.ucsf.edu"
    if ! page_url=$("${transfer[@]}" --cookie-jar "$cookies" --data-urlencode "file=$file" \
            --data-urlencode choice=Accept --write-out '%{url_effective}' "$endpoint"); then
        echo "UCSF request failed. Check network access or download the archive manually from $endpoint?file=$file" >&2
        exit 1
    fi
    if [[ $(od -An -N2 -tx1 "$archive" | tr -d '[:space:]') != 1f8b ]]; then
        link=$("$python" -B - "$archive" "${page_url:-$endpoint}" <<'PY'
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
from urllib.parse import urljoin, urlsplit


class DownloadPage(HTMLParser):
    def handle_starttag(self, tag, attrs):
        fields = dict(attrs)
        if tag == "meta" and (fields.get("http-equiv") or "").strip().lower() == "refresh":
            match = re.search(r"\burl\s*=\s*(.+)", fields.get("content") or "", re.I)
            if match:
                self.link = match.group(1).strip().strip("'\"")


page = DownloadPage()
with Path(sys.argv[1]).open(encoding="utf-8", errors="replace") as response:
    page.feed(response.read(262144))
link = urljoin(sys.argv[2], page.link) if hasattr(page, "link") else ""
url = urlsplit(link)
if url.scheme != "https" or not (url.hostname or "").endswith(".ucsf.edu"):
    sys.exit("UCSF returned no usable download link. See the manual download in visualization/README.md.")
print(link)
PY
        )
        host=${link#https://}
        echo "Downloading ${file##*/} from ${host%%/*}"
        if ! "${transfer[@]}" --cookie "$cookies" "$link"; then
            echo "ChimeraX download failed. Retry the installer or use a local archive." >&2
            exit 1
        fi
    fi
    if ! printf '%s  %s\n' "$sha256" "$archive" | sha256sum --status -c -; then
        echo "SHA-256 verification failed for ${file##*/}. No files were installed." >&2
        exit 1
    fi
    echo "Verified SHA-256 for ${file##*/}"
fi

echo "Extracting ${archive##*/}"
mkdir "$stage/unpack"
tar -xf "$archive" -C "$stage/unpack" --no-same-owner
shopt -s nullglob
matches=()
for program in "$stage/unpack/bin/ChimeraX" "$stage/unpack"/*/bin/ChimeraX; do
    if [[ -f "$program" && -x "$program" ]]; then matches+=("$program"); fi
done
if [[ ${#matches[@]} -ne 1 ]]; then
    echo 'Expected a Linux archive containing one ChimeraX installation with bin/ChimeraX.' >&2
    exit 1
fi
app=${matches[0]%/bin/ChimeraX}
glu=${2:-}
if [[ -z "$glu" && -n "${LIGANDSEEK_CHIMERA:-}" ]]; then
    glu=$(dirname -- "$LIGANDSEEK_CHIMERA")/../lib/libGLU.so.1
fi
if [[ $# == 2 && ! -f "$glu" ]]; then
    echo "Cannot read $glu" >&2
    exit 1
fi
if [[ -f "$glu" ]]; then
    mkdir -p "$app/compat"
    cp -Ln -- "$glu" "$app/compat/libGLU.so.1"
fi

# 仅自动安装的版本执行无桌面自检. 先在临时目录保存小体数据, 再由独立进程复开并逐值核对.
if (( online )); then
    echo "Testing headless ChimeraX session export"
    cat > "$stage/check.py" <<'PY'
from pathlib import Path
import numpy as np
from chimerax.atomic import AtomicStructure
from chimerax.core.session import save
from chimerax.map import Volume, volume_from_grid_data
from chimerax.map_data import ArrayGridData

path = Path(__file__).with_suffix(".cxs")
values = np.zeros((3, 3, 3), dtype=np.float32)
values[1, 1, 1] = 1
if path.exists():
    maps = session.models.list(type=Volume)
    if len(maps) != 1 or not np.array_equal(maps[0].data.full_matrix(), values):
        raise RuntimeError("Embedded density did not survive session export.")
    path.with_suffix(".ok").touch()
else:
    volume = volume_from_grid_data(ArrayGridData(values), session, style="surface", show_dialog=False)
    volume.set_parameters(surface_levels=[0.5])
    volume.update_drawings()
    save(session, str(path), include_maps=True)
PY
    mkdir "$stage/home" "$stage/tmp"
    if ! (
        unset DISPLAY WAYLAND_DISPLAY
        export CUDA_VISIBLE_DEVICES=""
        export HOME="$stage/home" TMPDIR="$stage/tmp"
        export XDG_CACHE_HOME="$HOME/.cache" XDG_CONFIG_HOME="$HOME/.config" XDG_DATA_HOME="$HOME/.local/share"
        if [[ -f "$app/compat/libGLU.so.1" ]] && ! "$python" -B -c 'import ctypes; ctypes.CDLL("libGLU.so.1")' 2>/dev/null; then
            export LD_LIBRARY_PATH="$app/compat${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
        fi
        unset PYTHONHOME PYTHONPATH
        "$app/bin/ChimeraX" --nogui --exit "$stage/check.py" &&
        "$app/bin/ChimeraX" --nogui --exit "$stage/check.cxs" "$stage/check.py" &&
        test -f "$stage/check.ok"
    ) > "$stage/check.log" 2>&1; then
        tail -n 24 "$stage/check.log" >&2
        echo "ChimeraX could not save and reopen a session. See visualization/README.md for troubleshooting." >&2
        exit 1
    fi
fi
mv -Tn -- "$app" "$target"
if [[ -e "$app" ]]; then
    echo "Could not install at $target. Check for an existing directory." >&2
    exit 1
fi
echo "Installed $target/bin/ChimeraX"
