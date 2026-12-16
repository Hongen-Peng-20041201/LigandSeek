# Install LigandSeek

LigandSeek runs on Linux x86-64. Use an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The Find environment uses FlashAttention 2.8.3. The large examples are sized for a GPU with 80 GB of memory. The LigandSeek environments use Python 3.10. Find and Match use PyTorch with CUDA 12.1, and Build uses PyTorch with CUDA 12.4. The separate CryoAtom2 environment uses Python 3.9 and PyTorch 2.1 with CUDA 11.8.

## Install from the repository

You need Git to clone the repository and Bash, curl, tar, gzip, bzip2, unzip, flock, and GNU coreutils to install LigandSeek. Allow space for the installed files and the download cache. The default installation directory is `$HOME/.local/ligandseek`.

Follow the [clone instructions](../README.md#install) and run the installer from the repository root. If you have read and accept the [UCSF Chimera noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin), choose **one** of the commands below.

**Hugging Face mirror** (recommended for users in mainland China)

```bash
HF_ENDPOINT=https://hf-mirror.com bash install.sh --accept-chimera-noncommercial-license
```

**Official Hugging Face endpoint** (default when `HF_ENDPOINT` is unset)

```bash
bash install.sh --accept-chimera-noncommercial-license
```

The first command selects a third-party mirror for this installation only. If you previously exported `HF_ENDPOINT`, run `unset HF_ENDPOINT` before using the official command. The installer requests the same IBM SMI-TED revision from either endpoint and verifies the weights, vocabulary, and encoder code against [the same SHA-256 checksums](locks/smi-ted.sha256). It never switches endpoints automatically. GitHub release assets, Python packages, Chimera, and CryoAtom2 use separate download sources.

To supply an existing licensed UCSF Chimera Classic 1.19 executable, replace `--accept-chimera-noncommercial-license` in your chosen command with `--chimera /path/to/chimera`. See [third-party notices](THIRD_PARTY.md) for the components and their terms.

When the installer prints `Installed.`, load the environment from the path it reports. For the default directory, run the following in each new shell.

```bash
source "$HOME/.local/ligandseek/environment.sh"
ligandseek --help
```

## Troubleshooting

The installer prints the current stage. For each direct download, it reports the file and source host. In an interactive terminal, curl also shows transfer progress.

- If **`environment.sh` is missing**, check that the installer finished. Cloning downloads only the source code. The installer writes this file near the end of installation. For a custom `--prefix`, use the path printed by the installer.
- If **SMI-TED fails to download** from `huggingface.co`, try the mirror command above. If the mirror is unreachable, check network access or try the official endpoint. Keep any custom installation options.
- For **other download failures**, check access to the reported host and any redirect destination. For a write error, check available space, quota, and permissions in the installation directory.
- If **checksum verification fails**, retry the download from a trusted source. For local files, check that the files and checksum list come from the same release. Keep checksum verification enabled.

### Save an installation log

To log the mirror installation, use this command **instead of** the first command above, subject to the same Chimera license. Omit `HF_ENDPOINT=https://hf-mirror.com` to use the default endpoint. This example overwrites `$HOME/ligandseek-install.log` on each run. Bash's `pipefail` preserves an installer failure even if `tee` succeeds.

```bash
(
  set -o pipefail
  HF_ENDPOINT=https://hf-mirror.com bash install.sh --accept-chimera-noncommercial-license 2>&1 | tee "$HOME/ligandseek-install.log"
)
```

To report an installation problem, include the output of `git rev-parse HEAD`, the failing stage, and the error message. Remove any private paths or credentials before sharing a log.

## Reuse a local installation

| Option | Input |
| --- | --- |
| `--prefix` | Install directory. The default is `$HOME/.local/ligandseek`. Source its `environment.sh` in future shells. |
| `--assets` | Directory containing the Release archives and `SHA256SUMS`. The installer verifies each archive it reads. |
| `--models` | Expanded model directory containing `find/`, `match/`, `build/`, `libraries/`, and `ccd/`. |
| `--find`, `--match`, `--build` | Paths to individual model directories. They take precedence over the corresponding paths inside `--models`. |
| `--find-python`, `--chemistry-python`, `--build-python`, `--cryoatom-python`, `--smi-ted-python` | Compatible Python executables for each stage or external tool. |
| `--smi-ted-model` | Expanded SMI-TED model directory containing the locked files. |
| `--chimera` | Licensed UCSF Chimera Classic 1.19 build 42556 executable. |

When supplying all interpreters, the complete model directory and CCD dictionary, the SMI-TED files, and Chimera, the installation can run offline. For default usage and examples, return to the [project README](../README.md).
