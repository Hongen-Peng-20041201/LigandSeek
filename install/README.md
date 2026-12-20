# Advanced installation options and troubleshooting

**New to LigandSeek?** The [Install section of the project README](../README.md#install) covers everything you need for a standard installation. Use this guide only to customize your setup or troubleshoot a problem.

## Custom installation

Run `bash install.sh [options]` from the repository root. The options below work with either Hugging Face endpoint.

### Choose an installation directory

Cloning creates the source directory. The installer stores environments, models, tools, and download caches separately in `~/.local/ligandseek/` by default. On a cluster, choose a writable path shared by the installation machine and GPU nodes.

Use `--prefix` to change the installation directory. If you have read and accepted the [UCSF Chimera noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin), replace `/path/to/ligandseek` with your preferred location in the example below.

```bash
bash install.sh --prefix /path/to/ligandseek --accept-chimera-noncommercial-license
```

After `Installed.` appears, use the command printed by the installer in each new shell.

```bash
source /path/to/ligandseek/environment.sh
```

### Use an existing Chimera installation

For a licensed UCSF Chimera Classic 1.19 (build 42556) installation, replace `--accept-chimera-noncommercial-license` with `--chimera /path/to/chimera`. ChimeraX is a separate program used for [optional visualization](../visualization/README.md).

### Select a Hugging Face endpoint

Prefix the install command with `HF_ENDPOINT=https://hf-mirror.com` to use the third-party mirror for one installation. To return to `huggingface.co`, omit the prefix and run `unset HF_ENDPOINT` first if you previously exported it.

The installer never switches endpoints automatically. It verifies the IBM SMI-TED weights, vocabulary, and encoder against [the same SHA-256 checksums](locks/smi-ted.sha256) from either source. GitHub release assets, Python packages, Chimera, and CryoAtom2 use their own download sources.

## Reuse local files and environments

- **Downloaded archives.** Add `--assets /path/to/archives` to use local release files and their matching `SHA256SUMS`. Other dependencies may still require internet access.
- **Extracted models.** Add `--models /path/to/models` to use an existing model directory. Keep it accessible from the GPU nodes.
- **Offline installation.** Supply all five Python interpreters, the complete model directory including `ccd/components.cif.gz`, the SMI-TED files, and Chimera. See [Installer options](#installer-options) for the corresponding flags.

## Troubleshooting

The installer reports the current stage, file, and source host for direct downloads.

- **Missing `environment.sh`.** The installer creates this file near the end of installation. Check for `Installed.` and use the path it reports, especially with `--prefix`.
- **Interrupted installation.** Rerun the same command with the same installation path. The installer can reuse compatible environments and verified files.
- **Missing Python dependencies.** The installer ignores user-site packages and inherited `PYTHONPATH` during installation and checks all five interpreters. Rerun the same installer command to restore missing `python-dateutil` or `six` in a recognized, installer-managed CryoAtom2 environment. Existing versions are preserved. For other failures, check the reported interpreter and import error. Run `PYTHONNOUSERSITE=1 PYTHONPATH= /path/to/python -m pip check` with that interpreter. Repair external environments separately or provide a compatible interpreter.
- **Missing, unreadable, or empty model files.** Check the reported paths and permissions. For a standard installation, restore the affected files from the matching [release](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0) after verifying the archive against `SHA256SUMS`. For shared models, check the paths with the directory owner. Keep the rest of the installation and rerun the same command. This check covers required files and does not rehash unpacked weights.
- **`Reusing` after a fresh clone.** Cloning again leaves the installation directory intact. The installer also checks for compatible programs on your `PATH`.
- **HTTP 429 during SMI-TED downloads.** The server is rate-limiting requests. The installer retries up to three times per file. If the server requests a wait longer than five minutes or retries run out, rerun the command later.
- **Cannot reach Hugging Face or the mirror.** [Switch endpoints](#select-a-hugging-face-endpoint) and keep your other installation options.
- **Other download or write errors.** Check access to the reported host and any redirect destination. Check disk space, quota, and write permissions in the installation directory.
- **Checksum mismatch.** Download the affected file again from a trusted source. For local archives, use the checksum list from the same release. Keep verification enabled.

### Save an installation log

If you have accepted the UCSF Chimera license linked above, you can log a mirror installation with the command below. It overwrites `$HOME/ligandseek-install.log`. Bash's `pipefail` preserves the installer's exit status if `tee` succeeds.

```bash
(
  set -o pipefail
  HF_ENDPOINT=https://hf-mirror.com bash install.sh --accept-chimera-noncommercial-license 2>&1 | tee "$HOME/ligandseek-install.log"
)
```

To report an installation problem, include the output of `git rev-parse HEAD`, the failing stage, and the error message. Remove any private paths or credentials before sharing a log.

## System requirements

Use Linux x86-64 with an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The large examples are sized for 80 GB of GPU memory.

You need Git to clone the repository and Bash, curl, tar, gzip, bzip2, unzip, flock, and GNU coreutils to install LigandSeek. Allow space for both the installation and the download cache.

The installer sets up these environments automatically. The table lists key dependencies for users supplying their own interpreters.

| Environment | Python | Dependencies |
| --- | --- | --- |
| Find and Match | 3.10 | PyTorch 2.4.1 with CUDA 12.1, FlashAttention 2.8.3 |
| Chemistry | 3.10 | RDKit 2026.03.3, Gemmi 0.7.5 |
| Build | 3.10 | PyTorch 2.6.0 with CUDA 12.4, RDKit 2023.09.3 |
| SMI-TED | 3.10 | PyTorch 2.4.1 with CUDA 12.1, Transformers 4.57.6 |
| CryoAtom2 | 3.9 | PyTorch 2.1 with CUDA 11.8 |

## Installer options

| Option | Input |
| --- | --- |
| `--accept-chimera-noncommercial-license` | Download Chimera Classic after accepting the UCSF noncommercial license. |
| `--prefix` | Install directory. The default is `$HOME/.local/ligandseek`. Source its `environment.sh` in future shells. |
| `--assets` | Directory containing the Release archives and `SHA256SUMS`. The installer verifies each archive it reads. |
| `--models` | Expanded model directory containing `find/`, `match/`, `build/`, `libraries/`, and `ccd/`. |
| `--find`, `--match`, `--build` | Paths to individual model directories. They take precedence over the corresponding paths inside `--models`. |
| `--find-python`, `--chemistry-python`, `--build-python`, `--cryoatom-python`, `--smi-ted-python` | Compatible Python executables for each stage or external tool. |
| `--smi-ted-model` | Expanded SMI-TED model directory containing the locked files. |
| `--chimera` | Licensed UCSF Chimera Classic 1.19 build 42556 executable. |

See [third-party notices](THIRD_PARTY.md) for the components and their terms.
