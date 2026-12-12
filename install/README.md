# Install LigandSeek

LigandSeek runs on Linux x86-64. Use an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The Find environment uses FlashAttention 2.8.3. The large examples are sized for a GPU with 80 GB of memory. The LigandSeek environments use Python 3.10. Find and Match use PyTorch with CUDA 12.1, and Build uses PyTorch with CUDA 12.4. The separate CryoAtom2 environment uses Python 3.9 and PyTorch 2.1 with CUDA 11.8.

## Set up the release

You need Bash, curl, tar, gzip, bzip2, unzip, flock, and GNU coreutils. The first installation downloads model weights, Python environments, and external tools from their official sources. Allow space for the installed files and the download cache.

If you have read and accept the [UCSF Chimera noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin), run the following from the cloned release.

```bash
bash install.sh --accept-chimera-noncommercial-license
source "$HOME/.local/ligandseek/environment.sh"
```

To supply a licensed UCSF Chimera Classic 1.19 executable, use `bash install.sh --chimera /path/to/chimera`. See [third-party notices](THIRD_PARTY.md) for the components and their terms.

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
