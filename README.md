# LigandSeek

LigandSeek uses a cryo-EM density map and a list of candidate SMILES to find ligand-binding regions, score candidate identities, and generate ranked three-dimensional poses.

## Install

LigandSeek runs on Linux x86-64 with an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The large examples are sized for a GPU with 80 GB of memory.

**1. Clone the repository.** Install on a machine with internet access. On a cluster, choose an installation directory that is accessible at the same path on the GPU nodes.

```bash
git clone --branch main https://github.com/Hongen-Peng-20041201/LigandSeek.git
cd LigandSeek
```

**2. Install the Python environments, external tools, and models.** If you have read and accept the [UCSF Chimera noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin), choose **one** of the commands below. For an existing Chimera installation or a custom directory, see the [installation guide](install/README.md).

**Hugging Face mirror** (recommended for users in mainland China)

```bash
HF_ENDPOINT=https://hf-mirror.com bash install.sh --accept-chimera-noncommercial-license
```

**Official Hugging Face endpoint** (default when `HF_ENDPOINT` is unset)

```bash
bash install.sh --accept-chimera-noncommercial-license
```

The third-party mirror changes only where the installer requests IBM SMI-TED files. Both options use the same model revision and SHA-256 checksums. Downloads from GitHub, PyTorch, and UCSF use their usual sources.

**3. Load LigandSeek after installation succeeds.** Wait for `Installed.` before running these commands. In a new shell, repeat the `source` command. If installation stops early, see [Troubleshooting](install/README.md#troubleshooting).

```bash
source "$HOME/.local/ligandseek/environment.sh"
ligandseek --help
```

## Run an example

Start in the repository root. On a cluster, run `bash run.hsh` on a GPU compute node with the LigandSeek environment loaded.

```bash
cd Big_Instance/9pxm
curl -fLO https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.0.0/9pxm.tar.gz
tar -xzf 9pxm.tar.gz
bash run.hsh
```

The installer and examples use the [v1.0.0 release assets](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0). For each example, extract the matching archive in its example directory and run `bash run.hsh` there. The release provides `SHA256SUMS` for checking downloads.

| Directory | Example directories |
| --- | --- |
| `Big_Instance` | `9pxm`, `5jul`, `9k5e`, `9bjj` |
| `Findings` | `5jzc`, `8pqv`, `9oul` |

`input/` contains the prepared sample and source materials, `reference/` contains deposited structures, and `output/` contains the supplied predictions. Running the example regenerates its prediction directory. The 9OUL example runs Build with a supplied site and identity. Its predictions are under `output/seed_43200000/`. The 9K5E source map is in the separate `9k5e-map.tar.gz` archive. Extract it in the same directory if you need the original map.

## Use your own map

Create `raw.json` next to your input files. The [user guide](GUIDE.md) shows a complete example and explains receptor choices, stage commands, and result files.

```bash
ligandseek run raw.json --output result
```

Find and Build dataset memberships are listed in [the user guide](GUIDE.md#dataset-splits). The LigandSeek source and weights are under [Apache-2.0](LICENSE) and [CC BY 4.0](WEIGHTS_LICENSE.md), respectively. [Third-party components](install/THIRD_PARTY.md) retain their own terms.
