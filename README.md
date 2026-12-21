# LigandSeek

LigandSeek uses a cryo-EM density map and a list of candidate SMILES to find ligand-binding regions, score candidate identities, and generate ranked three-dimensional poses.

## Install

LigandSeek runs on Linux x86-64 with an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The large examples are sized for a GPU with 80 GB of memory.

For advanced options or troubleshooting, see the [installation guide](install/README.md).

**1. Clone the repository** on a machine with internet access.

```bash
git clone --branch main https://github.com/Hongen-Peng-20041201/LigandSeek.git
cd LigandSeek
```

**2. Install LigandSeek.** The installer puts the Python environments, tools, and models in `~/.local/ligandseek/` by default. On a cluster, make sure the GPU nodes can access this directory at the same path.

If you have read and accept the [UCSF Chimera noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin), choose **one** of the commands below.

**Hugging Face mirror** (recommended for users in mainland China)

```bash
HF_ENDPOINT=https://hf-mirror.com bash install.sh --accept-chimera-noncommercial-license
```

**Official Hugging Face endpoint** (default when `HF_ENDPOINT` is unset)

```bash
bash install.sh --accept-chimera-noncommercial-license
```

The third-party mirror applies only to IBM SMI-TED downloads. Both options use the same model revision and SHA-256 checksums.

**3. Load LigandSeek.** Wait for the installer to print `Installed.` before running these commands.

```bash
source "$HOME/.local/ligandseek/environment.sh"
ligandseek --help
```

Repeat the `source` command in each new shell.

## Run an example

The [v1.1.0 release](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.1.0) provides seven examples and `SHA256SUMS`. The installer still uses the [v1.0.0 model files](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0).

Start with 9PXM. From the repository root, download and extract the archive.

```bash
cd Big_Instance/9pxm
curl -fLO https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.1.0/9pxm.tar.gz
tar -xzf 9pxm.tar.gz
```

You can [visualize the supplied predictions](visualization/README.md) immediately. To regenerate them, run the following command in `Big_Instance/9pxm/` on a GPU node with the LigandSeek environment loaded. **This replaces the supplied `predictions/` directory.**

```bash
bash run.hsh
```

To limit the example to 8 logical CPUs, use `LIGANDSEEK_CPU=8 bash run.hsh`. For a direct command, add `--cpu 8`. See [CPU limits](ADVANCED_GUIDE.md#cpu-limits) for cluster settings.

To inspect the results, [export a portable folder and open `open.py` in ChimeraX](visualization/README.md). See the [large examples](Big_Instance/README.md) for 5JUL, 9K5E and 9BJJ or the [findings](Findings/README.md) for 5JZC, 8PQV and 9OUL.

## Use your own map

Place your raw map and `raw.json` in a task directory and run LigandSeek end-to-end. The [user guide](GUIDE.md) shows a complete 9BJJ walkthrough covering input layout, preparation, inference and visualization. See the [advanced usage guide](ADVANCED_GUIDE.md) for staged workflows, manual `decisions.json` overrides, and full CLI options.

```bash
ligandseek run raw/raw.json --output .
```

The LigandSeek source and weights are under [Apache-2.0](LICENSE) and [CC BY 4.0](WEIGHTS_LICENSE.md), respectively. [Third-party components](install/THIRD_PARTY.md) retain their own terms.
