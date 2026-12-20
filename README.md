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

The [v1.0.0 release](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0) provides the model files used by the installer, sample archives, and `SHA256SUMS` for verifying downloads.

Start with 9PXM. From the repository root, download and extract the archive.

```bash
cd Big_Instance/9pxm
curl -fLO https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.0.0/9pxm.tar.gz
tar -xzf 9pxm.tar.gz
```


To regenerate the predictions, run the following command in `Big_Instance/9pxm/` with the LigandSeek environment loaded. On a cluster, use a GPU compute node. This replaces the supplied predictions in `output/`.

```bash
bash run.hsh
```

To limit the example to 8 logical CPUs, use `LIGANDSEEK_CPU=8 bash run.hsh`. For a direct command, add `--cpu 8`. See [CPU limits](ADVANCED_GUIDE.md#cpu-limits) for cluster settings.

You can [visualize the supplied predictions in ChimeraX](visualization/README.md) at any stage and save a portable session with embedded maps. For the other examples in `Big_Instance/`, replace `9pxm` with `5jul`, `9k5e`, or `9bjj` in the commands above. The original 9K5E map is available separately as `9k5e-map.tar.gz`. You can run and visualize 9K5E without it. For directory details and rerun notes across all four examples, see the [examples guide](Big_Instance/README.md).

## Use your own map

Place your raw map and `raw.json` in a task directory and run LigandSeek end-to-end. The [user guide](GUIDE.md) shows a complete 9BJJ walkthrough (input layout, preparation, end-to-end inference, and visualization); see the [advanced usage guide](ADVANCED_GUIDE.md) for staged workflows, manual `decisions.json` overrides, and full CLI options.

```bash
ligandseek run raw/raw.json --output .
```

The LigandSeek source and weights are under [Apache-2.0](LICENSE) and [CC BY 4.0](WEIGHTS_LICENSE.md), respectively. [Third-party components](install/THIRD_PARTY.md) retain their own terms.
