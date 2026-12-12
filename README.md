# LigandSeek

LigandSeek uses a cryo-EM density map and a list of candidate SMILES to find ligand-binding regions, score candidate identities, and generate ranked three-dimensional poses.

## Install

Use a Linux x86-64 machine with an NVIDIA Ampere, Ada, or Hopper GPU and a driver that supports CUDA 12.4. The large examples are sized for a GPU with 80 GB of memory. Clone the release and follow the [installation guide](install/README.md) to set up the Python environments, model weights, and external tools.

```bash
git clone --branch v1.0.0 https://github.com/Hongen-Peng-20041201/LigandSeek.git
cd LigandSeek
```

## Run an example

Load the installation environment from the path reported by the installer. For the default installation, run the following from the repository root.

```bash
source "$HOME/.local/ligandseek/environment.sh"
cd Big_Instance/9pxm
curl -fLO https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.0.0/9pxm.tar.gz
tar -xzf 9pxm.tar.gz
bash run.hsh
```

Each example has a `run.hsh` command and a matching archive on the [release page](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.0.0). Extract the archive in its corresponding example directory and run the command there. The release provides `SHA256SUMS` for checking downloads.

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
