# Reproducing the findings

These analyses compare LigandSeek predictions with structures deposited at different times for the same cryo-EM map. Each archive includes the early structure (`reference/old.cif`), the later structure (`reference/reference.cif`), and the predictions.

## What to compare

**5JZC and 8PQV — Recovering missing ligands**

Both analyses run Find, Match, and Build with a receptor reconstructed by CryoAtom2. Compare the predicted sites, identities, and poses with the ligands added in the later structures.

- **5JZC (RAD51)** — ANP was the only candidate. The later structure, 5NP7, contains seven ANP molecules absent from 5JZC.
- **8PQV (dynein-1)** — The candidates were ADP, ANP, and ATP. Version 2.0 contains four nucleotides absent from v1.1, including ADP at A4701.

**9OUL — Refining a known ligand pose**

The binding site and ligand identity were already known, so this analysis runs only Build. It uses the receptor and binding-site centre from 9OUL v1.3 and the identity of DEG-47 (A1CEK) at C503. Compare the early pose and the model's top five poses with the revised pose in v2.0.

## Download the data

From the repository root, set `id` to `5jzc`, `8pqv`, or `9oul` and download the corresponding [v1.1.0 archive](https://github.com/Hongen-Peng-20041201/LigandSeek/releases/tag/v1.1.0).

```bash
id=5jzc
release=https://github.com/Hongen-Peng-20041201/LigandSeek/releases/download/v1.1.0
curl -fL "$release/$id.tar.gz" -o "Findings/$id/$id.tar.gz" &&
  tar -xzf "Findings/$id/$id.tar.gz" -C "Findings/$id"
```

You can [visualize the supplied predictions in ChimeraX](../visualization/README.md) immediately. Use `Findings/5jzc`, `Findings/8pqv`, or `Findings/9oul` as the sample directory.

## Regenerate the predictions

Each script reads `prepared/sample.json` and **replaces the supplied `predictions/` directory**. Move that directory aside first if you want to keep it. For 9OUL, `prepared/known_site.json` and `prepared/known_site_decision.json` supply the known site and docking decision. No Find or Match results are expected.

After [installing LigandSeek](../README.md#install), run the following commands from the repository root on a GPU node. Set `id` to the same value you used for the download.

```bash
id=5jzc
source "$HOME/.local/ligandseek/environment.sh" &&
  (cd "Findings/$id" && bash run.hsh)
```
