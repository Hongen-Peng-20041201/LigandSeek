# Prepare a cryo-EM sample

Start in a task directory containing [`raw/raw.json` and its input files](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/GUIDE.md#arrange-your-input). Choose a new directory for `prepared/`.

```bash
ligandseek prepare raw/raw.json --output prepared
ligandseek infer prepared/sample.json --output predictions
```

Prepare copies the supplied receptor or builds one with CryoAtom2. It places the experimental map and simulated receptor density on a common grid. The default `adaligand` convention follows training. Set `"map_convention": "mrc"` in `raw/raw.json` to interpret a nonzero map origin as the first sample point in ångströms.

Prepare converts each distinct input SMILES once and sends the sorted, unique nonempty results to SMI-TED. The [prepared files](INPUTS.md) preserve the input order and link each original string to its model identity. Move the entire `prepared/` directory to reuse `sample.json` elsewhere.

## Reading the code

1. Start with `ligandseek_prepare.prepare_sample` and `assemble_sample` in [pipeline.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Prepare/ligandseek_prepare/pipeline.py). Follow how `raw.json` becomes `sample.json` and `prepare.json`.
2. Follow `prepare_smiles` in [chemistry.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Prepare/ligandseek_prepare/chemistry.py). In the same file, `_prepare_ccd` reads the original string and `_molecule_to_smiles` generates the model identity. If parsing or conversion fails, Prepare keeps the trimmed nonempty input.
3. Read [receptor.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Prepare/ligandseek_prepare/receptor.py) and [density.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Prepare/ligandseek_prepare/density.py) for receptor selection and map coordinates. Finish with [language.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/main/Prepare/ligandseek_prepare/language.py) for SMI-TED vectors and encoding status.
