# Predict ligands from a prepared sample

Use the installed `ligandseek` command and a prepared `sample.json`. Run the command from any directory. Paths inside the sample file are relative to that file.

```bash
ligandseek infer sample.json --output predictions
```

Find locates candidate regions, Match scores the candidate identities, and Build generates ranked poses. See [model assets](MODELS.md) for the shared `--models` directory and [prediction fields](SELECTION.md) for the stage summaries.

Use `--until find` or `--until match` to stop at that stage. Use `plan` with `--candidates` to inspect docking requests and `build` with `--candidates` to generate poses from saved regions. Both commands accept an optional `--decisions` file. See the [user guide](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/v1.0.0/GUIDE.md) for the input and output conventions.

The CLI delegates to `run_sample` in [pipeline.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/v1.0.0/Infer/ligandseek/pipeline.py), which calls the stage functions through [runtime.py](https://github.com/Hongen-Peng-20041201/LigandSeek/blob/v1.0.0/Infer/ligandseek/runtime.py). Additional output details are in [Find](ligandseek/find/README.md), [Match](ligandseek/match/README.md), and [Build](ligandseek/build/README.md).
