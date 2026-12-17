# Prepare a cryo-EM sample

Use Prepare to produce a receptor, experiment and simulated densities on the same grid, and a language embedding for each encodable ligand identity.

```bash
ligandseek prepare raw.json --output prepared
ligandseek infer prepared/sample.json --output predictions
```

The preparation output is portable as a directory. Its `sample.json` uses paths relative to itself. See the [user guide](../GUIDE.md#prepare-a-new-sample) for a raw input example and [prepared files](INPUTS.md) for the handoff to Infer. The Python entry point is `ligandseek_prepare.prepare_sample` in [pipeline.py](ligandseek_prepare/pipeline.py).
