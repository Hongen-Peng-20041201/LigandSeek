# Third-party components

LigandSeek's source and model weights have separate [code](../LICENSE) and [weights](../WEIGHTS_LICENSE.md) licenses. The following components retain their own terms.

| Component | Release use and upstream source |
| --- | --- |
| CryoAtom2 2.1.1 | The installer retrieves [CryoAtom2](https://github.com/YangLab-SDU/CryoAtom/tree/856e250df7b784b854b892f1b619d32d51188cef) and its official weights, including the required [ESM-2](https://github.com/facebookresearch/esm) and [RNA-FM](https://github.com/ml4bio/RNA-FM) assets. |
| SMI-TED Light 289M | [IBM publishes the encoder, vocabulary, and weights](https://huggingface.co/ibm-research/materials.smi-ted/tree/414c3ea0a8603ef49d1c5bb3db336e09877c01ce) under Apache-2.0. |
| UCSF Chimera Classic 1.19 | Build 42556 is retrieved at installation or supplied by the user under the [UCSF noncommercial license](https://www.cgl.ucsf.edu/chimera/cgi-bin/secure/chimera-get.py?file=linux_x86_64_osmesa/chimera-1.19-linux_x86_64_osmesa.bin). |
| Point Transformer V3 | Find uses [Point Transformer V3](https://github.com/Pointcept/PointTransformerV3/blob/main/LICENSE) under CC BY-NC 4.0. |
| PocketXMol, PoseBusters, and GVP | The scientific archive credits [PocketXMol](https://github.com/pengxingang/PocketXMol), [PoseBusters](https://github.com/maabuu/posebusters), and [GVP](https://github.com/drorlab/gvp-pytorch). |
| Emap2lig | The chemistry library includes adapted sources from [Emap2lig](https://github.com/KiharaLab/Emap2lig) under GPL-3.0. |
| FlashAttention 2.8.3 | The native archive provides a CPython 3.10 build for PyTorch 2.4.1+cu121. See the [BSD 3-Clause notice](notices/flash-attention.BSD-3-Clause.txt). |
| pytorch-fast-transformers 0.4.0 | The native archive provides a CPU build for SMI-TED. See the [MIT notice](notices/fast-transformers.MIT.txt). |
| wwPDB Chemical Component Dictionary | The release provides the component dictionary and cached templates. See the [wwPDB terms](https://www.wwpdb.org/about/usage-policies). |

See [scientific library sources](notices/runtime-sources.md) for attribution and file provenance. Conda and pip packages retain their own licenses.
