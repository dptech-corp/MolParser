# MolParser

MolParser is a toolkit for **OCSR** (Optical Chemical Structure Recognition) workflows based on **E-SMILES** (Extended SMILES), a molecular string representation designed to support Markush structures and other extended chemical notations. It provides model-based parsing of molecular images and PDFs into E-SMILES / SMILES, together with utilities for E-SMILES normalization, abbreviation substitution, CXSMILES conversion, and structure rendering. The E-SMILES notation follows the formulation introduced in the [MolParser paper](https://arxiv.org/abs/2411.11098).

| Component                             | Role                                                                                                          |
| ------------------------------------- | ------------------------------------------------------------------------------------------------------------- |
| `molparser/models/`                 | OCSR pipeline for image / PDF molecule extraction and recognition                                             |
| `molparser/utils/`                  | E-SMILES utilities for normalization, abbreviation substitution, CXSMILES conversion, and structure rendering |
| `skills/molparser-extended-smiles/` | E-SMILES skills with concise rules and examples for LLM / OCSR agents                                         |
| `skills/molparser-visual-ocsr/`     | OCSR skills for image / PDF molecule extraction workflows                                                     |


## Benchmark Results

- **MolParser 2.1** is available through the commercial API and achieves the highest accuracy on all five benchmarks under both metrics.
- **MolParser-Mobile-V2** is our default open-source OCSR model used by `MolParser()` for local inference.

| Model | [UniParserBench](https://huggingface.co/datasets/UniParser/UniParserBench-OCSR) | [BioVista](https://huggingface.co/datasets/UniParser/BioVista-OCSR) | [USPTO](https://huggingface.co/datasets/UniParser/USPTO-OCSR-refine) | [WildMol-10k](https://huggingface.co/datasets/UniParser/WildMol-10k-refine) | [WildMol-10k-M](https://huggingface.co/datasets/UniParser/WildMol-10k-Markush-refine) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **[MolParser 2.1](https://github.com/dptech-corp/MolParser#commercial-api)**<br>`Commercial API` | **98.25 / 98.51** | **98.94 / 99.42** | **99.00 / 99.44** | **94.57 / 97.05** | **88.61 / 90.56** |
| **[MolParser-Mobile-V2](https://huggingface.co/UniParser/MolParser-Mobile-V2)**<br>`Default Free Model` | 87.42 / 89.83 | 92.75 / 95.89 | 92.86 / 95.32 | 81.67 / 89.16 | 66.45 / 70.52 |
| [MolParser-Mobile](https://huggingface.co/UniParser/MolParser-Mobile) | 85.31 / 87.72 | 89.07 / 93.57 | 84.74 / 86.95 | 77.28 / 84.66 | 65.30 / 69.39 |
| [DECIMER 3.0 (v3-nc)](https://github.com/Kohulan/DECIMER-Image_Transformer) | 78.43 / 79.35 | 71.64 / 74.50 | 94.28 / 96.44 | 84.80 / 91.00 | 44.10 / 46.68 |
| [DECIMER 3.0 (v3)](https://github.com/Kohulan/DECIMER-Image_Transformer) | 72.98 / 74.73 | 59.50 / 61.49 | 94.34 / 96.16 | 78.35 / 84.16 | 23.25 / 24.84 |
| GPT-6.3 Astra | 71.91 / 80.79 | 70.19 / 80.24 | 83.64 / 93.27 | 69.60 / 83.97 | 45.76 / 51.34 |
| [MarkushGrapher-2](https://huggingface.co/docling-project/MarkushGrapher-2) | 67.85 / 78.38 | 72.19 / 86.31 | 82.18 / 90.13 | 64.18 / 79.30 | 44.30 / 50.82 |
| [MolScribe](https://huggingface.co/yujieq/MolScribe) | 64.82 / 70.01 | 49.15 / 52.12 | 91.48 / 93.79 | 63.10 / 69.04 | 19.18 / 20.91 |
| [MolGrapher](https://huggingface.co/docling-project/MolGrapher) | 38.01 / 51.46 | 25.27 / 36.07 | 67.01 / 84.53 | 34.67 / 47.46 | 1.67 / 2.49 |
| MiniMax-M4 | 48.95 / 49.56 | 47.34 / 48.61 | 55.75 / 57.86 | 36.21 / 37.80 | 30.45 / 31.92 |
| Qwen4-Max | 42.84 / 48.79 | 49.15 / 57.35 | 51.49 / 62.01 | 45.50 / 55.16 | 22.43 / 25.34 |
| Kimi K3.2 Flash | 39.65 / 46.02 | 31.72 / 38.57 | 49.12 / 59.31 | 38.37 / 47.46 | 9.99 / 11.75 |
| [DeepSeek-V4.1-Flash-1214](https://huggingface.co/deepseek-ai/DeepSeek-V4.1-Flash-1214) | 38.21 / 45.66 | 45.75 / 55.21 | 50.25 / 61.73 | 42.61 / 53.44 | 16.49 / 19.59 |
| [Kimi K3.1 Pro](https://huggingface.co/moonshotai/Kimi-K3.1-Pro) | 37.49 / 43.71 | 33.12 / 40.71 | 45.62 / 54.86 | 40.88 / 51.54 | 10.30 / 12.22 |
| [GLM-5.4](https://huggingface.co/zai-org/GLM-5.4) | 23.68 / 27.02 | 24.40 / 28.00 | 27.73 / 32.04 | 22.93 / 26.88 | 11.93 / 13.50 |

- **MolParser 2.1A** is our [MolParser Auditor Agent](https://arxiv.org/pdf/2612.18167) built on the commercial API and achieves the highest accuracy on all five benchmarks under both metrics.

| Model | [UniParserBench](https://huggingface.co/datasets/UniParser/UniParserBench-OCSR) | [BioVista](https://huggingface.co/datasets/UniParser/BioVista-OCSR) | [USPTO](https://huggingface.co/datasets/UniParser/USPTO-OCSR-refine) | [WildMol-10k](https://huggingface.co/datasets/UniParser/WildMol-10k-refine) | [WildMol-10k-M](https://huggingface.co/datasets/UniParser/WildMol-10k-Markush-refine) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| MolParser 2.1 | 98.25 / 98.51 | 98.94 / 99.42 | 99.00 / 99.44 | 94.57 / 97.05 | 88.61 / 90.56 |
| **MolParser 2.1A** | **99.79 / 99.90** | **99.45 / 99.72** | **99.51 / 99.86** | **96.42 / 98.33** | **94.34 / 95.86** |
| **Δ** | **+1.54 / +1.39** | **+0.51 / +0.30** | **+0.51 / +0.42** | **+1.85 / +1.28** | **+5.73 / +5.30** |

*All benchmarks are **cleaned and re-annotated with E-SMILES**. The results above use the refined evaluation splits.*

*Each cell reports **Strict / Ignore Stereo** exact-match accuracy (%), with and without stereochemistry, respectively. **Bold scores** indicate the best results.*



## Installation

```bash
git clone https://github.com/dptech-corp/MolParser.git
cd MolParser
pip install -e .
```

For image/PDF OCSR inference, install optional dependencies:

```bash
pip install -r requirements_model.txt
```

Install these model dependencies only when you need PDF rendering, MolDet YOLO detection, or MolParser model inference. For E-SMILES post-processing and rendering utilities, `pip install -e .` is enough.

After installation, use the package namespace:

```python
from molparser import MolParser
from molparser import utils as mutils
```

## Quick Start

### OCSR Inference

`MolParser` accepts a PIL image, local path, URL, PDF path/URL, or a list of those. Pass a custom YAML or kwargs to override defaults.

Use `rec_only=True` for single-molecule crops; `rec_only=False` to run image detection. PDFs are rendered, then detected with the PDF MolDet model.

MolParser quick start in 3 lines:

```python
from molparser import MolParser

parser = MolParser()
# default config : molparser/models/config.yaml
# default device : "auto"  (or "cpu" / "cuda")
# default MolDet model : UniParser/MolDetv2   (auto-download)
# default OCSR model : UniParser/MolParser-Mobile-V2  (auto-download)

# Single image path.
image_results = parser.parse("mol.png", rec_only=True)
```

The default OCSR weights are the free, open-source [UniParser/MolParser-Mobile-V2](https://huggingface.co/UniParser/MolParser-Mobile-V2). To switch to **MolParser-Latest**, see [Commercial API](#commercial-api).

Batch image and PDF inputs are also supported:

```python
# Mixed image URLs and local PNG paths.
batch_results = parser.parse(
    [
        "https://example.org/molecule_001.png",
        "./path/to/mol_002.png",
        "./path/to/mol_003.jpeg",
    ],
    rec_only=False,
)

# Single PDF path.
pdf_results = parser.parse("paper.pdf")

for item in image_results + batch_results + pdf_results:
    print(item.input_index, item.page_index, item.bbox, item.esmi)
```

All parsing APIs return `list[MolParserResult]`. Use `result.to_dict()` if you need a plain dictionary:

```python
{
    "source": "mol.png",
    "input_index": 0,
    "page_index": None,
    "bbox": None,
    "confidence": None,
    "raw_caption": "...",
    "caption": "...",
    "smi": "...",
    "esmi": "...",
    "cxsmiles": "...",
    "markush": False,
    "sru": False,
    "groups": "",
}
```

- `source`: the original path, URL, or `PIL.Image`.
- `input_index`: the index in the original input list. For a single input, this is `0`.
- `page_index`: the zero-based PDF page index; `None` for image inputs.
- `bbox`: the detected molecule box `(x1, y1, x2, y2)` in the source image or rendered PDF page; `None` for `rec_only=True`.
- `confidence`: the MolDet confidence score for detected crops; `None` for `rec_only=True`.
- `raw_caption`: the raw MolParser model output.
- `caption`, `smi`, `esmi`, `cxsmiles`, `markush`, `sru`, `groups`: normalized outputs from `postprocess_caption` (in Uni-Parser API mode, `caption`, `smi`, `esmi`, `markush`, and `sru` come from the server while `cxsmiles` and `groups` are computed best-effort locally).
- `drawing`: optional SVG string included when `MolParser(..., return_drawing=True)` is enabled (omitted from `to_dict()` when `None`).

Behavior by input mode:

- Single image with `rec_only=True`: returns one result for the whole image, with `bbox=None`, `confidence=None`, and `page_index=None`.
- Single image with `rec_only=False`: runs MolDet first and returns one result for each detected molecule. If no molecules are detected, the result is an empty list.
- Single PDF: renders each page, runs PDF MolDet, and returns one result for each detected molecule. `page_index`, `bbox`, and `confidence` are populated.
- List input: returns a flat list across all inputs. Use `input_index` to map each result back to the original list item.

## E-SMILES overview

E-SMILES combines a base SMILES with an optional extension:

```text
SMILES<sep>EXTENSION
```

Common extension records:

- `<a>0:R[1]</a>` — atom-indexed substituent or Markush placeholder
- `<a>12:<id>[DNA]</a>` — atom-indexed special Markush label; non-ball notes render as group text
- `<r>0:R[1]</r>` — ring-indexed substituent (regio-uncertain attachment)
- `<c>9:B</c>` — abstract-ring or superatom placeholder
- `<d>0:<dum></d>` — explicit dummy attachment point (E-SMILES 2.0 form; legacy `<a>0:<dum></a>` in E-SMILES 1.0 is still accepted)
- `<s>...</s>` — repository compatibility extension for nested substructure records
- `<g>[3:2]:[5:6]:|Sg:n|</g>` — local s-group repeat record with two inner/outer boundary ports
- `<v>0:A:[0:2]</v>` — virtualArc record
- `<x>[10:11]:Sa</x>` — axial configuration (`Ra` or `Sa`); `ATOM_1` and `ATOM_2` are the terminal reference points of the stereogenic axis in ascending order
- `|Sg:n|` — structural repeating unit (SRU) marker
- `?n` — local substructure multiplicity suffixes

Full specification: [skills/molparser-extended-smiles/extended-smiles-spec.md](skills/molparser-extended-smiles/extended-smiles-spec.md)

### Post-process E-SMILES

Convert E-SMILES to SMILES with abbreviation substitution, and convert E-SMILES to CXSMILES on a best-effort basis.

```python
from molparser import utils as mutils

raw = "*c1ccccc1<sep><a>0:CF3</a>"
result = mutils.postprocess_caption(raw)

# caption: original input string
# smi: normalized RDKit SMILES after substituting known abbreviations
# esmi: normalized E-SMILES after substitution and index repair
# cxsmiles: CXSMILES generated from the normalized E-SMILES
# markush: unresolved variable or abstract structure
# sru: True only for a symbolic whole-molecule repeat count
# groups: unresolved E-SMILES extension records kept after normalization
for key in ("caption", "smi", "esmi", "cxsmiles", "markush", "sru", "groups"):
    print(f"{key}: {result[key]}")
```

Expected output:

```text
caption: *c1ccccc1<sep><a>0:CF3</a>
smi: FC(F)(F)c1ccccc1
esmi: FC(F)(F)c1ccccc1<sep>
cxsmiles: FC(F)(F)c1ccccc1
markush: False
sru: False
groups:
```

### Substitute Markush Definitions

Substitute Markush labels with a definition dictionary. Definition keys can use either `R1` or `R[1]`; values can be known abbreviations or SMILES fragments. When a fragment contains `*`, that atom is treated as the attachment point.

```python
from molparser import utils as mutils

result = mutils.substitute_markush(
    "*c1ccccc1<sep><a>0:R[1]</a>",
    {"R1": "Me", "R2": "*CCO"},
)
print(result)
# Cc1ccccc1
```

Ring-indexed Markush records enumerate regio-uncertain attachments. The result is a string for one distinct structure after symmetry de-duplication, or a list for multiple structures. Multiplicity suffixes such as `?3`, `?1-3`, and `?n` encode local substructure replication over possible ring sites; `?n` reads the replication count from the definition dictionary.

```python
result = mutils.substitute_markush(
    "c1ccccc1<sep><r>0:R[1]?1-3</r>",
    {"R1": "Me"},
)
print(result)

# ['Cc1cc(C)cc(C)c1', 'Cc1ccc(C)c(C)c1', 'Cc1ccc(C)cc1', 'Cc1cccc(C)c1', 'Cc1cccc(C)c1C', 'Cc1ccccc1', 'Cc1ccccc1C']
```

```python
result = mutils.substitute_markush(
    "COCCOC<sep><g>[1:0]:[3:4]:|Sg:n|</g>",
    {"n": 5}
)
print(result)

# COCCOCCOCCOCCOCCOC
```

### Render E-SMILES

#### Render E-SMILES as SVG or PNG

Call the standard `draw` function with the raw E-SMILES. Use `output_format="svg"` for editable vector output or `"png"` for raster output.

```python
from pathlib import Path
from molparser import utils as mutils

raw = "*C(O)c1cc(C(=O)N(*)*)cc(-c2*ccc*2)c1<sep><a>0:CF3</a><a>9:R[3]</a><a>10:R[2]</a><a>14:X</a><a>18:Y</a><r>1:R[1]?1-3</r>"
svg_text = mutils.draw(raw, output_format="svg")
Path("molecule.svg").write_text(svg_text, encoding="utf-8")

png_bytes = mutils.draw(raw, output_format="png")
Path("molecule.png").write_bytes(png_bytes)
```

#### Rendered example

###### Markush structures

```text
*C(O)c1cc(C(=O)N(*)*)cc(-c2*ccc*2)c1<sep><a>0:CF3</a><a>9:R[3]</a><a>10:R[2]</a><a>14:X</a><a>18:Y</a><r>1:R[1]?1-3</r>
```

![Baseline E-SMILES rendering](skills/molparser-extended-smiles/assets/images/readme_molecule.svg)

###### Macrocyclic structures

For macrocyclic structures, the renderer automatically applies layout optimization.

```text
C[C@@H](O)[C@H]1N*(=O)[C@@H](CCCCN)NC(=O)CNC(=O)CNC(=O)[C@H](CC(N)=O)NC(=O)[C@H](CCC(=O)O)NC(=O)[C@H](C)N(C)C(=O)[C@@H](Cc2c[nH]c3ccccc23)NC(=O)[C@H](CS)NC(=O)[C@@H](Cc2ccccc2)NC(=O)[C@H](CCCCN)NC(=O)[C@H](CCCNC(=N)N)NC(=O)[C@H](Cc2ccc(O)cc2)NC(=O)[C@H](CCC(N)=O)NC1=O<sep><a>5:X</a>
```

![Large stereochemical atom-Markush rendering](skills/molparser-extended-smiles/assets/images/macrocyclic-peptide-markush-x.svg)

###### Coordination complexes

```text
[Fe+2].[cH-]1cccc1P(*)(*)->[Ni+2](<-[Cl-])(<-[Cl-])<-P(*)(*)c1ccc[cH-]1<sep><a>7:Ph</a><a>8:Ph</a><a>13:Ph</a><a>14:Ph</a>
```

![Coordination complex rendering](skills/molparser-extended-smiles/assets/images/nickel-dppf-dichloride.svg)

###### VirtualArc with an attached group (new in E-SMILES2.0 spec)

```text
C=CCC(C(C)*)*<sep><a>6:R[2]</a><a>7:R[1]</a><v>0:A:[0:2]</v><r><v>0:R[3]</r>
```

![VirtualArc rendering](skills/molparser-extended-smiles/assets/images/virtual_arc_with_r3.svg)

###### Colored endpoint balls (new in E-SMILES2.0 spec)

```text
*CC(=O)Nc1c(C#N)c(*)nn1C*<sep><a>0:<id>[blue]</a><a>10:<id>[green]</a><a>14:<id>[green]</a>
```

![Fixed-color endpoint balls rendering](skills/molparser-extended-smiles/assets/images/endpoint-balls-blue-green-green.svg)

###### SRU / Polymer (new in E-SMILES2.0 spec)

```text
*OCCOC(=O)c1ccc(C(*)=O)cc1<sep><d>0:<dum></d><d>12:<dum></d>|Sg:n|
```

![Whole SRU rendering](skills/molparser-extended-smiles/assets/images/whole-sru-aromatic-ester-n.svg)

```text
CC(=O)NCOCCC1CC1<sep><g>[5:4]:[6:7]:|Sg:n|</g>
```

![Local s-group repeat rendering](skills/molparser-extended-smiles/assets/images/sgroup-local-ether-repeat-n.svg)

See the [E-SMILES Figure Guide](skills/molparser-extended-smiles/figure-index.md) for the complete, consistently formatted visual example set.

## LLM / OCSR workflow

### Skill context

For image/PDF molecule extraction with MolDet and MolParser recognition, load:

- `skills/molparser-visual-ocsr/SKILL.md`

For E-SMILES generation, validation, normalization, Markush substitution, and rendering, load:

- `skills/molparser-extended-smiles/SKILL.md`
- `skills/molparser-extended-smiles/extended-smiles-spec.md`
- `skills/molparser-extended-smiles/figure-index.md`

### Validate and normalize

```bash
python skills/molparser-extended-smiles/validate_esmiles.py "<your_esmiles>"
```

Then normalize and render with `mutils.postprocess_caption` and `mutils.draw`.

## Related resources

Huggingface Homepage: [UniParser/molparser](https://huggingface.co/collections/UniParser/molparser)

- [Uni-Parser](https://arxiv.org/abs/2512.15098) — agent-oriented scientific document parsing with the latest MolParser. [Demo](https://uniparser.dp.tech/)
- [MolParser](https://arxiv.org/abs/2411.11098) — end-to-end molecular recognition. [Demo](https://ocsr.dp.tech/)
- [MolDetv2 weights](https://huggingface.co/UniParser/MolDetv2) — open source lightweight molecule detector series. [Demo](https://huggingface.co/spaces/AI4Industry/MolDet)
- [MolParser-Mobile-V2 OSS weight](https://huggingface.co/UniParser/MolParser-Mobile-V2) - open source lightweight end-to-end OCSR model. [Demo](https://huggingface.co/spaces/AI4Industry/molparser-mobile)

## Citation

```bibtex
@inproceedings{fang2025molparser,
  title={Molparser: End-to-end visual recognition of molecule structures in the wild},
  author={Fang, Xi and Wang, Jiankun and Cai, Xiaochen and Chen, Shangqian and Yang, Shuwen and Tao, Haoyi and Wang, Nan and Yao, Lin and Zhang, Linfeng and Ke, Guolin},
  booktitle={Proceedings of the IEEE/CVF International Conference on Computer Vision},
  pages={24528--24538},
  year={2025}
}
```

```bibtex
@article{fang2025uniparser,
  title={Uni-Parser Technical Report},
  author={Fang, Xi and Tao, Haoyi and Yang, Shuwen and Zhong, Suyang and Lu, Haocheng and Lyu, Han and Huang, Chaozheng and Li, Xinyu and Zhang, Linfeng and Ke, Guolin},
  journal={arXiv preprint arXiv:2512.15098},
  year={2025}
}
```

```bibtex
@article{fang2026molparserm,
  title={MolParser-Mobile: Ultrafast OCSR System for Large-Scale Chemical Literature Mining},
  author={Fang, Xi and Lu, Haocheng and Lyu, Han and Luo, Chengxiang and Zhang, Linfeng and Ke, Guolin},
  journal={arXiv preprint arXiv:2609.05807},
  year={2026}
}
```

```bibtex
@article{fang2026molparserevo,
  title={MolParser-2-Evolving: A Self-Evolving OCSR System without Human Annotation},
  author={Fang, Xi and Huang, Chaozheng},
  journal={arXiv preprint arXiv:2612.18167},
  year={2026}
}
```

## License

The project code is licensed under the Apache License 2.0. See [LICENSE](LICENSE) for details. Apache 2.0 permits **commercial use**, modification, and distribution, **provided that the license and copyright notices are retained**.

**Model weights, datasets, and third-party dependencies used with this project are subject to their respective licenses. Please review and comply with those licenses when using them.**

## Commercial API

For stronger recognition, switch to the latest commercial MolParser served by Uni-Parser. [Get an API key with your Bohrium account](https://uniparser.dp.tech/blog/bohrium-login-and-top-up), set `UNIPARSER_API_KEY`.

```python
import os
from molparser import MolParser, UniParserBatchError

parser = MolParser(uniparser_key=os.environ["UNIPARSER_API_KEY"])
try:
    results = parser.parse(["crop1.png", "crop2.png"], rec_only=True)
except UniParserBatchError as exc:
    results = exc.partial_results  # already-completed results; exc.crop_locations maps failed crops
```

With `rec_only=False` (the default) or PDF inputs, detection still runs locally via MolDet before sending molecule crops to Uni-Parser.

API results use the server's `caption`, `smi`, `esmi`, `markush`, and `sru` directly, and compute `cxsmiles` and `groups` best-effort from the caption to keep the `MolParserResult` schema consistent with local mode. Pass `return_drawing=True` to `MolParser` to include an SVG in `drawing`; the SDK uses the server's SVG when available and otherwise falls back to local drawing best-effort.

Every 100 molecular recognition calls will consume 1 Uni-Parser credit or 1 RMB of Bohrium balance (actual billing is subject to actual platform consumption).

For commercial use, we also recommend **Uni-Parser**, a professional chemical PDF parsing framework that integrates a more powerful version of MolParser for high-precision molecular structure recognition. It supports both **PDF document parsing** and **molecular image snippets (snips)** as direct inputs.

* **Uni-Parser:** [https://uniparser.dp.tech/](https://uniparser.dp.tech)
* **API Examples & Tools & Skills:** [UniParser-Tools](https://github.com/dptech-corp/UniParser-Tools)

Please refer to **UniParser-Tools** for API usage, batch processing, and integration examples.
