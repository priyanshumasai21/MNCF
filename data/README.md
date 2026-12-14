# Data

Put the Quantum Design challenge datasets here (this folder is git-ignored), one
folder per sample. Folder names only need to *contain* a recognisable keyword:

```
data/
  brass_CuZn/        # "brass", "cuzn", "cu-zn"
  PS_LDPE_polymer/   # "ps_ldpe", "ldpe", "polymer"
  Nb3Sn_wire/        # "nb3sn", "wire", "superconduct"
```

The internal layout is free: sub-folders, JSON sidecars (`x.json`, `x_metadata.json`,
`x.tif.json`), folder-level `metadata.json`, and manifests (a JSON with a `channels`
list/dict pointing at files) are all understood. Then run:

```
python inspect_dataset.py data/ --verbose
```

and check every channel's name, units, bounding box and the field hierarchy before
running the pipeline. No data yet? `python -m src.synthetic --out data/synthetic`
writes three phantom datasets with the same structure.
