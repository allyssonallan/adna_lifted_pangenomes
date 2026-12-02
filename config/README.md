# config/ — sample sheet, read manifest and settings

| File | Content |
|---|---|
| `config.env` | variables of the full level: data root, conda environment directory, raw read directory, threads, seed length |
| `samples.tsv` | the 26 libraries of the full run: name, layout, FASTQ paths (with `${RAW_DIR}`), study |
| `samples_notes.tsv` | how the two sensitivity libraries were sub-sampled |
| `raw_reads_manifest.tsv` | every read file examined in the input audit, with URL, size, md5 and whether it was used |
| `references.tsv` | reference assemblies: source as recorded, file size and md5 of the files used |
