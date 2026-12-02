# ms/ — manuscript sources and build chain

| File | Purpose |
|---|---|
| `main_template.md` | main text, Methods, Table 1 and figure legend; numbers are placeholders `«key»` resolved from `numbers/N_all.json`; citations are `[@Key]` |
| `si_template.md` | Supplementary Information (notes, figure legends, table index) |
| `fill.json` | sentences inserted at the `%%MARKER%%` positions of the templates |
| `build.py` | substitutes numbers, numbers the citations in order of first use, formats the reference list from `numbers/crossref_meta.json`, embeds the figures; writes `Manuscript.md` and `Supplementary_Information.md` |
| `style.css`, `render.sh` | DOCX by pandoc; PDF by pandoc (HTML) and WeasyPrint |

`make manuscript` runs `build.py` and `render.sh`. A placeholder without a value stops the build.
