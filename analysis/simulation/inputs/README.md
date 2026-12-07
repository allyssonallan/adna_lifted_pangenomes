# analysis/simulation/inputs/ — empirical profiles used by the simulators

| File | Content |
|---|---|
| `profiles.json` | fragment-length and damage profiles summarised from the libraries (exome-like from a typical Prince Rupert Harbour exome, untreated from Enoque65) |
| `len_freq_user.tsv`, `len_freq_untreated.tsv`, `len_freq_untreated.cap126.tsv` | fragment-length frequencies passed to gargammel `fragSim -f` |
| `misincorporation.Lindo300.txt`, `misincorporation.Enoque65.txt` | mapDamage misincorporation tables passed to gargammel `deamSim -mapdamage` |
| `lindo_typicality.tsv` | choice of the typical exome library |
| `versions.txt`, `chain.log` | tool versions and the log of the simulation chain |

These are technical profiles (lengths and substitution frequencies by read position); they contain no genotypes.
