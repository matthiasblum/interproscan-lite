# InterProScan-lite

**Lightweight protein annotation or your money back**

InterProScan-lite finds families, domains and sites in protein sequences, using the
member databases of [InterPro](https://www.ebi.ac.uk/interpro/).

## Install

Create a conda environment with the programs that CDD, HAMAP, PROSITE and SMART need,
from [Bioconda](https://bioconda.github.io/), then install InterProScan-lite:

```bash
conda create -n interproscan-lite -c conda-forge -c bioconda python blast hmmer2 "pftools>=3" rpsbproc
conda activate interproscan-lite
pip install interproscan-lite
```

## Usage

### Download the data

```bash
interproscan-lite download -d DATADIR
```

About 40 GB of free disk space is required.

### Scan

```bash
interproscan-lite scan -i proteins.fasta -d DATADIR
```

This writes `proteins.json`, `proteins.jsonl` and `proteins.gff3`.

Common options:

```bash
-o results/       # output directory, created if needed
-o results/run1   # output prefix: results/run1.json, ...
-a pfam,panther   # only these applications
-f json           # only these output formats
-c 8              # number of threads
```

## Applications

| Application | Finds | Curated by |
|---|---|---|
| CATH-Gene3D | structural domains, from CATH superfamilies | UCL |
| CDD | conserved domains | NCBI |
| HAMAP | families of microbial and organellar proteins | SIB |
| IDRPred | intrinsically disordered regions, and their sequence features | |
| NCBIFAM | families and domains, including TIGRFAMs | NCBI |
| PANTHER | families and subfamilies, with their GO terms | USC |
| Pfam | families and domains | EMBL-EBI |
| PIRSF | families of full-length proteins | PIR |
| PRINTS | families, from groups of conserved motifs | |
| PROSITE patterns | sites and motifs, from short patterns | SIB |
| PROSITE profiles | families and domains, from profiles | SIB |
| SFLD | enzyme families, and their functional sites | |
| SMART | domains, mostly of signalling and extracellular proteins | EMBL |
| SUPERFAMILY | structural domains, from SCOP superfamilies | |

<!-- ### Unsupported applications

Available in InterProScan 6, but not in InterProScan-lite:

| Application | Finds |
|---|---|
| AntiFam | spurious proteins |
| CATH-FunFam | functional families of CATH domains |
| COILS | coiled coils |
| DeepTMHMM, DeepTMHMM2 | transmembrane helices |
| Phobius | transmembrane helices and signal peptides |
| PIRSR | conserved residues, from PIRSF site rules |
| SignalP-Euk, SignalP-Prok | signal peptides |
| TMbed | transmembrane helices and strands, and signal peptides | -->

## License

InterProScan-lite is released under the GNU General Public License, version 3
or later.

See [LICENSE](LICENSE) for details.
