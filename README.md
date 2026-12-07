# SARG+
<a href="https://doi.org/10.5281/zenodo.13121333"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.13121333.svg" alt="DOI"></a>

## Introduction

SARG+ is a manually curated database of Antibiotic Resistance Genes (ARGs), designed to enhance read-based environmental surveillance at species-level resolution. It extends existing databases ([NDARO](https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/), [CARD](https://card.mcmaster.ca/), and [SARG](https://smile.hku.hk/ARGs/Indexing)) by incorporating a comprehensive collection of protein sequences from RefSeq that are annotated through the same evidence (BlastRules or Hidden Markov Models provided by the NCBI Prokaryotic Genome Annotation Pipeline, [PGAP](https://github.com/ncbi/pgap)) as experimentally validated ARGs. This expansion addresses the limitations of existing databases, which often include only a single or a few representative sequences per ARG, and allows for the use of more stringent cutoffs while maintaining sensitivity.

**SARG+** ([sarg.fa](https://github.com/xinehc/sarg-curation/blob/master/sarg.fa)) consists of two components:

1. **SARG+ reference** ([sarg_ref.fa](https://github.com/xinehc/sarg-curation/blob/master/sarg_ref.fa)): Contains only experimentally validated sequences.
2. **SARG+ extension** ([sarg_ext.fa](https://github.com/xinehc/sarg-curation/blob/master/sarg_ext.fa)): Contains computationally derived homologs of the reference sequences.

**SARG+** is embedded in the following two pipelines for short- or long-read metagenomic ARG profiling:
+ **Lynx** (https://github.com/xinehc/lynx) (short-read, beta-testing)
+ **Argo** (https://github.com/xinehc/argo) (long-read)

## Prerequisites

### Install Dependencies

Create a new conda environment with the necessary dependencies:

```bash
conda create -n sarg-curation -c bioconda -c conda-forge diamond mmseqs2 seqkit kofamscan
conda activate sarg-curation
```

Install additional Python modules and Jupyter for running the notebooks:

```bash
conda install -c bioconda -c conda-forge jupyter regex json5 wget tqdm biopython pandas ncbi-datasets-cli foldseek
```

### Download Databases
Download `refseq_protein` from [NCBI RefSeq](https://ftp.ncbi.nlm.nih.gov/refseq/release/) and extract annotation evidence:

```bash
for kingdom in plasmid archaea bacteria
do
    curl --silent ftp://ftp.ncbi.nlm.nih.gov/refseq/release/${kingdom}/ \
        | grep '[^ ]*wp_protein.*.gz$' -o \
        | xargs -P 8 -I {} wget -qN --retry-on-http-error=503 https://ftp.ncbi.nlm.nih.gov/refseq/release/${kingdom}/{} -P tmp/refseq
done

cat tmp/refseq/*.faa.gz > tmp/refseq_protein.faa.gz
diamond makedb --quiet --in tmp/refseq_protein.faa.gz --db tmp/refseq_protein
rm -rf tmp/refseq_protein.faa.gz

python -c "
import gzip
import glob
import pandas as pd
import multiprocessing
multiprocessing.set_start_method('fork', force=True)

from Bio import SeqIO
from tqdm.contrib.concurrent import process_map

def parser(file):
    lines = []
    with gzip.open(file, 'rt') as f:
        for record in SeqIO.parse(f, 'genbank'):
            header = record.description.rsplit(' [')[0].split('MULTISPECIES: ')[-1]
            if 'structured_comment' in record.annotations:
                annotation = record.annotations['structured_comment']['Evidence-For-Name-Assignment']
                identifier, evidence = annotation.get('Source Identifier', 'NA'), annotation.get('Evidence Accession', 'NA')
            else:
                identifier, evidence = 'NA', 'NA'

            gene = [x for x in record.features if x.type == 'gene']
            symbol = gene[0].qualifiers['gene'][0] if gene else 'NA'

            lines.append([record.id, header, evidence, symbol, identifier])
    pd.DataFrame(lines).to_csv(file.replace('.gpff.gz', '.tsv'), sep='\t', header=None, index=False)

r = process_map(parser, glob.glob('tmp/refseq/*.gpff.gz'), max_workers=32, chunksize=1, leave=False)
"
```

Download `KOfam` from [KEGG FTP](https://www.genome.jp/ftp/db/kofam/):

```bash
wget -qN -P tmp https://www.genome.jp/ftp/db/kofam/ko_list.gz
wget -qN -P tmp https://www.genome.jp/ftp/db/kofam/profiles.tar.gz
gzip --force --keep -d tmp/ko_list.gz
tar -xf tmp/profiles.tar.gz -C tmp
```

Download `NDARO` from [NCBI AMRFinderPlus](https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/):

```bash
mkdir -p reference/NDARO
wget -q -O reference/NDARO/ReferenceGeneCatalog.txt https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/ReferenceGeneCatalog.txt
wget -q -O reference/NDARO/AMRProt.fa https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/latest/AMRProt.fa
```

## Run

We provide a series of Jupyter notebooks for step-wise construction of SARG+:

1. `n1-parse-refs.ipynb`
   - Parses NDARO and sequences to create a raw reference. Curates the reference according to `reference/reference.json5`, producing the initial SARG+ reference database.
2. `n2-merge-headers.ipynb`
   - Standardizes the headers of SARG+ reference sequences according to `ipg`.
3. `n3-parse-evidence.ipynb`
   - Finds sequences annotated through the same evidence (BlastRules and Hidden Markov Models) as SARG+ reference sequences.
4. `n4-remove-dups.ipynb`
   - Removes duplicated and cross-mapped sequences by clustering.

## Output

- **Summary File:** `misc/summary.tsv` provides a summary of SARG+ reference sequences, including their types, subtypes, and sources.
- **Evidence File:** `misc/evidence.tsv` lists all evidence used for creating SARG+ extension.
- **Counts:** `misc/counts.tsv` displays the counts of different ARGs for SARG+, SARG+ reference, and SARG+ extension.
- **Sequences:**
  - `sarg.fa`: combined reference and extension sequences.
  - `sarg_ref.fa`: the reference component of SARG+.
  - `sarg_ext.fa`: the extension component of SARG+.

## Contribution

New ARG sequences can be integrated into SARG+ by editing [reference/reference.json5](https://github.com/xinehc/sarg-curation/blob/master/reference/reference.json5) and [reference/reference.fa](https://github.com/xinehc/sarg-curation/blob/master/reference/reference.fa).

- `reference.json5`: Specifies the ARG type/subtype for each new gene, relevant literature, rationales, and links to sequences.
- `reference.fa`: Contains the protein sequences of these new genes.

For example:

```json5
// sulfonamide
"sulfonamide": {
    "added": {
        // "Structure and function of Neisseria gonorrhoeae MtrF illuminates a class of antimetabolite efflux pumps"
        // - We found that the BL21(DE3)ΔabgTΔpabA cells producing MtrF were 32-fold less sensitive to sulfamethazine when compared with BL21(DE3)ΔabgTΔpabA cells containing the empty pET15b vector.
        // * no accession (mtrF), mapped from pdb 4R1I
        "EEZ46214.1": "mtrF", // aminobenzoyl-glutamate transporter [Neisseria gonorrhoeae FA19] | K12942* aminobenzoyl-glutamate transport protein | WP_003693758.1 AbgT family antimetabolite efflux transporter MtrF

        // "Crystal structure of the Alcanivorax borkumensis YdaH transporter reveals an unusual topology"
        // - We found that the BL21(DE3)ΔabgTΔpabA cells expressing A. borkumensis YdaH were 32-fold less sensitive to sulfamethazine when compared with BL21(DE3)ΔabgTΔpabA cells containing the empty pET15b vector.
        // * no accession (ydaH), mapped from pdb 4R0C
        "CAL16329.1": "ydaH", // AbgT putative transporter family [Alcanivorax borkumensis SK2] | K12942* aminobenzoyl-glutamate transport protein | WP_011588165.1 AbgT family transporter
    },
},
```

If you identify any suspicious entries or wish to contribute sequences to SARG+, please consider creating a pull request by editing `reference/reference.json5` and `reference/reference.fa`, or opening an issue.

## FAQ

### Which ARGs are included/excluded?

- ARGs associated with point mutations in essential genes (primarily antibiotic targets) are excluded. Examples include mutations in *gyrA*, *parC*, and *rpoB*.

- Regulators (e.g., activators, repressors) are excluded since they do not confer direct resistance. Putative accessory genes such as *vanW* are also removed.

- Fused genes are removed since they can create ambiguities when being aligned using reads (note that SARG+ is designed for read-based profiling). For instance, *catB/aac(6')-I* ([WP_071593228.1](https://www.ncbi.nlm.nih.gov/protein/WP_071593228.1)) is a fusion of *catB* ([WP_264840997.1](https://www.ncbi.nlm.nih.gov/protein/WP_264840997.1)) and *aac(6')-I* ([WP_033917551.1](https://www.ncbi.nlm.nih.gov/protein/WP_033917551.1)).

- Highly similar ARGs are grouped into subtype clusters to reduce the chance of false identifications. For example, the two alleles of *bla*<sub>OXA</sub>, *bla*<sub>OXA-1</sub> ([WP_001334766.1](https://www.ncbi.nlm.nih.gov/protein/WP_001334766.1)) and *bla*<sub>OXA-1042</sub> ([WP_231869587.1](https://www.ncbi.nlm.nih.gov/protein/WP_231869587.1)), differ by a single amino acid. Such subtle differences can be difficult to resolve using reads. By default, clustering uses thresholds of 95% sequence identity and 95% query/subject coverage.

### Why some genes have uncommon names?

- ARG names are standardized to ensure unambiguous identification by type and subtype:

    - *mdtP* refers to an RND efflux pump in *Escherichia coli* and an MFS transporter in *Bacillus subtilis*. To avoid confusion, the *Bacillus* variant is renamed *mdt(P)*, aligning it with *mdt(A)* (another MFS transporter).
    - Genes with labeling errors in RefSeq are corrected (e.g., *efrCD* is misspelled as *erfCD*).
    
- Certain ARG names are revised for naming consistency:
    
    - *otrC-ORF1* and *otrC-ORF2* are renamed to *otr(C)-1* and *otr(C)-2* to reflect their roles as ABC transporter components.
    - *satAB* (multidrug resistance) is renamed to *patAB* to avoid naming collision with streptothricin *satA*.
    - *elBla2* is renamed to blaEL for consistency with other beta-lactamase.

## Citation
Chen, X., Yin, X., Xu, X., & Zhang, T. (2025). Species-resolved profiling of antibiotic resistance genes in complex metagenomes through long-read overlapping with Argo. *Nature Communications*, 16(1), 1744. https://doi.org/10.1038/s41467-025-57088-y

Alcock, B. P., Huynh, W., Chalil, R., Smith, K. W., Raphenya, A. R., Wlodarski, M. A., ... & McArthur, A. G. (2023). CARD 2023: expanded curation, support for machine learning, and resistome prediction at the Comprehensive Antibiotic Resistance Database. *Nucleic acids research*, 51(D1), D690-D699. https://doi.org/10.1093/nar/gkac920

Feldgarden, M., Brover, V., Gonzalez-Escalona, N., Frye, J. G., Haendiges, J., Haft, D. H., ... & Klimke, W. (2021). AMRFinderPlus and the Reference Gene Catalog facilitate examination of the genomic links among antimicrobial resistance, stress response, and virulence. *Scientific reports*, 11(1), 12728. https://doi.org/10.1038/s41598-021-91456-0
