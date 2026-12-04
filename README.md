# MASLD_FG_paper

Scripts for retrieving, curating and quantifying bacterial metabolic gene families in human stool metagenomes. The repository contains code associated with the study:

> Medina-Méndez JM, Iruzubieta P, Fernández-López R, et al. **Bacterial metabolic signatures in MASLD predicted through gene-centric studies in stool metagenomes.** *BMC Microbiology* 26, 70 (2026). https://doi.org/10.1186/s12866-025-04549-5

The scripts support two parts of the gene-centric workflow: (i) isolation and curation of target gene families using UHGG sequences and reference enzymes, and (ii) DIAMOND-based quantification of these families in metagenomic nucleotide reads. They are not a complete reproduction of every analysis in the paper (for example, the separate taxonomic and statistical analyses are outside the scope of this repository).

## Repository contents

| File | Purpose |
|---|---|
| `FG_family_isolation.sh` | Retrieves candidate sequences for a target family from UHGG, aligns and filters them, and supports phylogenetic curation and profile-HMM construction. |
| `MSA_drop_bygap.py` | Alignment-filtering helper used by the family-isolation workflow. Keep this script in the location expected by `FG_family_isolation.sh` (the repository root if using the default relative path). |
| `faSomeRecords.py` | Python 3 utility to extract selected records from a FASTA file. Supports plain-text and gzip-compressed FASTA input/output. |
| `FG_quantification.sh` | Runs DIAMOND `blastx` against a protein database representing a curated gene family and summarises the matching metagenomic reads. |
| `LICENSE` | MIT License. |

## Requirements

Run the scripts on Linux or another Unix-like environment with Bash and the following command-line tools available in `PATH`:

- **Python 3** (standard library only for `faSomeRecords.py`).
- **MAFFT** (7.271 was used in the study) for multiple-sequence alignment.
- **IQ-TREE 2** (2.0.3 was used in the study) for maximum-likelihood phylogenetic reconstruction during family curation.
- **HMMER** (3.4 was used in the study), including `hmmbuild` and `hmmpress`, for profile-HMM generation and indexing.
- **DIAMOND** (2.0.14 was used in the study) for translated nucleotide-to-protein searches (`blastx`).

The family-isolation step also requires the helper script `MSA_drop_bygap.py` and the input datasets described below. The versions above are the versions reported for the publication, not a guarantee that other versions have been tested.

## Input data

Prepare the following inputs before running the workflow:

1. **UHGG v2.0.2 gene/pangenome sequence data**, together with the corresponding species-representative proteomes used to cross-check candidate annotations.
2. **A validated reference enzyme protein sequence** for the target family (for example, an experimentally supported reference sequence from MetaCyc) in FASTA format.
3. **Gene-name or annotation patterns** used to retrieve candidate sequences from the UHGG pangenomes. These patterns are passed to the isolation script as a regular-expression-like pattern; separate alternatives with `|` and quote the expression so the shell does not interpret it.
4. **Quality-controlled metagenomic nucleotide reads** in FASTA format for quantification. The script accepts the query file path supplied to it (the example below uses a gzip-compressed `.fna.gz` file).
5. **A DIAMOND protein database (`.dmnd`)** containing the curated protein sequences for the target family. This database is prepared from the final family FASTA before running quantification.

### Configure local paths

Before running the isolation workflow, inspect `FG_family_isolation.sh` and update any UHGG input-directory and output-directory paths that are specific to the original analysis environment. The script expects the UHGG data to be available at the paths configured in the script; downloading UHGG is not performed automatically.

## Workflow and order of execution

### 1. Retrieve and curate a gene family

Run `FG_family_isolation.sh` once per target gene family. Its positional interface is:

```bash
bash FG_family_isolation.sh <family_name> <reference_protein_fasta> "<UHGG_gene_pattern>"
```

Example (illustrative family and input names):

```bash
bash FG_family_isolation.sh tdcd propk_ecoli_control.faa "bcd_1|bcd_2"
```

The workflow retrieves candidate UHGG sequences, checks them against representative proteomes, filters sequences by length, aligns the candidates with MAFFT and removes gap-rich sequences using `MSA_drop_bygap.py`. A validated reference enzyme is included to anchor the family. Phylogenetic reconstruction (IQ-TREE 2) is then used for family-membership curation, and HMMER is used to build and press profile-HMMs (`hmmbuild` and `hmmpress`). Review the resulting alignment/tree and retain the curated protein FASTA that will be used for quantification.

### 2. Build the DIAMOND database for the curated family

Use the final curated protein FASTA from step 1 to create the protein database required by the quantification script:

```bash
diamond makedb --in <curated_family_sequences.faa> --db <family_database>
```

This produces `<family_database>.dmnd`.

### 3. Quantify the family in metagenomic reads

Run `FG_quantification.sh` for each metagenomic sample. Its positional interface is:

```bash
bash FG_quantification.sh <query_nucleotide_fasta> <diamond_database.dmnd> <threads>
```

Example:

```bash
bash FG_quantification.sh sample01_cat.fna.gz tdcd_FINAL_SEQS.dmnd 16
```

The script uses DIAMOND `blastx` to compare translated nucleotide reads against the curated protein-family database and produces tabular alignment/count output. The publication workflow retained the best match per query (`--max-hsps 1`) and used an E-value threshold of `1e-10`. Check the options and output paths in the script before running a large batch, particularly if you are changing the original analysis parameters.

## FASTA helper

`faSomeRecords.py` can also be run independently:

```bash
# Extract the records listed in sequence_ids.txt
python3 faSomeRecords.py \
  --fasta all_sequences.faa \
  --list sequence_ids.txt \
  --outfile selected_sequences.faa \
  --keep

# Write selected records to standard output
python3 faSomeRecords.py \
  --fasta all_sequences.faa.gz \
  --records "sequence_1" "sequence_2" \
  --stdout
```

Requested identifiers must match the FASTA headers exactly. They may be supplied with or without the leading `>` character. With `--keep`, records are written in the order requested in the list. Use `--help` to display all available options.

## Expected outputs

The exact filenames and output directories are controlled by the settings in the shell scripts. In general, the family-isolation step generates intermediate candidate FASTA files, multiple-sequence alignments, filtered alignments, phylogenetic output and HMMER profile files. The quantification step generates DIAMOND tabular results and the corresponding family-level read-count summary used for downstream abundance calculations.

Keep the final curated protein FASTA and its `.dmnd` database together with the sample-level quantification outputs. Record the UHGG release, reference-sequence source, software versions and any manual phylogenetic curation decisions for each analysis.

## Citation

Please cite the associated article when using this code:

Medina-Méndez JM, Iruzubieta P, Fernández-López R, Crespo J, de la Cruz F. Bacterial metabolic signatures in MASLD predicted through gene-centric studies in stool metagenomes. *BMC Microbiology*. 2026;26:70. https://doi.org/10.1186/s12866-025-04549-5

## License

This repository is distributed under the MIT License. See [`LICENSE`](LICENSE) for details.
