# Non3nExonFinder

**Current version: v1.1**

Non3nExonFinder is an R/Shiny tool for identifying shared non-triplet coding exons across user-selected human or mouse NCBI RefSeq protein-coding transcripts.

## Features

- Human and mouse RefSeq NM_ transcript support
- Transcript-specific exon/CDS annotation
- Exact shared exon-boundary detection
- CDS/UTR classification
- Coding-length modulo-three analysis
- Internal-exon filtering
- Same-gene NM_ transcript retrieval
- Interactive Shiny interface and CSV export

## Web application

https://sungyeonlee0711.shinyapps.io/Non3nExonFinder/

## Requirements

R 4.3.3 (development and validation environment)

Required packages:

- shiny
- GenomicFeatures
- AnnotationDbi
- dplyr
- DT

Additional packages for validation:

- GenomicRanges
- IRanges

## Annotation

| Species | Genome assembly | NCBI accession |
|---|---|---|
| Human | GRCh38.p14 | GCF_000001405.40 |
| Mouse | GRCm39 | GCF_000001635.27 |

The program uses local RefSeq-derived TxDb databases:

- `txdb_human.sqlite`
- `txdb_mouse.sqlite`

The TxDb databases can be generated using `build_TxDb.R`. The original RefSeq GTF files must be obtained separately from NCBI.

## Usage

Place the TxDb files in the same directory as `Non3nExonFinder_v1.1.R`, set the R working directory accordingly, and run:

```r
app <- source("Non3nExonFinder_v1.1.R")$value
shiny::runApp(app)
```

Enter one or more RefSeq NM_ transcript accessions in the Shiny interface and run the analysis.

## Candidate definition

Shared internal non-triplet CDS exons satisfy the following criteria across all analyzed transcripts:

1. Identical genomic boundaries and strand.
2. CDS-only classification.
3. Coding length not divisible by three.
4. Internal-exon status.

Non3nExonFinder is an upstream annotation utility and does not predict NMD or functional knockout outcomes.

## Validation

Independent computational validation against the original NCBI RefSeq GTF annotations showed complete concordance across 80 genes (40 human and 40 mouse), 456 transcripts, and 6,848 transcript-specific exon instances.

Validation scripts and output files are provided in the `validation`, `results`, and `results_LARGE` directories.

All validation analyses were repeated using v1.1, confirming identical annotation and candidate-selection results.

## Genome-wide analysis

The genomewide/ directory contains the R script and supporting datasets for the genome-wide analysis of human and mouse RefSeq transcripts presented in Figure 4 of the manuscript.

## Repository contents

```text
Non3nExonFinder/
├── Non3nExonFinder_v1.1.R
├── build_TxDb.R
├── validation/
├── results/
├── results_LARGE/
└── genomewide/

```

## Version history

**v1.1**

- Updated candidate terminology to "Shared internal non-triplet CDS exons".
- Clarified the scope and limitations of the tool.
- Retained the existing candidate-selection criteria.

**v1.0**

- Initial public release.

## Citation

Lee S-Y, Lee J-H. (2026). Non3nExonFinder: transcript-aware identification of shared non-triplet coding exons. *bioRxiv*. https://doi.org/10.64898/2026.09.22.753378
