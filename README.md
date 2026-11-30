# IsPRIMER

**In silico evaluation of primer taxonomic coverage and specificity**

## Overview

IsPRIMER is a standalone Perl-based bioinformatics tool developed at Agriculture and Agri-Food Canada (AAFC) for evaluating individual oligonucleotide primers against user-supplied nucleotide reference databases.

IsPRIMER evaluates primers independently rather than requiring paired forward and reverse primers. This allows reference sequences that do not encompass both primer-binding regions to be included in primer evaluation. The program uses a binary search tree algorithm combined with Perl's optimized regular-expression engine to evaluate primer matches on both strands of reference sequences. It supports IUPAC nucleotide ambiguity codes, identifies matches with zero, one or two mismatches, extracts matching primer-binding sequences and flags potential artefacts associated with reference sequence ends.

Originally developed for fungal ITS2 metabarcoding, IsPRIMER is not restricted to a particular genetic marker or taxonomic group. Its application was demonstrated through the evaluation of 16 fungal ITS2 primers against approximately 800,000 reference sequences (Chen et al., 2022).

## Key features

- Independent evaluation of individual primers.
- Support for degenerate primers encoded using IUPAC nucleotide ambiguity codes.
- Evaluation of both strands of reference sequences.
- Identification of matches with zero, one or two nucleotide mismatches.
- Extraction of matching primer-binding sequences.
- Flagging of potential sequence-end matching artefacts.
- Assessment of primer taxonomic coverage and specificity.
- Large-scale evaluation against user-supplied reference databases in UNITE-style FASTA format.

## Repository contents

| File | Description |
| --- | --- |
| `IsPRIMER.pl` | Main primer-evaluation script. |
| `IsPRIMER_merge.pl` | Supporting script for merging evaluation results. |
| `IsPRIMER_summary.pl` | Supporting script for summarizing evaluation results. |
| `Primer.pm` | Supporting Perl module. |

## Getting started

Clone the repository:

```bash
git clone https://github.com/WenChenAAFC/isprimer.git
cd isprimer
```

IsPRIMER requires Perl. Keep `Primer.pm` and the three Perl scripts together in the repository directory.

The inputs are the primers to be evaluated and an existing nucleotide reference database in the required FASTA format. IsPRIMER evaluates these inputs; it does not construct or curate the reference database.

For the original application example and associated documentation, see [Metabarcoding rust fungi](https://bitbucket.org/wenchen_aafc/metabarcoding_rust_fungi/src/master/) and the publication cited below.

## Scope and interpretation

IsPRIMER is intended for *in silico* primer evaluation. It does not design primers, prepare reference databases, classify metabarcoding reads or simulate paired-primer PCR amplification. Predicted primer matches and taxonomic coverage depend on the composition and quality of the reference database and should not be interpreted as direct measurements of experimental amplification efficiency.

## Citation

If you use IsPRIMER in your research, please cite:

Chen, W., Radford, D., and Hambleton, S. (2022). Towards improved detection and identification of rust fungal pathogens in environmental samples using a metabarcoding approach. *Phytopathology* 112:535–548. [https://doi.org/10.1094/PHYTO-01-21-0020-R](https://doi.org/10.1094/PHYTO-01-21-0020-R).
