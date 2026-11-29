# IsPRIMER

**In silico evaluation of primer coverage and specificity for metabarcoding and molecular ecology**

## Overview

IsPRIMER is a lightweight, Perl-based bioinformatics tool developed at Agriculture and Agri-Food Canada (AAFC) for evaluating oligonucleotide primers against user-defined nucleotide reference databases. Originally developed for fungal ITS2 metabarcoding, IsPRIMER is intended for broader applications in biodiversity assessment, microbiome research and molecular assay evaluation.

Unlike approaches requiring paired primers, IsPRIMER assesses individual primers independently, making it useful when reference sequences do not span both primer-binding regions.

## Key features

- Supports degenerate primers using IUPAC nucleotide ambiguity codes.
- Searches both orientations of reference sequences.
- Distinguishes perfect matches from matches containing one or two mismatches.
- Retrieves matching sequence segments and flags potentially ambiguous terminal matches.
- Uses a binary-search-tree approach and Perl regular expressions without requiring BLAST or explicit PCR simulation.
- Accepts user-defined reference databases in UNITE-style FASTA format.

## Requirements and usage

IsPRIMER is implemented in Perl. Consult the scripts and their accompanying usage instructions for the required Perl environment, input formats and command-line options.

The general workflow is to prepare a reference sequence database and a list of primers, run IsPRIMER, and examine the resulting match and mismatch summaries across the reference sequences or taxonomic groups of interest.

## Tutorial and original research resources

The original study repository contains the associated research resources and usage documentation:

[Metabarcoding rust fungi — original Bitbucket repository](https://bitbucket.org/wenchen_aafc/metabarcoding_rust_fungi/src/master/)

## Interpretation and limitations

IsPRIMER assesses sequence compatibility rather than experimentally measured amplification efficiency. The published implementation does not apply position-specific mismatch weights. Reference database completeness and sequence quality influence the interpretation of results. Individual primer evaluations should not be interpreted as predictions of paired-primer amplification or as substitutes for experimental validation.

## Citation

If you use IsPRIMER in your research, please cite:

Chen, W., Radford, D., and Hambleton, S. (2022). Towards improved detection and identification of rust fungal pathogens in environmental samples using a metabarcoding approach. *Phytopathology*, **112**, 535–548. https://doi.org/10.1094/PHYTO-01-21-0020-R

## Contact

Wen Chen  
Ottawa Research and Development Centre  
Agriculture and Agri-Food Canada  
Ottawa, Ontario, Canada  
Email: wen.chen@agr.gc.ca

## Repository continuity

This repository is intended to provide a dedicated, maintained location for IsPRIMER and its documentation, supporting continued access to the software and reproducibility of the published research.
