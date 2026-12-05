## FeGenie


Please see the Wiki page for introduction and tutorial on how to use this tool.

### Citing FeGenie:

Garber AI, Nealson KH, Okamoto A, McAllister SM, Chan CS, Barco RA and Merino N (2020) FeGenie: A Comprehensive Tool for the Identification of Iron Genes and Iron Gene Neighborhoods in Genome and Metagenome Assemblies. Front. Microbiol. 11:37. doi: [10.3389/fmicb.2020.00037](https://www.frontiersin.org/articles/10.3389/fmicb.2020.00037/full)

Special thanks to [Michael Lee](https://github.com/AstrobioMike) for helping to put together the Conda environment for FeGenie. Thanks to [Natasha Pavlovikj](https://github.com/npavlovikj) for creating the Conda recipe for FeGenie. Thanks to [Michał Sitko](https://github.com/note) for creating a Dockerfile for FeGenie.


### Installation with Conda (MAB fork)
    git clone https://github.com/Middle-Author-Bioinformatics/FeGenie.git
    cd FeGenie
    bash setup-conda-env.sh
    conda activate fegenie
    FeGenie.py -h

This installs the dependencies and links `FeGenie.py` to this checkout. Keep the checkout in place. The script works from any directory and does not change your global Conda channels. To choose another environment name, run `FEGENIE_ENV_NAME=fegenie-mab bash setup-conda-env.sh` and activate that name.

Installing the published `fegenie` Bioconda package installs its packaged release, which may differ from this fork. If Conda fails to solve the environment, retain the full solver error; retry messages about `current_repodata.json` alone do not establish the cause.

When you are done:

    conda deactivate

### Installation (if you don't have Conda)
    git clone https://github.com/Middle-Author-Bioinformatics/FeGenie.git
    cd FeGenie
    python3 FeGenie.py -h

Install Python 3, HMMER (`hmmsearch`), Prodigal, NCBI BLAST+ (`blastp`, `makeblastdb`) and DIAMOND on your system and make the executables available on `PATH`. BAM-based abundance needs MetaBAT2 (`jgi_summarize_bam_contig_depths`); GenBank input currently needs GToTree (`gtt-genbank-to-AA-seqs`). R and its packages are only needed for `--makeplots`.

For optional plotting, install R, then run `bash setup.sh`. This uses HTTPS CRAN and a user-writable R library without sudo. It exits with an error if packages remain unavailable. You can set `R_LIBS_USER` to a writable directory and `FEGENIE_CRAN_REPO` to an alternative CRAN mirror; use the same `R_LIBS_USER` when running FeGenie.

`FeGenie.py` finds its HMM library and plotting scripts relative to its own location, including when called through a symlink or from another directory. It needs no `PATH` registration when invoked with `python3 /path/to/FeGenie/FeGenie.py`. Optional `iron_hmms` and `rscripts` environment variables override those resource directories. `-h` works even if resources have not been installed, and startup does not create temporary path-discovery files in the working directory.

### Quick-start
    FeGenie.py -bin_dir /directory/of/bins/ -bin_ext fasta -t 16
The argument for -bin_ext needs to represent the filename extension of the FASTA files in the selected directory that you would like analyzed (e.g. fa, fasta, fna, etc).


### Quick-start (manual checkout)
    ./FeGenie.py -bin_dir /directory/of/bins/ -bin_ext fasta -t 16 -out output_fegenie
`hmms/iron` directory can be found within FeGenie's main repository
-t 8 means that 8 threads will be used for HMMER and BLAST. If you have less than 16 available on your system, set this number lower (default = 1)

### HMM cutoff integrity

FeGenie validates `HMM-bitcutoffs.txt` before creating output files or running searches. Every installed `.hmm` must have a finite score under its filename up to the first dot. Missing, duplicate or invalid cutoffs stop the run with a specific error rather than silently skipping a model or using a zero cutoff. Both bundled library copies (`hmms/iron` and `iron`) use corrected names for the 24 models affected by [upstream issue #56](https://github.com/Arkadiy-Garber/FeGenie/issues/56). Listed scores are unchanged and decimal cutoffs are passed intact to HMMER.

Results can change compared with earlier runs because these 24 models are now searched. Restoring their searches does not establish biological specificity: issue #56 reports potentially broad HasD matches, so the existing HasD cutoff still requires biological benchmarking. No new specificity calibration is claimed by this fix.

Run the regression checks with `python3 -m unittest discover -s tests -v`.

## Tutorial (Binder)

FeGenie introductory slideshow:

[Content](https://github.com/biovcnet/topic-functional-annotation/blob/master/Lesson-4/FeGenie%20intro%20and%20tutorial.pdf) | [Video presentation](https://www.youtube.com/watch?v=sp5ZDcHaYOc&t=24s)


FeGenie video tutorial:

[Content](https://github.com/biovcnet/topic-functional-annotation/blob/master/Lesson-4/README.md) | [Video presentation](https://www.youtube.com/watch?v=WV0GAGSD4kc)


To start the tutorial, hit the 'launch binder' button below, and follow the commands in 'Walkthrough'

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Arkadiy-Garber/bvcn-binder-FeGenie/master?urlpath=lab)
(Initially forked from [here](https://github.com/binder-examples/conda). Thank you to the awesome [binder](https://mybinder.org/) team!)


### Walkthrough

Enter the main FeGenie directory

    cd FeGenie

print the FeGenie help menu

    FeGenie.py -h

run FeGenie on test dataset

    FeGenie.py -bin_dir genomes/ -bin_ext fna -out fegenie_out

Go into the output directory and check out the output files

    cd fegenie_out
    less FeGenie-geneSummary-clusters.csv

run FeGenie on gene calls

    FeGenie.py -bin_dir ORFs/ -bin_ext faa -out fegenie_out --orfs

run FeGenie on gene calls, and use reference database (RefSeq sub-sample) for cross-validation

    FeGenie.py -bin_dir ORFs/ -bin_ext faa -out fegenie_out --orfs -ref refseq_db/refseq_nr.sample.faa


### Running with docker

In case of running `FeGenie` with docker the only dependency you need to have installed is docker itself ([installation guide](https://docs.docker.com/install/)).

With docker installed you can run `FeGenie` in the following way:

    docker run -it -v $(pwd):/data --env iron_hmms=/data/hmms/iron --env rscripts=/data/rscripts note/fegenie-deps ./FeGenie.py -bin_dir /data/test_dataset -bin_ext txt -out fegenie_out -t $(nproc)

`./FeGenie.py ...` follows normal, non-dockerized flow of arguments.

Beware that you need to mount directories which contain files `FeGenie` is supposed to read. If you are not familiar with docker then run `docker run` command from the directory into which you cloned `FeGenie` repository. If all the files you pass to `FeGenie` are in inside this directory and you use relative filepaths (like e.g. `hmms/iron`) everything will work just fine.

### Upcoming Updates (we welcome more suggestions, which can be submitted as an Issue)
1) Ability to accept previously-annotated genomes and gene-calls.
2) Include Cytochrome 579 (and possible rusticyanin)
3) Improve dilineation between MtrA and MtoA for better resolution with respect to identification of iron reduction and iron oxidation, respectively.
5) Option to report absolute values for gene counts (rather than normalized gene counts)
6) Include option to release all results (regardless of whether rules for reporting were met)
7) Identification of iron-sulfur proteins.

