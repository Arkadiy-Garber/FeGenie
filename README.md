## FeGenie

Please see the Wiki page for an introduction and tutorial on how to use this tool.

### Citing FeGenie

Garber AI, Nealson KH, Okamoto A, McAllister SM, Chan CS, Barco RA and Merino N (2020) FeGenie: A Comprehensive Tool for the Identification of Iron Genes and Iron Gene Neighborhoods in Genome and Metagenome Assemblies. *Front. Microbiol.* 11:37. doi: [10.3389/fmicb.2020.00037](https://www.frontiersin.org/articles/10.3389/fmicb.2020.00037/full)

Special thanks to [Michael Lee](https://github.com/AstrobioMike) for helping to put together the Conda environment for FeGenie. Thanks to [Natasha Pavlovikj](https://github.com/npavlovikj) for creating the Conda recipe for FeGenie. Thanks to [Michał Sitko](https://github.com/note) for creating a Dockerfile for FeGenie. Thanks to [Michelle Hallenbeck](https://microspacebiologist.com/) for helping to modernize the installation process.

### Installation with Conda
    git clone https://github.com/Arkadiy-Garber/FeGenie.git
    cd FeGenie
    bash setup-conda-env.sh
    conda activate fegenie
    FeGenie.py -h

This installs the dependencies and links `FeGenie.py` to this checkout. Keep the checkout in place. The script works from any directory and does not change your global Conda channels. To choose another environment name, run `FEGENIE_ENV_NAME=fegenie-custom bash setup-conda-env.sh` and activate that name.

Installing the published `fegenie` Bioconda package installs its packaged release, which may differ from a source checkout. If Conda fails to solve the environment, retain the full solver error; retry messages about `current_repodata.json` alone do not establish the cause.

When you are done:

    conda deactivate

### Installation (if you don't have Conda)
    git clone https://github.com/Arkadiy-Garber/FeGenie.git
    cd FeGenie
    python3 FeGenie.py -h

Install Python 3, HMMER (`hmmsearch`), Prodigal, NCBI BLAST+ (`blastp`, `makeblastdb`) and DIAMOND on your system and make the executables available on `PATH`. BAM-based abundance needs MetaBAT2 (`jgi_summarize_bam_contig_depths`); GenBank input currently needs GToTree (`gtt-genbank-to-AA-seqs`). R and its packages are only needed for `--makeplots`.

For optional plotting, install R, then run `bash setup.sh`. This uses HTTPS CRAN and a user-writable R library without sudo. It exits with an error if packages remain unavailable. You can set `R_LIBS_USER` to a writable directory and `FEGENIE_CRAN_REPO` to an alternative CRAN mirror; use the same `R_LIBS_USER` when running FeGenie.

`FeGenie.py` finds its HMM library and plotting scripts relative to its own location, including when called through a symlink or from another directory. It needs no `PATH` registration when invoked with `python3 /path/to/FeGenie/FeGenie.py`. Optional `iron_hmms` and `rscripts` environment variables override those resource directories. `-h` works even if resources have not been installed, and startup does not create temporary path-discovery files in the working directory.

The instructions above clone the [academic repository](https://github.com/Arkadiy-Garber/FeGenie). To use the [MAB fork](https://github.com/Middle-Author-Bioinformatics/FeGenie), substitute `https://github.com/Middle-Author-Bioinformatics/FeGenie.git` in the clone command. The same setup scripts work in both repositories and always use the checkout you cloned.

### Quick start

Run FeGenie on a directory of genome bins:

    FeGenie.py -bin_dir /directory/of/bins/ -bin_ext fasta -t 16

The argument for `-bin_ext` should match the filename extension of the FASTA files you want analyzed (for example: `fa`, `fasta`, `fna`).

### Quick start (manual checkout)

    ./FeGenie.py -bin_dir /directory/of/bins/ -bin_ext fasta -t 16 -out output_fegenie

The `hmms/iron` directory can be found within the main FeGenie repository.

The `-t` argument sets the number of threads used for HMMER and BLAST. For example, `-t 8` uses 8 threads. If your system has fewer available threads, set this number lower. The default is 1.

### HMM cutoff integrity

FeGenie validates `HMM-bitcutoffs.txt` before creating output files or running searches. Every installed `.hmm` must have a finite score under its filename up to the first dot. Missing, duplicate or invalid cutoffs stop the run with a specific error rather than silently skipping a model or using a zero cutoff. Both bundled library copies (`hmms/iron` and `iron`) use corrected names for the 24 models affected by [upstream issue #56](https://github.com/Arkadiy-Garber/FeGenie/issues/56). Listed scores are unchanged and decimal cutoffs are passed intact to HMMER.

Results can change compared with earlier runs because these 24 models are now searched. Restoring their searches does not establish biological specificity: issue #56 reports potentially broad HasD matches, so the existing HasD cutoff still requires biological benchmarking. No new specificity calibration is claimed by this fix.

Run the regression checks with `python3 -m unittest discover -s tests -v`.

### Intermediate outputs

By default, FeGenie removes its known preprocessing category summaries, clustered summaries and Geobacter/Thermincola BLAST tables. Use `--keep_intermediates` to retain those files for inspection. Cleanup leaves the final reports, BAM-specific abundance CSVs, ORF calls, HMM results and unrelated files intact.

See [the fork reconciliation notes](docs/fork-reconciliation.md) for the changes combined from the academic and MAB repositories.

## Tutorial (Binder)

FeGenie introductory slideshow:

[Content](https://github.com/biovcnet/topic-functional-annotation/blob/master/Lesson-4/FeGenie%20intro%20and%20tutorial.pdf) | [Video presentation](https://www.youtube.com/watch?v=sp5ZDcHaYOc&t=24s)

FeGenie video tutorial:

[Content](https://github.com/biovcnet/topic-functional-annotation/blob/master/Lesson-4/README.md) | [Video presentation](https://www.youtube.com/watch?v=WV0GAGSD4kc)

To start the tutorial, hit the "launch binder" button below, and follow the commands in "Walkthrough".

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/Arkadiy-Garber/bvcn-binder-FeGenie/master?urlpath=lab)

(Initially forked from [here](https://github.com/binder-examples/conda). Thank you to the [Binder](https://mybinder.org/) team.)

### Walkthrough

Enter the main FeGenie directory:

    cd FeGenie

Print the FeGenie help menu:

    FeGenie.py -h

Run FeGenie on the test dataset:

    FeGenie.py -bin_dir genomes/ -bin_ext fna -out fegenie_out

Go into the output directory and inspect the output files:

    cd fegenie_out
    less FeGenie-geneSummary-clusters.csv

Run FeGenie on gene calls:

    FeGenie.py -bin_dir ORFs/ -bin_ext faa -out fegenie_out --orfs

Run FeGenie on gene calls and use a reference database (RefSeq sub-sample) for cross-validation:

    FeGenie.py -bin_dir ORFs/ -bin_ext faa -out fegenie_out --orfs -ref refseq_db/refseq_nr.sample.faa

### Running with Docker

If running FeGenie with Docker, the only dependency you need installed is Docker itself ([installation guide](https://docs.docker.com/install/)).

With Docker installed, you can run FeGenie like this:

    docker run -it -v $(pwd):/data --env iron_hmms=/data/hmms/iron --env rscripts=/data/rscripts note/fegenie-deps ./FeGenie.py -bin_dir /data/test_dataset -bin_ext txt -out fegenie_out -t $(nproc)

`./FeGenie.py ...` follows the normal non-Dockerized flow of arguments.

Be aware that you need to mount the directories containing the files FeGenie is supposed to read. If you are not familiar with Docker, run the `docker run` command from the directory into which you cloned the FeGenie repository. If all the files you pass to FeGenie are inside this directory and you use relative file paths (for example `hmms/iron`), everything should work as expected.

### Upcoming updates (suggestions welcome via Issues)

1. Ability to accept previously annotated genomes and gene calls
2. Include Cytochrome 579 (and possible rusticyanin)
3. Improve delineation between MtrA and MtoA for better resolution of iron reduction vs. iron oxidation
4. Option to report absolute values for gene counts rather than normalized gene counts
5. Include option to release all results regardless of whether reporting rules were met
6. Identification of iron-sulfur proteins
