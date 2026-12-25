# gromtools 1.0.0

First public release. The R and C++ code is the same as in gromtools 0.1.0,
the version used for the analyses in Anyfantakis et al., *Bioinformatics*
2026;42(10):btag719
([doi:10.1093/bioinformatics/btag719](https://doi.org/10.1093/bioinformatics/btag719)).
That version is archived on [Zenodo](https://zenodo.org/records/21926165) with
the paper's benchmarking scripts and logs.

* `read_db_dir()` loads prediction models from a directory of SQLite databases.
* `grom_impute()` imputes genetically regulated omics values from
  chromosome-split PLINK2 files and writes them to disk. Genotype reading,
  computation and writing can each use several threads.
* `grom_read()` reads selected models, genes and samples from the output.
* `citation("gromtools")` gives the reference for the paper.
