# GTDB-Tk

[![PyPI](https://img.shields.io/pypi/v/gtdbtk.svg)](https://pypi.python.org/pypi/gtdbtk)
[![PyPI Downloads](https://pepy.tech/badge/gtdbtk)](https://pepy.tech/project/gtdbtk)
[![Bioconda](https://img.shields.io/conda/vn/bioconda/gtdbtk.svg?color=43b02a)](https://anaconda.org/bioconda/gtdbtk)
[![BioConda Downloads](https://img.shields.io/conda/dn/bioconda/gtdbtk.svg?style=flag&label=downloads&color=43b02a)](https://anaconda.org/bioconda/gtdbtk)
[![Docker Image Version (latest by date)](https://img.shields.io/docker/v/ecogenomic/gtdbtk?sort=date&color=299bec&label=docker)](https://hub.docker.com/r/ecogenomic/gtdbtk)
[![Docker Pulls](https://img.shields.io/docker/pulls/ecogenomic/gtdbtk?color=299bec&label=pulls)](https://hub.docker.com/r/ecogenomic/gtdbtk)

GTDB-Tk is a software toolkit for assigning objective taxonomic classifications to bacterial and archaeal genomes based 
on the Genome Database Taxonomy ([GTDB](https://gtdb.ecogenomic.org/)). It is designed to work with recent advances that 
allow hundreds or thousands of metagenome-assembled genomes (MAGs) to be obtained directly from environmental samples. 
It can also be applied to isolate and single-cell genomes. The GTDB-Tk is open source and released under the 
[GNU General Public License (Version 3)](https://www.gnu.org/licenses/gpl-3.0.en.html).

Notifications about GTDB-Tk releases will be available through the [GTDB Bluesky](https://bsky.app/profile/ace-gtdb.bsky.social) 
account and the [GTDB Announcements Forum](https://forum.gtdb.ecogenomic.org/c/announcements/10).

Please post questions and issues related to GTDB-Tk on the Issues section of the GitHub repository. Questions 
related to the [GTDB](https://gtdb.ecogenomic.org/) can be posted on the [GTDB Forum](https://forum.gtdb.ecogenomic.org/) 
or sent to the [GTDB team](https://gtdb.ecogenomic.org/about).


## 🚀 Getting started

Be sure to check the [hardware requirements](https://ecogenomics.github.io/GTDBTk/installing/index.html), then choose your preferred method:

* [Bioconda](https://ecogenomics.github.io/GTDBTk/installing/bioconda.html)
* [Docker](https://ecogenomics.github.io/GTDBTk/installing/docker.html)
* [pip](https://ecogenomics.github.io/GTDBTk/installing/pip.html)


## 📖 Documentation

Documentation for GTDB-Tk can be found [here](https://ecogenomics.github.io/GTDBTk/).


## 🔄 What's changed in v2.9.0

* **No new reference data required:** v2.9.0 uses the same R232 reference package as v2.7.x and v2.8.x.
* **pplacer is replaced by [gPlace](https://github.com/cmc-aau/gPlace)**, which gives the same placements with far less memory and time. It is installed automatically with GTDB-Tk.
* **Bacterial genomes are placed in the full bacterial tree:** the divide-and-conquer approach (backbone and class-level trees) is removed, so bacterial classifications can differ from v2.8.x (they match `--full_tree` in earlier versions).
* **New `--gplace_max_memory` option** (e.g. `64G`): gPlace places the tree tile by tile within that limit, with identical results. Without it, gPlace places untiled, which needs more memory than v2.8.x for bacterial genomes (~300 GB, against ~140 GB with divide-and-conquer).
* **Python >= 3.12** is now required.
* `--full_tree` and `--scratch_dir` are ignored and `--pplacer_cpus` is read as `--gplace_cpus`; they will be removed in the next release. The `pplacer_taxonomy` column of `summary.tsv` is renamed `placement_taxonomy`.
* **Fixed hangs on macOS** ([#723](https://github.com/Ecogenomics/GTDBTk/pull/723)): parallel steps such as Prodigal no longer hang under the `spawn` start method. Thanks [@cmkobel](https://github.com/cmkobel) for the fix!
* The `split` folder of the reference package (divide-and-conquer) is no longer used and will be removed from the next reference package (R237).

See the [change log](https://ecogenomics.github.io/GTDBTk/changelog.html) for the full list.

## 🔄 What's changed in v2.8.0

* **No new reference data required:** v2.8.0 uses the same R232 reference package as v2.7.x.
* **`classify` and `classify_wf` now report the same metadata.** `other_related_references` lists only references with AF ≥ `--min_af`, closest first, and genomes not assigned by the ANI screen now report their closest references and warnings in `classify_wf` too ([#717](https://github.com/Ecogenomics/GTDBTk/issues/717)).
* **Classifications are unchanged except for fuzzy species in condensed genera, and only in `classify_wf`** (4 of 10,000 [GlobDB](https://globdb.org/) genomes in our tests). In condensed genera, species are circumscribed more narrowly: their ANI radius is above the default 95%. If a genome falls outside the radius of its closest reference (AF ≥ `--min_af`), v2.7.x `classify_wf` could still assign it to a more distant species whose radius it falls within. v2.8.0 no longer does this; it applies the rule `classify` has always used.
    * *Example:* a genome has 97% ANI to representative A, a fuzzy species with a radius of 98%, and 96% ANI to representative B (radius 95%), both with AF ≥ 0.5. A is the closest reference, but the genome is outside A's radius. v2.7.x `classify_wf` assigned the genome to B's species; v2.8.0 (like `classify`) leaves the species unassigned (`s__`), lists A and B in `other_related_references`, and adds the warning that the genome falls outside the closest representative's ANI radius.
* Output directories whose ANI screen was produced by an earlier version are re-screened when resumed.

See the [change log](https://ecogenomics.github.io/GTDBTk/changelog.html) for the full list.

## ✨ New Features

GTDB-Tk v2.7.0+ includes the following new features:
* **Pre-sketched skani database:** GTDB-Tk now uses a skani pre-sketched database of the GTDB representative genomes. This significantly reduces the database storage footprint from 198 GB (in Release 232) down to 98 GB.
* **Representative genomes availability:** The GTDB representative genomes are now available via the "Download" page on the GTDB website.
* **Deprecated flag:** Because the database is already sketched natively, the `--skani_sketch_dir` flag is now deprecated.
* **Replaced `--skip_ani_screen` with `--place_species`:** The `--skip_ani_screen` flag is now deprecated in v2.7.0 and has been replaced by the `--place_species` flag. The logic has been updated to reflect the new database structure:
    * *Previously:* Using `--skip_ani_screen`, genomes placed in a genus by pplacer were only compared to representative genomes within that specific genus. 
    * *Now:* Because the database is a single skani sketch, user genomes are compared against *all* GTDB reference genomes once at the very beginning of the pipeline. When the new `--place_species` flag is selected, the genomes are still explicitly placed in the reference tree.

**⚠️ MEMORY:** From v2.9.0, placement with gPlace needs about 300 GB of RAM for the full bacterial tree by default; use `--gplace_max_memory` (e.g. `64G`) to place within a lower limit, with identical results.

## 📈 Performance
Using ANI screen "can" reduce computation by >50%, although it depends on the set of input genomes. A set of input genomes consisting primarily of new species will not benefit from ANI screen as much as a set of genomes that are largely assigned to GTDB species clusters. In the latter case, the ANI screen will reduce the number of genomes that need to be placed in the reference tree which reduces computation time substantially (between 25% and 60% in our testing).

## 📚 References

GTDB-Tk is described in:

* Chaumeil PA, et al. 2022. [GTDB-Tk v2: memory friendly classification with the Genome Taxonomy Database](https://academic.oup.com/bioinformatics/advance-article-abstract/doi/10.1093/bioinformatics/btac672/6758240?utm_source=advanceaccess&utm_campaign=bioinformatics&utm_medium=email). <i>Bioinformatics</i>, btac672.
* Chaumeil PA, et al. 2019. [GTDB-Tk: A toolkit to classify genomes with the Genome Taxonomy Database](https://academic.oup.com/bioinformatics/advance-article-abstract/doi/10.1093/bioinformatics/btz848/5626182). <i>Bioinformatics</i>, btz848.

The Genome Taxonomy Database (GTDB) is described in:

* Parks, D.H., et al. (2021). [GTDB: an ongoing census of bacterial and archaeal diversity through a phylogenetically consistent, rank normalized and complete genome-based taxonomy](https://academic.oup.com/nar/advance-article/doi/10.1093/nar/gkab776/6370255). <i>Nucleic Acids Research</i>, <b>50</b>: D785–D794.
* Rinke, C, et al. (2021). [A standardized archaeal taxonomy for the Genome Taxonomy Database](https://www.nature.com/articles/s41564-021-00918-8). <i>Nature Microbiology</i>, <b>6</b>: 946–959.
* Parks, D.H., et al. 2020. [A complete domain-to-species taxonomy for Bacteria and Archaea](https://rdcu.be/b3OI7). <i>Nature Biotechnology</i>, https://doi.org/10.1038/s41587-020-0501-8.
* Parks DH, et al. 2018. [A standardized bacterial taxonomy based on genome phylogeny substantially revises the tree of life](https://www.nature.com/articles/nbt.4229). <i>Nature Biotechnology</i>, http://dx.doi.org/10.1038/nbt.4229.
 

We strongly encourage you to cite the following 3rd party dependencies:

* Matsen FA, et al. 2010. [pplacer: linear time maximum-likelihood and Bayesian phylogenetic placement of sequences onto a fixed reference tree](https://www.ncbi.nlm.nih.gov/pubmed/21034504). <i>BMC Bioinformatics</i>, 11:538. (Placement uses [gPlace](https://github.com/cmc-aau/gPlace), which reproduces pplacer.)
* Shaw J. and Yu Y.W. 2023. [Fast and robust metagenomic sequence comparison through sparse chaining with skani](https://www.nature.com/articles/s41592-023-02018-3). <i>Nature Methods</i>, 20, pages1661–1665 (2023).
* Hyatt D, et al. 2010. [Prodigal: prokaryotic gene recognition and translation initiation site identification](https://www.ncbi.nlm.nih.gov/pubmed/20211023). <i>BMC Bioinformatics</i>, 11:119. doi: 10.1186/1471-2105-11-119.
* Price MN, et al. 2010. [FastTree 2 - Approximately Maximum-Likelihood Trees for Large Alignments](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2835736/). <i>PLoS One</i>, 5, e9490.
* Eddy SR. 2011. [Accelerated profile HMM searches](https://www.ncbi.nlm.nih.gov/pubmed/22039361). <i>PLOS Comp. Biol.</i>, 7:e1002195.


## © Copyright

Copyright 2017 Pierre-Alain Chaumeil. See LICENSE for further details.
