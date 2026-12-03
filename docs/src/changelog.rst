:tocdepth: 1


Change log
==========

.. raw:: html

   <p>Go to: <select class="jump-menu" aria-label="Go to a release"></select></p>

2.9.0
-----

**No new reference data required**: GTDB-Tk 2.9.0 uses the same R232 reference package as 2.7.x and 2.8.x.

Major changes:

* Genomes are placed in the reference trees with `gPlace <https://github.com/cmc-aau/gPlace>`_ instead of pplacer and guppy. gPlace gives the same placements as pplacer v1.1.alpha19 with far less memory and time. It is installed automatically with GTDB-Tk (``gtdb-gplace`` on PyPI and Bioconda).
* The divide-and-conquer approach for bacterial genomes (backbone tree, then class-level trees) is removed: bacterial genomes are placed directly in the full bacterial reference tree. Bacterial classifications can therefore differ from those of 2.8.x (divide-and-conquer by default); they match ``--full_tree`` in earlier versions.
* New ``--gplace_max_memory`` option for ``classify`` and ``classify_wf``: the memory gPlace may use (e.g. ``64G``). If placement does not fit, gPlace places the tree tile by tile, with identical results. See :ref:`faq_memory`.
* **Memory:** without ``--gplace_max_memory``, gPlace places untiled, which needs more memory than 2.8.x for bacterial genomes (~310 GiB, against ~140 GiB with divide-and-conquer). Set ``--gplace_max_memory`` on machines with less memory.
* GTDB-Tk now requires Python >= 3.12 (required by gPlace).

Deprecated (removed in the next release):

* ``--full_tree`` and ``--scratch_dir`` are ignored, with a warning.
* ``--pplacer_cpus`` is read as ``--gplace_cpus``, with a warning.
* The ``split`` folder of the reference package (divide-and-conquer) is no longer used and will be removed from the next reference package (R237).

Changes:

* ``summary.tsv``: the ``pplacer_taxonomy`` column is renamed ``placement_taxonomy``.
* Output files: ``classify/intermediate_results/pplacer/`` is now ``classify/intermediate_results/gplace/`` (``gplace.<domain>.json``, ``gplace.<domain>.out``), and ``classification_pplacer.tsv`` is now ``classification_gplace.tsv``. The backbone and class-level trees (``<prefix>.backbone.bac120.classify.tree``, ``<prefix>.bac120.classify.tree.<index>.tree``) and ``<prefix>.bac120.tree.mapping.tsv`` are no longer written: bacterial genomes are in ``<prefix>.bac120.classify.tree``.
* gPlace warnings (e.g. genomes without a placement) are copied to the GTDB-Tk log.
* The number of placement CPUs is no longer capped at 64.
* ``check_install`` checks for ``gplace`` instead of ``pplacer`` and ``guppy``.
* ``gtdbtk.json`` no longer records ``scratch_dir`` and ``full_tree``; output directories from earlier versions can still be resumed.
* DendroPy is pinned below version 5, which writes the genome IDs in trees without quotes.
* Packaging: SPDX license (``GPL-3.0-or-later``), dependency minimums raised to what gtdb-gplace requires (``numpy >= 1.26``, ``tqdm >= 4.67``, ``dendropy >= 4.6``), the repository's ``tests`` package is no longer installed, and the sdist includes the full test suite.

Bug Fixes:

* (`#723 <https://github.com/Ecogenomics/GTDBTk/pull/723>`_) GTDB-Tk no longer hangs in parallel steps such as "Running Prodigal" (``AttributeError: 'Parallel' object has no attribute '__process_manager'``) under the ``spawn`` and ``forkserver`` start methods, the default on macOS since Python 3.8 and on Linux from Python 3.14 (`#619 <https://github.com/Ecogenomics/GTDBTk/issues/619>`_, `#683 <https://github.com/Ecogenomics/GTDBTk/issues/683>`_). Thanks @cmkobel for the fix and the tests.
* (`#735 <https://github.com/Ecogenomics/GTDBTk/pull/735>`_) ``ani_rep``: genomes without any skani hit now have all six columns in ``ani_closest.tsv`` (the last one was missing). Thanks @chenyangsu for the fix and the test.
* ``gtdb_to_ncbi_majority_vote``: updated for gPlace (bacterial genomes are read from the full bacterial tree; the backbone and class-level code is removed). The ``gtdb_to_ncbi_majority_vote`` command now works: its module moved to ``gtdbtk/scripts/``, and ``gtdb_to_ncbi_majority_vote.py`` is still installed.
* With ``--force``, genomes that Prodigal fails to process and empty FASTA files are reported in the summary with the reason, instead of being silently dropped.
* If every genome not assigned by the ANI screen fails Prodigal, the ANI-assigned genomes are still reported in the summary.
* ``classify``: genomes filtered out by ``align`` or failed in ``identify`` are reported in the summary even when no genome of their domain is left to place.
* ``gtdbtk -v`` no longer reports an older PyPI release as "a newer version".

2.8.0
-----

**No new reference data required**: GTDB-Tk 2.8.0 uses the same R232 reference package as 2.7.x. The minor version bump reflects changes to ``classify_wf`` results (see below).

Bug Fixes:

* (`#717 <https://github.com/Ecogenomics/GTDBTk/issues/717>`_) Restores the ``other_related_references`` and ``warnings`` fields for genomes not assigned to a species because their ANI falls below the closest representative's circumscription radius.

Changes:

* ``classify`` and ``classify_wf`` now apply the same species-assignment rule: the closest reference passing the AF threshold is taken, and only that reference is checked against its ANI radius. Some genomes previously assigned by the ANI screen in ``classify_wf`` are now placed in the reference tree instead.
* ``classify``: the assigned reference is no longer repeated in ``other_related_references``, and a single other reference is no longer dropped.
* AF values are now rounded identically in ``classify`` and ``classify_wf`` (floating-point noise and double rounding could differ by 0.001).
* ``other_related_references`` only lists references with AF >= ``--min_af``, closest first (the ANI screen previously listed an arbitrary 50, including low-AF hits).
* New file ``classify/ani_screen/<prefix>.ani_screen_unassigned_hits.tsv.gz``: skani hits of genomes not assigned by the ANI screen.
* AF in ``ani_summary.tsv`` is written at full precision instead of 5 decimals.
* ``gtdbtk.json`` has a new ``unassigned_hits_file`` field in the ANI screen step; older GTDB-Tk versions cannot resume from it.
* Resuming ``classify_wf`` in an output directory whose ANI screen was produced by GTDB-Tk < 2.8.0 now reruns the ANI screen instead of reusing it, so below-radius / low-AF reporting is not silently skipped.

2.7.2
-----

Bug Fixes:

* (`#705 <https://github.com/Ecogenomics/GTDBTk/issues/705>`_) Fixes the "warning_counter" error during the placement in the bacterial backbone reference tree.
* (`#701 <https://github.com/Ecogenomics/GTDBTk/issues/701>`_) Removes the ``--skip_ani_screen`` option from the ``test`` command.


2.7.1
-----

Bug Fixes:

* (`#699 <https://github.com/Ecogenomics/GTDBTk/issues/699>`_) Although all genomes are classified with ``skani``, selecting ``--place_species`` still requires ``_bac_gids``, ``_ar_gids``, and ``bac_ar_diff`` for downstream processing.
* (`#698 <https://github.com/Ecogenomics/GTDBTk/issues/698>`_) Fixes an MD5 mismatch in the ``check_install`` configuration.


2.7.0
-----

Bug Fixes:

* (`#684 <https://github.com/Ecogenomics/GTDBTk/issues/684>`_) Remove 'name' from JSON data before unpacking into Step classes.

Major Changes:

* **Pre-sketched skani database:** GTDB-Tk now uses a skani pre-sketched database of the GTDB representative genomes. This significantly reduces the database storage footprint from 198 GB (in Release 232) down to 98 GB.
* **Representative genomes availability:** The GTDB representative genomes are now available via the "Download" page on the GTDB website.
* **Deprecated flag:** Because the database is already sketched natively, the ``--skani_sketch_dir`` flag is now deprecated.
* **Replaced ``--skip_ani_screen`` with ``--place_species``:** The ``--skip_ani_screen`` flag is now deprecated in v2.7.0 and has been replaced by the ``--place_species`` flag. The logic has been updated to reflect the new database structure:
    * *Previously:* Using ``--skip_ani_screen``, genomes placed in a genus by pplacer were only compared to representative genomes within that specific genus.
    * *Now:* Because the database is a single skani sketch, user genomes are compared against *all* GTDB reference genomes once at the very beginning of the pipeline. When the new ``--place_species`` flag is selected, the genomes are still explicitly placed in the reference tree.

2.6.1
-----

Bug Fixes:

* (`#680 <https://github.com/Ecogenomics/GTDBTk/issues/680>`_) This release resolves the check_install error that reports ``Path not set for StageLogger``

2.6.0
-----

Major Changes:

* GTDB-Tk has now a fixed version for skani (v0.3.1) and pplacer (v1.1.alpha19) to i) ensure reproducibility of results and ii) use the sketch format compatible with skani v0.3.1.
* The limit of number of genomes compared in dense genera has been removed.This ensures that all representative genomes in a genus are compared, preventing incorrect species assignments when the closest genome by ANI is outside the previous 100-genome limit. This is especially important in dense genera like Collinsella and significantly improves classification accuracy, even if runtime increases slightly.

Bug Fixes:

* (`#670 <https://github.com/Ecogenomics/GTDBTk/issues/670>`_), (`#674 <https://github.com/Ecogenomics/GTDBTk/issues/674>`_),(`#668 <https://github.com/Ecogenomics/GTDBTk/issues/668>`_) Fixed an issue where GTDB-Tk would crash when using pplacer v1.1.alpha20. This issue is now resolved by fixing pplacer to v1.1.alpha19.
* (`#671 <https://github.com/Ecogenomics/GTDBTk/issues/671>`_) The limit of number of genomes compared in dense genera has been removed.
* (`#672 <https://github.com/Ecogenomics/GTDBTk/issues/672>`_) skani is now fixed to v0.3.1 to and uses ``sketch`` + ``search`` commands instead of ``dist``.
* (`#665 <https://github.com/Ecogenomics/GTDBTk/issues/665>`_) GTDB-Tk now uses skani v0.3.1 and have a option to save the sketch db for reference genomes for future use( ``--skani_sketch_dir`` ).
* (`#669 <https://github.com/Ecogenomics/GTDBTk/issues/669>`_) BaseModel from pydantic is now replaces by DataClass to avoid warnings with pydantic v2.x.

2.5.2
-----

Bug Fixes:

* This release resolves the ani_screen error that reports ``TypeError: bool() undefined when iterable == total == None``.  (`#663 <https://github.com/Ecogenomics/GTDBTk/issues/663>`_) (`#662 <https://github.com/Ecogenomics/GTDBTk/issues/662>`_)

2.5.1
-----

Bug Fixes:

* (`#658 <https://github.com/Ecogenomics/GTDBTk/issues/658>`_) Implement progress bar for comparison process.


2.5.0
-----

Major Changes:

* GTDB-Tk now uses **Skani exclusively** for genome clustering, replacing the previous Mash/Skani hybrid approach. This change simplifies the CLI and removes the dependency on Mash, streamlining installation and execution.

Bug Fixes:

* (`#644 <https://github.com/Ecogenomics/GTDBTk/issues/644>`_), (`#641 <https://github.com/Ecogenomics/GTDBTk/issues/641>`_) Fixed compatibility with recent versions of NumPy (≥1.24), which removed the ``tostring()`` method from ``numpy.ndarray``.
* (`#650 <https://github.com/Ecogenomics/GTDBTk/issues/650>`_) Update CLI with an up-to-date taxon.


2.4.1
-----

Bug Fixes:

* (`#630 <https://github.com/Ecogenomics/GTDBTk/issues/630>`_) Fixed SyntaxWarning in Python 3.12 by using raw strings for regex in HMMResultsIO.py


2.4.0
-----

Bug Fixes:

* (`#576 <https://github.com/Ecogenomics/GTDBTk/issues/576>`_) When all genomes fail the prodigal step in the classify_wf, The
  bac120 summary file is still produced with the all failed genomes listed as 'Unclassified'
* (`#573 <https://github.com/Ecogenomics/GTDBTk/issues/573>`_) When running the 3 classify steps independently, a genome can be filtered out in the align
  step but still be classified in the identify step. To avoid duplication of row, the genome is classified with a warning.
* (`#540 <https://github.com/Ecogenomics/GTDBTk/issues/540>`_) Empty files are skipped during the sketch step of Mash,
  they are then catch in the prodigal step and are returned as 'Unclassified'
* (`#549 <https://github.com/Ecogenomics/GTDBTk/issues/549>`_) : ``--force`` has been modified to deal with #540. Prodigal
  wasn't returning the empty files as failed genomes, it was only skipping them. These genomes are now returned in the summary file and flagged as Unclassified.

Major Changes:

* FastANI has been replaced by skani as the primary tool for computing Average Nucleotide Identity (ANI).Users may notice slight variations in the results compared to those obtained using FastANI.
* In the generated ``summary.tsv`` files, several columns have been renamed for clarity and consistency. The following columns have been affected:

    - "``fastani_reference``" column has been renamed to "``closest_genome_reference``".
    - "``fastani_reference_radius``" column has been renamed to "``closest_genome_reference_radius``".
    - "``fastani_taxonomy``" column has been renamed to "``closest_genome_taxonomy``".
    - "``fastani_ani``" column has been renamed to "``closest_genome_ani``".
    - "``fastani_af``" column has been renamed to "``closest_genome_af``".

 These changes have been implemented to improve the readability and understanding of the data within the ``summary.tsv`` files. Users should update their scripts or processes accordingly to reflect these renamed column headers.



2.3.2
-----

Bug Fixes:

* (`#528 <https://github.com/Ecogenomics/GTDBTk/issues/528>`_) (`#529 <https://github.com/Ecogenomics/GTDBTk/issues/529>`_) setup.py has been modified to restrict pydantic version to >=1.9.2 and < 2.0a1

Minor Changes:

* (`#526 <https://github.com/Ecogenomics/GTDBTk/issues/526>`_) change captures the Mash stderr in a separate buffer ( Thanks @wasade for your contribution)

2.3.0
-----

Bug Fixes:

* (`#508 <https://github.com/Ecogenomics/GTDBTk/issues/508>`_) (`#509 <https://github.com/Ecogenomics/GTDBTk/issues/509>`_) If **ALL** genomes for a specific domain are either filtered out or classified with ANI they are now reported in the summary file.

Minor changes:

* (`#491 <https://github.com/Ecogenomics/GTDBTk/issues/491>`_) (`#498 <https://github.com/Ecogenomics/GTDBTk/issues/498>`_) Allow GTDB-Tk to show ``--help`` and ``-v`` without ``GTDBTK_DATA_PATH`` being set.
  * WARNING: This is a breaking change if you are importing GTDB-Tk as a library and importing values from ``gtdbtk.config.config``, instead you need to import as ``from gtdbtk.config.common import CONFIG`` then access values via ``CONFIG.<var>``
* (`#508 <https://github.com/Ecogenomics/GTDBTk/issues/508>`_) Mash distance is changed from 0.1 to 0.15 . This is will increase the number of FastANI comparisons but will cover cases wheere genomes have a larger Mash distance but a small ANI.
* (`#497 <https://github.com/Ecogenomics/GTDBTk/issues/497>`_) Add a ``convert_to_species`` function is GTDB-Tk to replace GCA/GCF ids with their GTDB species name
* Add ``--db_version`` flag to ``check_install`` to check the version of previous GTDB-Tk packages.

2.2.6
-----

Bug Fixes:

* (`#493 <https://github.com/Ecogenomics/GTDBTk/issues/493>`_) Fix issue with --full-tree flag (related to skipping ANI steps)

Minor changes:

* Change URL for documentation to 'https://ecogenomics.github.io/GTDBTk/installing/index.html'
* Improve portability of the ANI_screen step by regenerating the paths of reference genomes in the current filesystem for mash_db.msh


2.2.5
-----

Bug Fixes:

* gtdbtk.json is now reset when the pipeline is re run and the status of ani_Screen is not 'complete'

Minor changes:

* When using '--genes' , ANI steps are skipped and Warnings are raised to the user to
    inform them that classification is less accurate.
* (`#486 <https://github.com/Ecogenomics/GTDBTk/issues/486>`_) Environment variables can be used in GTDBTK_DATA_PATH
* 'is_consistent' function in 'mash.py' compares only the filenames, not the full paths
* Add cutoff arguments to PfamScan ( Thanks @AroneyS for the contribution)


2.2.5
-----

Bug Fixes:

* gtdbtk.json is now reset when the pipeline is re run and the status of ani_Screen is not 'complete'

Minor changes:

* When using '--genes' , ANI steps are skipped and Warnings are raised to the user to inform them that classification is less accurate.
* (`#486 <https://github.com/Ecogenomics/GTDBTk/issues/486>`_) Environment variables can be used in GTDBTK_DATA_PATH
* 'is_consistent' function in 'mash.py' compares only the filenames, not the full paths
* Add cutoff arguments to PfamScan ( Thanks @AroneyS for the contribution)

2.2.4
-----

Bug Fixes:

* (`#475 <https://github.com/Ecogenomics/GTDBTk/issues/475>`_) If all genomes are classified using ANI, Tk will skip the identify step and align steps

Minor changes:

* Add hidden '--skip_pplacer' flag to skip pplacer step ( useful for debugging)
* Improve documentation
* Convert stage_logger to a Singleton class
* Use existing ANI results if available


2.2.3
-----

Bug Fixes:

* Fix prodigal_fail_counter issue

2.2.2
-----

Bug Fixes:

* (`#471 <https://github.com/Ecogenomics/GTDBTk/issues/471>`_) Fix Pplacer issue


2.2.1
-----

Build:

* (`#470 <https://github.com/Ecogenomics/GTDBTk/issues/470>`_) Add missing Pydantic dependency.


2.2.0
-----

Minor changes:

* (`#433 <https://github.com/Ecogenomics/GTDBTk/issues/433>`_) Added additional checks to ensure that the ``--outgroup_taxon`` cannot be set to a domain (``root``, ``de_novo_wf``).
* (`#459 <https://github.com/Ecogenomics/GTDBTk/issues/459>`_ / `#462 <https://github.com/Ecogenomics/GTDBTk/issues/462>`_ ) Fix deprecated np.bool in prodigal_biolib.py. Special thanks to @neoformit for his contribution.
* (`#466 <http://github.com/Ecogenomics/GTDBTk/issues/466>`_) RED value has been rounded to 5 decimals after the comma.
* (`#451 <http://github.com/Ecogenomics/GTDBTk/issues/451>`_) Extra checks have been added when Prodigal fails.
* (`#448 <http://github.com/Ecogenomics/GTDBTk/issues/448>`_) Warning has been added when all the genomes are filtered out and not classified.

Bug Fixes:

* (`#420 <https://github.com/Ecogenomics/GTDBTk/issues/420>`_) Fixed an issue where GTDB-Tk might hang when classifying TIGRFAM markers (``identify``, ``classify_wf``, ``de_novo_wf``). Special thanks to @lfenske-93 and @sjaenick for their contribution.
* (`#428 <https://github.com/Ecogenomics/GTDBTk/issues/428>`_) Fixed an issue where the ``--gtdbtk_classification_file`` would raise an error trying to read the ``classify`` summary (``root``, ``de_novo_wf``).
* (`#439 <https://github.com/Ecogenomics/GTDBTk/issues/439>`_) Fix the pipeline when using protein files instead of nucleotide files. symlink uses absolute path instead.




2.1.1
-----

Documentation:

* (`#410 <https://github.com/Ecogenomics/GTDBTk/issues/410>`_) Add documentation for ``convert_to_itol``

Bug Fixes:

* (`#399 <https://github.com/Ecogenomics/GTDBTk/issues/399>`_) Fix ``--genes`` option attempting to create a directory.
* (`#400 <https://github.com/Ecogenomics/GTDBTk/issues/400>`_) Updated contig.py to fix inconsistent pplacer paths causing the program to crash.


2.1.0
-----

Major changes:

* GTDB-TK now uses a **divide-and-conquer** approach where the bacterial reference tree is split into multiple **class**-level subtrees. This reduces the memory requirements of GTDB-Tk from **320 GB** of RAM when using the full GTDB R07-RS207 reference tree to approximately **55 GB**. A manuscript describing this approach is in preparation. If you wish to continue using the full GTDB reference tree use the ``--full-tree`` flag. This is the main change from v2.0.0. The split tree approach has been modified from order-level trees to class-level trees to resolve specific classification issues (see `#383 <https://github.com/Ecogenomics/GTDBTk/issues/383>`_).
* Genomes that cannot be assigned to a domain (e.g. genomes with no bacterial or archaeal markers or genomes with no genes called by Prodigal) are now reported in the ``gtdbtk.bac120.summary.tsv`` as 'Unclassified'
* Genomes filtered out during the alignment step are now reported in the ``gtdbtk.bac120.summary.tsv`` or ``gtdbtk.ar53.summary.tsv`` as 'Unclassified Bacteria/Archaea'
* ``--write_single_copy_genes`` flag in now available in the ``classify_wf`` and ``de_novo_wf`` workflows.


Features:

* (`#392 <https://github.com/Ecogenomics/GTDBTk/issues/392>`_) ``--write_single_copy_genes`` flag available in workflows.
* (`#387 <https://github.com/Ecogenomics/GTDBTk/issues/392>`_) specific memory requirements set in classify_wf depending on the classification approach.


2.0.0
-----

Major changes:

* GTDB-TK now uses a **divide-and-conquer** approach where the bacterial reference tree is split into multiple order-level subtrees. This reduces the memory requirements of GTDB-Tk from **320 GB** of RAM when using the full GTDB R07-RS207 reference tree to approximately **35 GB**. A manuscript describing this approach is in preparation. If you wish to continue using the full GTDB reference tree use the ``--full-tree`` flag.
* Archaeal classification now uses a refined set of 53 archaeal-specific marker genes based on the recent publication by `Dombrowski et al., 2020 <https://www.nature.com/articles/s41467-020-17408-w>`_. This set of archaeal marker genes is now used by GTDB for curating the archaeal taxonomy.
* By default, all directories containing intermediate results are **now removed** by default at the end of the ``classify_wf`` and ``de_novo_wf`` pipelines. If you wish to retain these intermediates files use the ``--keep-intermediates`` flag.
* All MSA files produced by the ``align`` step are now compressed with gzip.
* The classification summary and failed genomes files are now the only files linked in the root directory of ``classify_wf``.


Features:

* (`#373 <https://github.com/Ecogenomics/GTDBTk/issues/373>`_) ``convert_to_itol`` to convert trees into iTOL format
* (`#369 <https://github.com/Ecogenomics/GTDBTk/issues/369>`_) Output FASTA files are compressed by default
* (`#369 <https://github.com/Ecogenomics/GTDBTk/issues/369>`_) Intermediate files will be removed by default when using classify/de-novo workflows unless specified by ``--keep_intermediates``
* (`#362 <https://github.com/Ecogenomics/GTDBTk/issues/362>`_) Add --genes flag for Error
* (`#360 <https://github.com/Ecogenomics/GTDBTk/issues/360>`_ / `#356 <https://github.com/Ecogenomics/GTDBTk/issues/356>`_) A warning will be displayed if pplacer fails to place a genome

**Important**

* This version is **not** backwards compatible with GTDB release 202.
* This version requires a `new reference package <https://data.gtdb.ecogenomic.org/releases/release207/207.0/auxillary_files/gtdbtk_r207_data.tar.gz>`_


1.7.0
-----

* (`#336 <https://github.com/Ecogenomics/GTDBTk/issues/336>`_) Warn the user if they have provided an incorrectly formatted taxonomy file.
* (`#348 <https://github.com/Ecogenomics/GTDBTk/issues/348>`_) Gracefully exit the program if no single copy hits could be identified.
* (`#351 <https://github.com/Ecogenomics/GTDBTk/issues/351>`_) Fixed an issue where GTDB-Tk would crash if spaces were present in the reference data path.
* (`#354 <https://github.com/Ecogenomics/GTDBTk/pull/354>`_) Added optional ``--tmpdir`` argument to set temporary directory (thanks `tr11-sanger <https://github.com/tr11-sanger>`_!).


1.6.0
-----

* (`#337 <https://github.com/Ecogenomics/GTDBTk/issues/337>`_) Set minimum ``tqdm`` version to ``4.35.0``
* (`#335 <https://github.com/Ecogenomics/GTDBTk/pull/335>`_) Fixed typo in output log messages (@fplaza)
* Removed the option to re-calculate RED values (``--recalculate_red``)

1.5.1
-----

* (`#327 <https://github.com/Ecogenomics/GTDBTk/issues/327>`_) Disallow spaces in genome names/file paths due to downstream application issues.
* (`#326 <https://github.com/Ecogenomics/GTDBTk/issues/326>`_) Disallow genome names that are blank.

1.5.0
-----

* (`#311 <https://github.com/Ecogenomics/GTDBTk/issues/311>`_) Updated GTDB-Tk to support R202.
  See https://ecogenomics.github.io/GTDBTk/installing/index.html#gtdb-tk-reference-data for instructions on downloading R202.


1.4.2
-----

* (`#311 <https://github.com/Ecogenomics/GTDBTk/issues/311>`_) Fixed --scratch_dir not working in v 1.4.1 for classify_wf
* (`#312 <https://github.com/Ecogenomics/GTDBTk/issues/311>`_) Automatic drop of genome leads to error in downstream modules of classify_wf


1.4.1
-----

* Updated GitHub CI/CD to trigger docker build / tag version on release.
* (`#255 <https://github.com/Ecogenomics/GTDBTk/issues/255>`_) (`#297 <https://github.com/Ecogenomics/GTDBTk/issues/297>`_)
  Fixed ``'Namespace' object has no attribute`` errors by adding default arguments to argparse.


1.4.0
-----

* Check if stdout is being piped to a file before adding colour.
* (`#283 <https://github.com/Ecogenomics/GTDBTk/issues/283>`_) Significantly improved ``classify`` performance (noticeable when running trees > 1,000 taxa).
* Automatically cap pplacer CPUs to 64 unless specifying ``--pplacer_cpus`` to prevent pplacer from hanging.
* (`#262 <https://github.com/Ecogenomics/GTDBTk/issues/262>`_) Added ``--write_single_copy_genes`` to the ``identify`` command. Writes unaligned single-copy AR53/BAC120 marker genes to disk.
* When running ``-version`` warn if GTDB-Tk is not running the most up-to-date version (disable via ``GTDBTK_VER_CHECK = False`` in ``config.py``). If GTDB-Tk encounters an error it will silently continue (3 second timeout).
* (`#276 <https://github.com/Ecogenomics/GTDBTk/issues/276>`_) Renamed the column ``aa_percent`` to ``msa_percent`` in ``summary.tsv`` (produced by ``classify``).
* (`#286 <https://github.com/Ecogenomics/GTDBTk/pull/286>`_) Fixed a file not found error when the reference data is a symbolic link (thanks `davidealbanese <https://github.com/davidealbanese>`_!).
* (`#277 <https://github.com/Ecogenomics/GTDBTk/issues/277>`_) Fixed an issue where if the user overrides the translation table using the optional 3rd column in the batchfile, the other coding density would appear as -100. Both translation table densities are now reported.
* The :ref:`commands/check_install` command now also checks that all third party binaries can be found on the system path.
* The ``align`` step is now approximately 10x faster.
* (`#289 <https://github.com/Ecogenomics/GTDBTk/issues/289>`_) Added ``--min_af`` to ``classify`` and ``classify_wf`` which allows the user to specify the minimum alignment fraction for FastANI.
* Added the ``--mash_db`` command to re-use the GTDB-Tk Mash reference database in ``ani_rep``.


1.3.0
-----

* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  (gtdbtk_r95_data.tar.gz) `available here <https://data.ace.uq.edu.au/public/gtdb/data/releases/release95/95.0/auxillary_files/gtdbtk_r95_data.tar.gz>`_.
* Updated reference package to use the **GTDB Release 95** taxonomy.
* Report if the species-specific ANI circumscription criteria is satisfied in the ``ani_closest.tsv`` file output by ``ani_rep``.
* Estimated time until completion has been dampened.


1.2.0
-----

* (`#241 <https://github.com/Ecogenomics/GTDBTk/issues/241>`_) Moved GTDB-Tk entry point to ``__main__.py`` instead of
  ``bin/gtdbtk`` to support execution in some HPC systems (``gtdbtk`` will still be aliased on install).
* (`#251 <https://github.com/Ecogenomics/GTDBTk/issues/251>`_) Allow parsing of FastANI v1.0 output files. However, a warning will be displayed to update FastANI.
* (`#254 <https://github.com/Ecogenomics/GTDBTk/issues/254>`_) Fixed an issue where ``--scratch_dir`` would fail, and not clean-up the mmap file.
* (`#242 <https://github.com/Ecogenomics/GTDBTk/pull/242>`_) Added the ``decorate`` command allowing the ``de novo workflow`` to be run
* (`#244 <https://github.com/Ecogenomics/GTDBTk/pull/244>`_) Added the ``infer_rank`` method which established the taxonomic ranks of internal nodes of user trees based on RED
* (`#248 <https://github.com/Ecogenomics/GTDBTk/pull/248>`_) If the identify command is run on the same directory, genomes which were already processed will be skipped.
* (`#248 <https://github.com/Ecogenomics/GTDBTk/pull/248>`_) Improved ``pplacer`` output with running the ``classify`` command.


1.1.0
-----

* In rare cases pplacer would assign an empty taxonomy string which would raise an error.
* (`#229 <https://github.com/Ecogenomics/GTDBTk/issues/229>`_) Genomes using windows line carriage ``\r\n`` would raise an error.
* (`#227 <https://github.com/Ecogenomics/GTDBTk/issues/227>`_) CentOS machines would fail when using ``~`` in paths.
* The bac120 symlink was pointing to the archaeal tree when using the ``root`` command.
* Updated the ``gtdb_to_ncbi_majority_vote.py`` script for translating taxonomy.
* (`#195 <https://github.com/Ecogenomics/GTDBTk/issues/195>`_) Added the ``--pplacer_cpus`` argument to specify the number of pplacer threads when running ``classify`` and ``classify_wf`` (#195).
* (`#198 <https://github.com/Ecogenomics/GTDBTk/issues/198>`_) The ``--debug`` flag of ``align`` outputs aligned markers to disk before trimming.
* (`#225 <https://github.com/Ecogenomics/GTDBTk/issues/225>`_) An optional third column in the ``--batchfile`` will specify an override to which translation table should be used.
  Leave blank to automatically determine the translation table (default).
* (`#131 <https://github.com/Ecogenomics/GTDBTk/issues/131>`_) Users can now specify genomes which have NCBI accessions, as long as they are not GTDB-Tk
  representatives (a warning will be raised).
* (`#191 <https://github.com/Ecogenomics/GTDBTk/issues/191>`_) Added a new command ``ani_rep`` which calculates the ANI of input genomes to all GTDB
  representative genomes.
* This command uses `Mash <https://github.com/marbl/Mash>`_ in a pre-filtering step. If pre-filtering is enabled (default)
  then ``mash`` will need to be on the system path. To disable pre-filtering use the ``--no_mash`` flag.
* (`#230 <https://github.com/Ecogenomics/GTDBTk/issues/235>`_) Improved how markers are used in determining the correct domain, and gene selection for the alignment.


1.0.2
-----

* Fixed an issue where FastANI threads would timeout with ``FastANI returned a non-zero exit code.``
* Versions affected: ``1.0.0``, and ``1.0.1``.


1.0.0
-----

* Migrated to **Python 3**, you must be running at least **Python 3.6** or later to use this version.
* ``check_install`` now does an exhaustive check of the reference data.
* Resolved an issue where gene calling would fail for low quality genomes (#192).
* Improved FastANI multiprocessing performance.
* Third party software versions are reported where possible.


0.3.3
-----

* A bug has been fixed which affected ``classify`` and ``classify_wf`` when using the ``--batchfile``
  argument with genome IDs that differed from the FASTA filename. This issue resulted in
  the assigned taxonomy being derived only from tree placement without any ANI
  calculations being considered. Consequently, in some cases genomes may have been classified as a new
  species within a genus when they should have been assigned to an existing species. If you have genomes
  with species assignments this bug did not impact you.
* Progress is now displayed for: hmmalign, and pplacer.
* Fixed an issue where the ``root`` command could not be run independently.
* Improved MSA masking performance.


0.3.2
-----

* FastANI calculations are more robust.
* Optimisation of RED calculations.
* Improved output messages when errors are encountered.


0.3.1
-----

* Pplacer taxonomy is now available in the summary file.
* FastANI species assignment will be selected over phylogenetic placement (Topology case).


0.3.0
-----

* Best translation table displayed in summary file.
* GTDB-Tk now supports gzipped genomes as inputs (``--extension gz``).
* By default, GTDB-Tk uses precalculated RED values.
* New option to recalculate RED value during classify step (``--recalculate_red``).
* New option to export the untrimmed reference MSA files.
* New option to skip_trimming during align step.
* New option to use a custom taxonomy file when rooting a tree.
* New FAQ page available.
* New output structure.


0.2.1
-----

* Species classification is now based strictly on the ANI to reference genomes
* The "classify" function now reports the closest reference genome in the summary file even if the ANI is <95%
* The summary.tsv file has 4 new columns: aa_percent, red_values, fastani_reference_radius, and warnings
* By default, the "align" function now performs the same MSA trimming used by the GTDB
* New pplacer support for writing to a scratch file (``--mmap-file`` option)
* Random seed option for MSA trimming has been added to allow for reproducible results
* Configuration of the data directory is now set using the environment variable ``GTDBTK_DATA_PATH`` (see pip installation)
* Perl dependencies has been removed
* Python libraries biolib, mpld3 and jinja have been removed
* This version requires a new version of the GTDB-Tk data package (gtdbtk.r86_v2_data.tar.gz) available `here <https://data.ace.uq.edu.au/public/gtdbtk/release_86/>`_


0.1.3
-----

* GTDB-Tk v0.1.3 has been released and addresses an issue with species assignments based on the placement of
  genomes in the reference tree. This impacted species assignment when submitting multiple closely related genomes.
  Species assignments reported by ANI were not impacted.


0.1.0
-----

* Updated to R86, requires `release 86 <https://data.ace.uq.edu.au/public/gtdbtk/release_86/>`_ to run.
