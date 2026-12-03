:tocdepth: 1

Announcements
=============

.. raw:: html

   <p>Go to: <select class="jump-menu" aria-label="Go to a release"></select></p>

GTDB-Tk 2.9.0 available
-----------------------

*December 3, 2026*

* GTDB-Tk version ``2.9.0`` is now available. No new reference data is required (R232).
* Genomes are placed with `gPlace <https://github.com/cmc-aau/gPlace>`_ instead of pplacer. Bacterial genomes are placed in the full bacterial tree (divide-and-conquer is removed), so some bacterial classifications can differ from 2.8.x.
* By default gPlace needs ~310 GiB of memory for bacteria; use ``--gplace_max_memory`` (e.g. ``64G``) on smaller machines.
* GTDB-Tk now requires Python >= 3.12. ``--full_tree``, ``--scratch_dir`` and ``--pplacer_cpus`` are deprecated, and ``pplacer_taxonomy`` is renamed ``placement_taxonomy`` in ``summary.tsv``.
* Fixes hangs on macOS (`#723 <https://github.com/Ecogenomics/GTDBTk/pull/723>`_) and missing columns in ``ani_closest.tsv`` (`#735 <https://github.com/Ecogenomics/GTDBTk/pull/735>`_).

GTDB-Tk 2.8.0 available
-----------------------

*October 13, 2026*

* GTDB-Tk version ``2.8.0`` is now available. No new reference data is required (R232).
* ``classify`` and ``classify_wf`` now apply the same species-assignment rule and report the same ``other_related_references``; some genomes previously assigned by the ANI screen in ``classify_wf`` are now placed in the reference tree. This only affects fuzzy species in condensed genera, whose ANI radius is above the default 95% (4 of 10,000 GlobDB genomes in our tests). See the change log for details.
* This release restores reporting of ``other_related_references`` and ``warnings`` for genomes that are not assigned to a species because their ANI falls below the closest representative's circumscription radius; this information was lost in a previous version.
* The "outside the ANI radius" warning is now raised only when the query's ANI exceeds the minimum species radius (~95%) but remains below the closest representative's radius, and a separate warning distinguishes cases where the ANI is sufficient but the alignment fraction is below threshold.
* The ``other_related_references`` field is now capped at the 50 closest references to avoid very large entries.

GTDB-Tk 2.7.2 available
-----------------------

*May 8, 2026*

* GTDB-Tk version ``2.7.2`` is now available.
* This release fixed the "warning_counter" error during the placement in the bacterial backbone reference tree.
* It removes the `--skip_ani_screen` option from the `test` command.


GTDB-Tk 2.7.1 available
-----------------------

*April 17, 2026*

* GTDB-Tk version ``2.7.1`` is now available.
* This release fixes an MD5 mismatch in the ``check_install`` configuration.
* Although all genomes are classified with ``skani``, selecting ``--place_species`` still requires ``_bac_gids``, ``_ar_gids``, and ``bac_ar_diff`` for downstream processing.

GTDB-Tk 2.7.0 available
-----------------------

*April 15, 2026*

* GTDB-Tk version ``2.7.0`` is now available.
* This version of GTDB-Tk compatible with the new version of the GTDB-Tk reference package (Release 232).
  `gtdbtk_r232_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/>`_.



GTDB-Tk 2.6.2 available
-----------------------

*January 29, 2026*

* GTDB-Tk version ``2.6.2`` is now available.

* This release resolves crash when running GTDB-Tk in a directory with an existing stage log.

GTDB-Tk 2.6.1 available
-----------------------

*December 12, 2025*

* GTDB-Tk version ``2.6.1`` is now available.

* This release resolves the check_install error that reports ``Path not set for StageLogger``


GTDB-Tk 2.6.0 available
-----------------------

*December 10, 2025*

* GTDB-Tk version ``2.6.0`` is now available.


GTDB-Tk 2.5.2 available
-----------------------

*September 12, 2025*

* GTDB-Tk version ``2.5.2`` is now available.

* This release resolves the ani_screen error that reports ``TypeError: bool() undefined when iterable == total == None``.


GTDB-Tk 2.5.1 available
-----------------------

*September 9, 2025*

* GTDB-Tk version ``2.5.1`` is now available.


GTDB-Tk 2.5.0 available
-----------------------

*September 8, 2025*

* GTDB-Tk version ``2.5.0`` is now available.
* This version of GTDB-Tk compatible with the new version of the GTDB-Tk reference package (Release 226).
  `gtdbtk_r226_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/>`_.


GTDB-Tk 2.4.1 available
-----------------------

*April 16, 2025*

* GTDB-Tk version ``2.4.1`` is now available.
* This version of GTDB-Tk compatible with the new version of the GTDB-Tk reference package (Release 226).
  `gtdbtk_r226_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/>`_.


GTDB R226 available
-----------------------

*April 16, 2025*

* GTDB Release 226 is now available and will be used from version ``2.4.1`` and up.
* This version of GTDB-Tk is compatible with both release220 and release226 of the GTDB-Tk reference package.
  `gtdbtk_r226_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release226/226.0/auxillary_files/>`_.

GTDB-Tk 2.4.0 available
-----------------------

*April 24, 2024*

* GTDB-Tk version ``2.4.0`` is now available.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package (Release 220).
  `gtdbtk_r220_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/>`_.



GTDB-Tk 2.3.0 available
-----------------------

*May 09, 2023*

* GTDB-Tk version ``2.3.0`` is now available.
* This version of GTDB-Tk **does not** require a new version of the GTDB-Tk reference package.


GTDB R214 available
-------------------

*April 31, 2021*

* GTDB Release 214 is now available and will be used from version ``2.3.0`` and up.
* This version of GTDB-Tk is compatible with both release207 and release214 of the GTDB-Tk reference package.
  `gtdbtk_r214_data.tar.gz <https://data.gtdb.ecogenomic.org/releases/release214/214.0/auxillary_files/>`_.


GTDB-Tk 2.2.0 available
-----------------------

*February 14, 2023*

* GTDB-Tk version ``2.2.0`` is now available.
* This version of GTDB-Tk **does not** require a new version of the GTDB-Tk reference package.


GTDB-Tk 2.1.0 available
-----------------------

*May 11, 2022*

* GTDB-Tk version ``2.1.0`` is now available.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  `gtdbtk_r207_v2_data.tar.gz <https://data.ace.uq.edu.au/public/gtdb/data/releases/release207/207.0/auxillary_files>`_.



GTDB R207 available
-------------------

*April 8, 2022*

* GTDB Release 207 is now available and will be used from version ``2.0.0`` and up.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  `gtdbtk_r207_data.tar.gz <https://data.ace.uq.edu.au/public/gtdb/data/releases/release207/207.0/auxillary_files>`_.


GTDB R202 available
-------------------

*April 23, 2021*

* GTDB Release 202 is now available and will be used from version ``1.5.0`` and up.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  `gtdbtk_r202_data.tar.gz <https://data.ace.uq.edu.au/public/gtdb/data/releases/release202/202.0/auxillary_files>`_.


GTDB R95 available
------------------

*July 17, 2020*

* GTDB Release 95 is now available and will be used from version ``1.3.0`` and up.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  `gtdbtk_r95_data.tar.gz <https://data.ace.uq.edu.au/public/gtdb/data/releases/release95/95.0/auxillary_files>`_.


GTDB R89 available
------------------

*Jun 21, 2019*

* GTDB Release 89 is now available and will be used from version ``0.3.0`` and up.
* This version of GTDB-Tk requires a new version of the GTDB-Tk reference package
  `gtdbtk_r89_data.tar.gz <https://data.ace.uq.edu.au/public/gtdb/data/releases/release89/89.0>`_.



Python 2 end of life
--------------------

*Dec 5, 2019*

* GTDB-Tk has been migrated to Python 3 as of ``1.0.0``.
* Python 2 is no longer supported, apologies for any inconvenience.

