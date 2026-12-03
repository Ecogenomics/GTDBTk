.. _installing:

Installing GTDB-Tk
==================

GTDB-Tk is available through multiple sources, you only need to choose one.
If you are unsure which one to choose, Bioconda is generally the easiest.


Sources
-------


.. toctree::
   :maxdepth: 1

   bioconda
   pip
   docker

Alternatively, GTDB-Tk can be run online through `KBase <https://kbase.us/applist/apps/kb_gtdbtk/run_kb_gtdbtk>`_ (third party). Note that the version may not be the most recent release.


Hardware requirements
---------------------

.. list-table::
   :widths: 10 10 10 30
   :header-rows: 1

   * - Domain
     - Memory
     - Storage
     - Time
   * - Archaea
     - ~15 GiB
     - ~100 GB
     - ~45 minutes / 1,000 genomes @ 64 CPUs
   * - Bacteria
     - ~310 GiB, or the limit set with ``--gplace_max_memory`` (e.g. 64 GiB)
     - ~100 GB
     - ~45 minutes / 1,000 genomes @ 64 CPUs
   * - ANI screen (skani), all genomes
     - ~15 GiB up to 50 genomes; ~40-50 GiB above 50 genomes
     - included above
     - included above


.. note::
   Placement with gPlace is the step that needs the most memory. By default gPlace places untiled:
   it holds the whole reference tree in memory, which needs more memory than GTDB-Tk 2.8
   (~310 GiB for the bacterial tree on R232, against ~140 GiB with 2.8's divide-and-conquer approach;
   archaea need ~15 GiB). With ``--gplace_max_memory`` (e.g. ``64G``) it places the tree tile by tile
   within that limit, with identical results. With 1,000 bacterial genomes and 64 CPUs, ``50G`` placed them
   in 9 tiles with a peak below 42 GiB, and placement was no slower than untiled (224 s vs 252 s).
   See :ref:`faq_memory` for more information.

   The ANI screen runs before placement and can need more memory than archaeal placement, or than bacterial
   placement limited with ``--gplace_max_memory``: above 50 genomes, skani builds an index of all reference markers
   (~40-50 GiB on R232, measured with 16 CPUs). Plan for the larger of the ANI screen and placement.


Python libraries
----------------

GTDB-Tk requires Python >= 3.12 (tested on 3.12 and 3.13). The following libraries are installed automatically:

.. list-table::
   :widths: 10 10 80
   :header-rows: 1

   * - Library
     - Version
     - Reference
   * - `DendroPy <https://dendropy.org/>`_
     - >= 4.5.0, < 5
     - Sukumaran, J. and Mark T. Holder. 2010. DendroPy: A Python library for phylogenetic computing. Bioinformatics 26: 1569-1571.
   * - `NumPy <https://numpy.org/>`_
     - >= 1.23.0
     - Harris, C.R., Millman, K.J., van der Walt, S.J. et al. Array programming with NumPy. Nature 585, 357–362 (2020). DOI: `10.1038/s41586-020-2649-2 <https://doi.org/10.1038/s41586-020-2649-2>`_
   * - `tqdm <https://github.com/tqdm/tqdm>`_
     - >= 4.35.0
     - DOI: `10.5281/zenodo.595120 <https://doi.org/10.5281/zenodo.595120>`_
   * - `gPlace <https://github.com/cmc-aau/gPlace>`_ (``gtdb-gplace``)
     - >= 0.1.1
     - Provides the ``gplace`` command used to place genomes in the reference tree. gPlace reproduces pplacer's placements; please cite pplacer: Matsen FA, et al. 2010. `pplacer: linear time maximum-likelihood and Bayesian phylogenetic placement of sequences onto a fixed reference tree <https://www.ncbi.nlm.nih.gov/pubmed/21034504>`_. *BMC Bioinformatics*, 11:538.


Please cite these libraries if you use GTDB-Tk in your work.


.. _installing#third-party-software:

Third-party software
--------------------

GTDB-Tk makes use of the following 3rd party dependencies and assumes they are on your system path:

.. tip::
   The :ref:`commands/check_install` command will verify that all of the programs are on the path.

.. list-table::
   :widths: 10 10 80
   :header-rows: 1

   * - Software
     - Version
     - Reference
   * - `Prodigal <https://github.com/hyattpd/Prodigal>`_
     - >= 2.6.2
     - Hyatt D, et al. 2010. `Prodigal: prokaryotic gene recognition and translation initiation site identification <https://www.ncbi.nlm.nih.gov/pubmed/20211023>`_. *BMC Bioinformatics*, 11:119. doi: 10.1186/1471-2105-11-119.
   * - `HMMER <http://hmmer.org/>`_
     - >= 3.1b2
     - Eddy SR. 2011. `Accelerated profile HMM searches <https://www.ncbi.nlm.nih.gov/pubmed/22039361>`_. *PLOS Comp. Biol.*, 7:e1002195.
   * - `skani <https://github.com/bluenote-1577/skani/>`_
     - >= 0.2.1
     - Shaw J. and Yu Y.W. 2023. `Fast and robust metagenomic sequence comparison through sparse chaining with skani <https://www.nature.com/articles/s41592-023-02018-3>`_. *Nature Methods*, 20, pages1661–1665 (2023).
   * - `FastTree <http://www.microbesonline.org/fasttree/>`_
     - >= 2.1.9
     - Price MN, et al. 2010. `FastTree 2 - Approximately Maximum-Likelihood Trees for Large Alignments <https://www.ncbi.nlm.nih.gov/pmc/articles/PMC2835736/>`_. *PLoS One*, 5, e9490.



Please cite these tools if you use GTDB-Tk in your work.


.. _installing#gtdbtk-reference-data:

GTDB-Tk reference data
----------------------

GTDB-Tk requires ~100G of external data (for R232) that needs to be downloaded and unarchived:

**For full package:**

.. code-block:: bash

    wget https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz
    # or, from the Australian mirror:
    # wget https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz
    tar xvzf gtdbtk_data.tar.gz

**For split package:**
To create an archive from the GTDB-Tk release data parts:

1. Ensure all parts of the GTDB-Tk release data are in the same directory.
2. Open a terminal or command prompt.
3. Navigate to the directory containing the parts of the GTDB-Tk release data.
4. Use the following command to concatenate all parts into a single archive:

   .. code-block:: bash

       cat gtdbtk_r232_data.tar.gz.part_* > gtdbtk_r232_data.tar.gz

5. Once the command finishes executing, you will have a single archive file named 'gtdbtk_r232_data.tar.gz' in the same directory.

You can find the gtdbtk_r232_data.tar.gz.part_* files under:
https://data.ace.uq.edu.au/public/gtdb/data/releases/release232/232.0/auxillary_files/gtdbtk_package/split_package/

**Alias the GTDB-Tk reference data:**

GTDB-Tk requires an environment variable named ``GTDBTK_DATA_PATH`` to be set to the directory
containing the unarchived reference data. This is documented under:

- :ref:`pip installation <installing/pip>`
- :ref:`Bioconda installation <installing/bioconda>`
- :ref:`Docker installation <installing/docker>`




.. note:: Note that different versions of the GTDB release data may not run on all versions of GTDB-Tk, check the supported versions!


.. list-table::
   :widths: 10 10 10 20
   :header-rows: 1

   * - GTDB Release
     - Minimum version
     - Maximum version
     - MD5
   * - `R232 <https://data.gtdb.ecogenomic.org/releases/release232/232.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r232_data.tar.gz>`_
     - 2.7.0
     - Current
     - 25a59e0352b1fd150c589f56559767d4
   * - `R226 <https://data.gtdb.ecogenomic.org/releases/release226/226.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r226_data.tar.gz>`_
     - 2.4.1
     - 2.6.1
     - 24b476ea5a4ef30519d461e56cc4a27f
   * - `R220 <https://data.gtdb.ecogenomic.org/releases/release220/220.0/auxillary_files/gtdbtk_package/full_package/gtdbtk_r220_data.tar.gz>`_
     - 2.4.0
     - 2.6.1
     - 5aafa1b9c27ceda003d75adf238ed9e0
   * - `R214 <https://data.gtdb.ecogenomic.org/releases/release214/214.0/auxillary_files/gtdbtk_r214_data.tar.gz>`_
     - 2.1.0
     - 2.3.2
     - 630745840850c532546996b22da14c27
   * - `R207_v2 <https://data.gtdb.ecogenomic.org/releases/release207/207.0/auxillary_files/gtdbtk_r207_v2_data.tar.gz>`_
     - 2.1.0
     - 2.3.2
     - df468d63265e8096d8ca01244cb95f30
   * - `R207 <https://data.gtdb.ecogenomic.org/releases/release207/207.0/auxillary_files/gtdbtk_r207_data.tar.gz>`_
     - 2.0.0
     - 2.0.0
     - b04c55104b491f84e053a9011b36164a
   * - `R202 <https://data.gtdb.ecogenomic.org/releases/release202/202.0/auxillary_files/gtdbtk_r202_data.tar.gz>`_
     - 1.5.0
     - 1.7.0
     - 4986526c2b935fd4dcc2e604c0322517
   * - `R95 <https://data.gtdb.ecogenomic.org/releases/release95/95.0/auxillary_files/gtdbtk_r95_data.tar.gz>`_
     - 1.3.0
     - 1.4.2
     - 06924c63f4b555ac6fd1525b09901186
   * - `R89 <https://data.gtdb.ecogenomic.org/releases/release89/89.0/gtdbtk_r89_data.tar.gz>`_
     - 0.3.0
     - 1.2.0
     - 82966ef36086237d7230955e2bfff759
   * - `R86.2 <https://data.gtdb.ecogenomic.org/releases/release86/86.2/gtdbtk.r86_v2_data.tar.gz>`_
     - 0.2.1
     - 0.2.2
     - f71408d69fa2a289f2cdc734b7a58a02
   * - `R86 <https://data.gtdb.ecogenomic.org/releases/release86/86.0/gtdbtk_r86_data.tar.gz>`_
     - 0.1.0
     - 0.1.6
     - d019b3541746c3673181f24e666594ba
   * - `R83 <https://data.gtdb.ecogenomic.org/releases/release83/83.0/gtdbtk_r83_data.tar.gz>`_
     - 0.0.6
     - 0.0.7
     - 9cf523761da843b5787f591f6c5a80de
