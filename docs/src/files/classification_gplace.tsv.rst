.. _files/classification_gplace.tsv:

classification_gplace.tsv
=========================

The classification of query genomes based only on their placement in the reference tree.

``[prefix].ar53.classification_gplace.tsv`` and ``[prefix].bac120.classification_gplace.tsv``: two tab-separated
columns without a header, the genome identifier and the taxonomy from its placement. Before GTDB-Tk 2.9.0 these files
were named ``classification_pplacer.tsv``, and split mode also wrote backbone and class-level files.

Produced by
-----------

 * :ref:`commands/classify`
 * :ref:`commands/classify_wf`


Example
-------

.. code-block:: text

    genome_2	d__Archaea;p__Thermoplasmatota;c__Thermoplasmata;o__Methanomassiliicoccales;f__Methanomethylophilaceae;g__VadinCA11;s__
    genome_3	d__Archaea;p__Thermoplasmatota;c__Thermoplasmata;o__Methanomassiliicoccales;f__Methanomethylophilaceae;g__VadinCA11;s__
    genome_1	d__Archaea;p__Methanobacteriota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanobrevibacter;s__
