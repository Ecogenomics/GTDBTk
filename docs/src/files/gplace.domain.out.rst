.. _files/gplace.domain.out:

gplace.<domain>.out
===================

The log written by gPlace while placing the genomes (its warnings are also copied to the GTDB-Tk log).

Produced by
-----------
 * :ref:`commands/classify`
 * :ref:`commands/classify_wf`


Example
-------

.. code-block:: text

    [2026-12-01 02:03:33] INFO: gPlace v0.1.1
    [2026-12-01 02:03:33] INFO: gplace place -m wag -j 10 -c /release232/pplacer/gtdb_r232_ar53.refpkg -o classify_output/classify/intermediate_results/gplace/gplace.ar53.json align_output/align/gtdbtk.ar53.user_msa.fasta.gz
    [2026-12-01 02:03:33] INFO: --model: no effect, the reference package's phylo_model sets the model (as in pplacer).
    [2026-12-01 02:03:33] INFO: Read 3 sequences from align_output/align/gtdbtk.ar53.user_msa.fasta.gz
    [2026-12-01 02:03:33] INFO: Model: WAG + CAT (20 rates), model frequencies (protein)
    [2026-12-01 02:03:33] INFO: Placing 3 queries on /release232/pplacer/gtdb_r232_ar53.refpkg (20,242 nodes, 4,349 sites, 10 CPUs; estimated peak memory 14.8 GiB).
    [2026-12-01 02:03:40] INFO: Cached likelihood vectors for 10,120 internal nodes (14.1 GB).
    [2026-12-01 02:03:55] INFO: Scored 3 queries against 20,241 edges.
    [2026-12-01 02:03:55] INFO: Placed 3/3 queries.
    [2026-12-01 02:03:59] INFO: Wrote 3 placements (3 records) to classify_output/classify/intermediate_results/gplace/gplace.ar53.json (26.5 s).
