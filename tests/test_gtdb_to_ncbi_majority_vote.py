"""Tests for gtdbtk/scripts/gtdb_to_ncbi_majority_vote.py.

The import below fails if the script refers to constants that no longer
exist in gtdbtk.config.output (e.g. after the split-tree removal in 2.9.0).
"""

import gzip
import os
import shutil
import sys
import tempfile
import unittest
from collections import Counter
from importlib import metadata
from unittest import mock

from gtdbtk.config.output import (PATH_AR53_SUMMARY_OUT,
                                  PATH_AR53_TREE_FILE,
                                  PATH_BAC120_SUMMARY_OUT,
                                  PATH_BAC120_TREE_FILE)
from gtdbtk.scripts import gtdb_to_ncbi_majority_vote as mv_mod
from gtdbtk.scripts.gtdb_to_ncbi_majority_vote import GtdbNcbiTranslate

META_HEADER = ['accession', 'gtdb_genome_representative',
               'gtdb_taxonomy', 'ncbi_taxonomy']

GTDB_BAC = 'd__Bacteria;p__P1;c__C1;o__O1;f__F1'
NCBI_BAC = 'd__Bacteria;p__NP1;c__NC1;o__NO1;f__NF1'

# accession, representative, GTDB taxonomy, NCBI taxonomy
BAC_METADATA = [
    # species cluster A: rep + one member, NCBI agrees at species level
    ('RS_GCF_000000001.1', 'RS_GCF_000000001.1',
     f'{GTDB_BAC};g__GenA;s__GenA alpha', f'{NCBI_BAC};g__NGen;s__NGen alpha'),
    ('GB_GCA_000000002.1', 'RS_GCF_000000001.1',
     f'{GTDB_BAC};g__GenA;s__GenA alpha', f'{NCBI_BAC};g__NGen;s__NGen alpha'),
    # species cluster B: same NCBI genus as A
    ('RS_GCF_000000003.1', 'RS_GCF_000000003.1',
     f'{GTDB_BAC};g__GenA;s__GenA beta', f'{NCBI_BAC};g__NGen;s__NGen beta'),
    # species cluster C: different NCBI family
    ('RS_GCF_000000004.1', 'RS_GCF_000000004.1',
     'd__Bacteria;p__P1;c__C1;o__O1;f__F2;g__GenC;s__GenC gamma',
     'd__Bacteria;p__NP1;c__NC1;o__NO1;f__NF2;g__NGenC;s__NGenC gamma'),
    # species cluster D: no NCBI taxonomy
    ('GB_GCA_000000005.1', 'GB_GCA_000000005.1',
     'd__Bacteria;p__P1;c__C1;o__O1;f__F2;g__GenD;s__GenD delta', 'none'),
]

AR_METADATA = [
    ('RS_GCF_000000011.1', 'RS_GCF_000000011.1',
     'd__Archaea;p__PA;c__CA;o__OA;f__FA;g__GenX;s__GenX xi',
     'd__Archaea;p__NPA;c__NCA;o__NOA;f__NFA;g__NGenX;s__NGenX xi'),
]

# user_bac_placed sits next to clusters A and B
BAC_TREE = ('((user_bac_placed:0.1,(RS_GCF_000000001.1:0.1,RS_GCF_000000003.1:0.1):0.1):0.1,'
            '(RS_GCF_000000004.1:0.1,GB_GCA_000000005.1:0.1):0.1);\n')

BAC_SUMMARY = [
    # placed in the tree, classified to genus
    ('user_bac_placed', f'{GTDB_BAC};g__GenA;s__'),
    # classified by the ANI screen, not in the tree
    ('user_bac_ani', f'{GTDB_BAC};g__GenA;s__GenA alpha'),
    # filtered out (too few markers)
    ('user_bac_unclassified', 'Unclassified Bacteria'),
    # failed genome (no domain)
    ('user_failed', 'Unclassified'),
]

AR_SUMMARY = [
    ('user_ar_ani', 'd__Archaea;p__PA;c__CA;o__OA;f__FA;g__GenX;s__GenX xi'),
]


def _write_metadata(path, rows):
    with gzip.open(path, 'wt') as fh:
        fh.write('\t'.join(META_HEADER) + '\n')
        for row in rows:
            fh.write('\t'.join(row) + '\n')


def _write_summary(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as fh:
        fh.write('user_genome\tclassification\tnote\n')
        for gid, classification in rows:
            fh.write(f'{gid}\t{classification}\tN/A\n')


def _read_output(path):
    with open(path) as fh:
        header = fh.readline().rstrip('\n').split('\t')
        rows = {}
        for line in fh:
            tokens = line.rstrip('\n').split('\t')
            rows[tokens[0]] = tokens
    return header, rows


class TestResolveMajorityVote(unittest.TestCase):
    """The cases documented in resolve_majority_vote."""

    def setUp(self):
        self.p = GtdbNcbiTranslate()

    def _mv(self, counts):
        counter = Counter(counts)
        return self.p.resolve_majority_vote(counter, sum(counter.values()))

    def test_no_votes(self):
        self.assertIsNone(self.p.resolve_majority_vote(Counter(), 0))

    def test_case1_over_half(self):
        self.assertEqual(self._mv({'g__Bacillus': 51, 'g__Metabacillus': 49}), 'g__Bacillus')
        self.assertIsNone(self._mv({'g__': 51, 'g__Metabacillus': 49}))

    def test_case2_no_taxon_at_half(self):
        self.assertIsNone(self._mv({'g__Bacillus': 49, 'g__Metabacillus': 48, 'g__Other': 3}))

    def test_case3_single_taxon_at_half(self):
        self.assertEqual(self._mv({'g__Bacillus': 50, 'g__Metabacillus': 49, 'g__Other': 1}),
                         'g__Bacillus')
        self.assertIsNone(self._mv({'g__': 50, 'g__Metabacillus': 49, 'g__Other': 1}))

    def test_case4_two_taxa_at_half(self):
        self.assertIsNone(self._mv({'g__Bacillus': 50, 'g__Metabacillus': 50}))
        # a named taxon wins against an empty one, whichever comes first
        self.assertEqual(self._mv({'g__Bacillus': 50, 'g__': 50}), 'g__Bacillus')
        self.assertEqual(self._mv({'g__': 50, 'g__Bacillus': 50}), 'g__Bacillus')


class TestGtdbToNcbiMajorityVote(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix='gtdbtk_mv_')
        self.out_dir = os.path.join(self.tmp, 'gtdbtk_out')
        self.bac_meta = os.path.join(self.tmp, 'bac120_metadata.tsv.gz')
        self.ar_meta = os.path.join(self.tmp, 'ar53_metadata.tsv.gz')
        _write_metadata(self.bac_meta, BAC_METADATA)
        _write_metadata(self.ar_meta, AR_METADATA)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _write_gtdbtk_output(self, prefix='gtdbtk', bac_tree=True):
        _write_summary(os.path.join(self.out_dir, PATH_BAC120_SUMMARY_OUT.format(prefix=prefix)),
                       BAC_SUMMARY)
        _write_summary(os.path.join(self.out_dir, PATH_AR53_SUMMARY_OUT.format(prefix=prefix)),
                       AR_SUMMARY)
        if bac_tree:
            with open(os.path.join(self.out_dir, PATH_BAC120_TREE_FILE.format(prefix=prefix)), 'w') as fh:
                fh.write(BAC_TREE)
        # no archaeal tree: all archaea were classified by the ANI screen
        self.assertFalse(os.path.exists(
            os.path.join(self.out_dir, PATH_AR53_TREE_FILE.format(prefix=prefix))))

    def _run(self, prefix='gtdbtk', ar_meta=True, bac_meta=True):
        out_file = os.path.join(self.tmp, 'out', 'ncbi.tsv')
        GtdbNcbiTranslate().run(self.out_dir,
                                self.ar_meta if ar_meta else None,
                                self.bac_meta if bac_meta else None,
                                prefix,
                                out_file)
        return _read_output(out_file)

    def test_placed_ani_and_unclassified_genomes(self):
        self._write_gtdbtk_output()
        header, rows = self._run()

        self.assertEqual(header, ['Genome ID', 'GTDB classification',
                                  'Majority vote NCBI classification'])
        self.assertEqual(set(rows), {'user_bac_placed', 'user_bac_ani', 'user_bac_unclassified',
                                     'user_failed', 'user_ar_ani'})

        # placed genome: vote over the closest NCBI-classified clusters (A and B),
        # limited to genus because GTDB-Tk stopped at genus
        self.assertEqual(rows['user_bac_placed'][2],
                         f'{NCBI_BAC};g__NGen;s__')
        # ANI-screen genome: NCBI majority vote of its GTDB species cluster
        self.assertEqual(rows['user_bac_ani'][2],
                         f'{NCBI_BAC};g__NGen;s__NGen alpha')
        self.assertEqual(rows['user_ar_ani'][2],
                         'd__Archaea;p__NPA;c__NCA;o__NOA;f__NFA;g__NGenX;s__NGenX xi')
        # unclassified genomes are passed through
        self.assertEqual(rows['user_bac_unclassified'][1:], ['Unclassified Bacteria'] * 2)
        self.assertEqual(rows['user_failed'][1:], ['Unclassified'] * 2)

    def test_custom_prefix_bacteria_only(self):
        self._write_gtdbtk_output(prefix='pfx')
        _, rows = self._run(prefix='pfx', ar_meta=False)

        self.assertEqual(set(rows), {g for g, _ in BAC_SUMMARY})
        self.assertEqual(rows['user_bac_placed'][2], f'{NCBI_BAC};g__NGen;s__')

    def test_no_bacterial_tree(self):
        # every bacterial genome was ANI-classified or filtered: no tree is written
        _write_summary(os.path.join(self.out_dir, PATH_BAC120_SUMMARY_OUT.format(prefix='gtdbtk')),
                       BAC_SUMMARY[1:])
        _, rows = self._run(ar_meta=False)

        self.assertEqual(set(rows), {'user_bac_ani', 'user_bac_unclassified', 'user_failed'})
        self.assertEqual(rows['user_bac_ani'][2], f'{NCBI_BAC};g__NGen;s__NGen alpha')


class TestGtdbToNcbiMajorityVoteCli(unittest.TestCase):

    def test_help_exits_cleanly(self):
        with mock.patch.object(sys, 'argv', ['gtdb_to_ncbi_majority_vote', '--help']), \
                mock.patch('builtins.print'):
            with self.assertRaises(SystemExit) as cm:
                mv_mod.main()
        self.assertEqual(cm.exception.code, 0)

    def test_console_script_entry_point_loads(self):
        try:
            dist = metadata.distribution('gtdbtk')
        except metadata.PackageNotFoundError:
            self.skipTest('gtdbtk is not installed')

        eps = [ep for ep in dist.entry_points
               if ep.group == 'console_scripts' and ep.name == 'gtdb_to_ncbi_majority_vote']
        self.assertEqual(len(eps), 1)
        self.assertIs(eps[0].load(), mv_mod.main)


if __name__ == '__main__':
    unittest.main()
