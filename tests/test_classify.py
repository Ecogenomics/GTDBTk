###############################################################################
#                                                                             #
#    This program is free software: you can redistribute it and/or modify     #
#    it under the terms of the GNU General Public License as published by     #
#    the Free Software Foundation, either version 3 of the License, or        #
#    (at your option) any later version.                                      #
#                                                                             #
#    This program is distributed in the hope that it will be useful,          #
#    but WITHOUT ANY WARRANTY; without even the implied warranty of           #
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the            #
#    GNU General Public License for more details.                             #
#                                                                             #
#    You should have received a copy of the GNU General Public License        #
#    along with this program. If not, see <http://www.gnu.org/licenses/>.     #
#                                                                             #
###############################################################################

import json
import os
import shutil
import tempfile
import unittest

import dendropy

from gtdbtk.config.common import CONFIG
from gtdbtk.biolib_lite.common import canonical_gid
from gtdbtk.biolib_lite.seq_io import read_fasta
from gtdbtk.biolib_lite.taxonomy import Taxonomy
from gtdbtk.classify import Classify
from gtdbtk.config.output import *
from gtdbtk.files.gplace_classification import GPlaceClassifyFileAR53
from tests.common import TESTS_DATA_DIR


class TestClassify(unittest.TestCase):

    def setUp(self):
        self.classify = Classify()
        self.out_dir = tempfile.mkdtemp(prefix='gtdbtk_tmp_')
        self.prefix = 'gtdbtk'
        self.pplacer_dir_reference = os.path.join(TESTS_DATA_DIR, 'pplacer_dir_reference')
        self.aln_dir_ref = os.path.join(TESTS_DATA_DIR, 'align_dir_reference', 'align')
        self.user_msa_file = os.path.join(self.aln_dir_ref, 'gtdbtk.ar53.user_msa.fasta')
        self.taxonomy_file = CONFIG.TAXONOMY_FILE
        self.gtdb_taxonomy = Taxonomy().read(self.taxonomy_file)

    def tearDown(self):
        shutil.rmtree(self.out_dir)

    def test_get_gplace_taxonomy(self):
        if not os.path.exists(self.out_dir):
            os.makedirs(self.out_dir)
        tree = dendropy.Tree.get_from_path(os.path.join(os.getcwd(), self.pplacer_dir_reference,
                                                        'gtdbtk.ar53.classify.tree'),
                                           schema='newick',
                                           rooting='force-rooted',
                                           preserve_underscores=True)
        gplace_classify_file = GPlaceClassifyFileAR53(self.out_dir, self.prefix)
        self.classify._get_gplace_taxonomy(gplace_classify_file, 'ar53', self.user_msa_file, tree)
        results = {}

        with open(os.path.join(self.out_dir, PATH_AR53_GPLACE_CLASS.format(prefix=self.prefix)), 'r') as f:
            for line in f:
                infos = line.strip().split('\t')
                results[infos[0]] = infos[1]
        self.assertTrue(len(results) == 3)
        self.assertTrue('genome_1' in results)
        self.assertTrue('genome_2' in results)
        self.assertTrue('genome_3' in results)
        self.assertEqual(results.get(
            'genome_1'), 'd__Archaea;p__Euryarchaeota;c__Methanobacteria;o__Methanobacteriales;f__Methanobacteriaceae;g__Methanobrevibacter;s__')

    def test_place_genomes(self):
        # Queries copied from the reference package's own alignment, so they match the installed
        # release (no fixture to regenerate): each copy must be placed next to its reference.
        refpkg = os.path.join(CONFIG.GPLACE_DIR, CONFIG.GPLACE_AR53_REF_PKG)
        with open(os.path.join(refpkg, 'CONTENTS.json')) as fh:
            ref_aln = os.path.join(refpkg, json.load(fh)['files']['aln_fasta'])
        ref_seqs = read_fasta(ref_aln)
        ref_ids = sorted(ref_seqs)
        sources, seen = [], set()
        for gid in (ref_ids[0], ref_ids[len(ref_ids) // 2], ref_ids[-1]):
            if ref_seqs[gid] not in seen:                       # identical queries are placed once
                sources.append(gid)
                seen.add(ref_seqs[gid])

        user_msa_file = os.path.join(self.out_dir, 'user_msa.fasta')
        with open(user_msa_file, 'w') as fh:
            for i, gid in enumerate(sources):
                fh.write(f'>user_{i}\n{ref_seqs[gid]}\n')

        tree_file = self.classify.place_genomes(user_msa_file, 'ar53', self.out_dir, self.prefix)
        tree = dendropy.Tree.get_from_path(tree_file, schema='newick', rooting='force-rooted',
                                           preserve_underscores=True)
        for i, gid in enumerate(sources):
            query = tree.find_node_with_taxon_label(f'user_{i}')
            self.assertIsNotNone(query, f'user_{i} not in {tree_file}')
            sisters = {leaf.taxon.label for leaf in query.parent_node.leaf_iter()}
            self.assertIn(gid, sisters, f'user_{i} (a copy of {gid}) was not placed next to it')

    def test_formatnote(self):
        ids = ['GCF_000000001.1', 'GCA_000000002.1', 'GCA_000000003.1']
        canonical_taxonomy = {canonical_gid(gid): ['d__B', 'p__P', 'c__C', 'o__O', 'f__F', 'g__G', f's__G sp{i}']
                              for i, gid in enumerate(ids)}
        species_radius = {ids[1]: 95.0, ids[2]: 96.5}
        sorted_dict = ((ids[0], {'ani': 98.5, 'af': 1.0}), (ids[1], {'ani': 92.6, 'af': 1.0}),
                       (ids[2], {'ani': 90.31, 'af': 0.8754}))
        # the label (assigned reference) is left out; ANI rounded to 2 decimals, AF to 3
        note_list = Classify.formatnote(sorted_dict, canonical_taxonomy, species_radius, [ids[0]])
        self.assertEqual(note_list, [f'{ids[1]}, s__G sp1, 95.0, 92.6, 1.0',
                                     f'{ids[2]}, s__G sp2, 96.5, 90.31, 0.875'])
        # top_n keeps the closest references only
        self.assertEqual(Classify.formatnote(sorted_dict, canonical_taxonomy, species_radius, [], top_n=2),
                         [f'{ids[0]}, s__G sp0, None, 98.5, 1.0', f'{ids[1]}, s__G sp1, 95.0, 92.6, 1.0'])

    def test_calculate_red_distances(self):
        tree = os.path.join(self.pplacer_dir_reference,
                            'gtdbtk.ar53.classify.tree')
        result_tree = self.classify._calculate_red_distances(
            tree, self.out_dir)
        egs2 = [eg.length for eg in result_tree.postorder_edge_iter()
                if eg.length is not None]

        self.assertTrue(sum(egs2) / len(egs2) < 0.1)


if __name__ == '__main__':
    unittest.main()
