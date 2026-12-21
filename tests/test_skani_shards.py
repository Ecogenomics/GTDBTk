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

"""skani search over the shards of the reference package (skani/database/shards_skani/shard_000, ...)
skani is mocked: no binary or reference data needed."""

import os
import shutil
import tempfile
import unittest
from unittest import mock

from gtdbtk.config.common import CONFIG
from gtdbtk.exceptions import GTDBTkExit
from gtdbtk.external.skani import SkANI

HEADER = 'Ref_file\tQuery_file\tANI\tAlign_fraction_ref\tAlign_fraction_query\tRef_name\tQuery_name'
# hits of each shard: (reference, query, ANI, AF ref, AF query)
HITS = {
    'shard_000': [('GCA_000000001.1', 'q1', 99.1, 95.0, 96.0), ('GCA_000000004.1', 'contigs', 98.0, 90.0, 91.0)],
    'shard_001': [('GCF_000000002.1', 'q1', 91.2, 60.0, 61.0), ('GCF_000000003.1', 'q2', 97.5, 88.0, 90.0)],
    'shard_002': [],
}
SHARDS = sorted(HITS)


class FakeProc(object):
    """skani sketch writes one .sketch file per genome (holding the genome path), named after
    the genome file name; skani search reports the genome path stored in each query sketch."""

    def __init__(self, args, returncode=0):
        self.returncode = returncode
        self.args = args
        if args[1] == 'sketch':
            out_dir = args[args.index('-o') + 1]
            os.makedirs(out_dir)
            with open(args[args.index('-l') + 1]) as fh:
                for genome in fh.read().split():
                    if 'unreadable' in os.path.basename(genome):
                        continue                                    # skani skips the files it cannot read
                    with open(os.path.join(out_dir, os.path.basename(genome) + '.sketch'), 'w') as fh_sketch:
                        fh_sketch.write(genome)
            return
        shard = os.path.basename(args[args.index('-d') + 1].rstrip(os.sep))
        with open(args[args.index('--ql') + 1]) as fh:
            queries = [open(sketch).read() for sketch in fh.read().split()]
        lines = ['[00:00:00.001] INFO - loading', HEADER]
        for query in queries:
            # the query genome was linked as <n>_<file name>
            name = os.path.basename(query).split('_', 1)[1].split('.')[0]
            lines += [f'/refs/{ref}_genomic.fna.gz\t{query}\t{ani}\t{afr}\t{afq}\tx\ty'
                      for ref, q, ani, afr, afq in HITS[shard] if q == name]
        self.stdout = iter(line + '\n' for line in lines)

    def communicate(self):
        return '', None

    def wait(self):
        return self.returncode


class TestSkaniShards(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix='gtdbtk_skani_shards_')
        self.skani_dir = os.path.join(self.dir, 'skani')
        self.shards_dir = os.path.join(self.skani_dir, 'database', 'shards_skani')
        for shard in SHARDS:
            os.makedirs(os.path.join(self.shards_dir, shard))
        self.write_metadata(len(SHARDS))
        self.reverse_ql = {'/user/q1.fna': 'q1', '/user/q2.fna': 'q2'}

    def tearDown(self):
        shutil.rmtree(self.dir)

    def write_metadata(self, num_shards):
        with open(os.path.join(self.shards_dir, 'metadata.tsv'), 'w') as fh:
            fh.write(f'skani_version:0.4.0\nnum_shards:{num_shards}\n')

    def run_search(self, version='0.4.0', fail=None, batch_size=5000):
        ql = os.path.join(self.dir, 'ql.txt')
        with open(ql, 'w') as fh:
            fh.write(''.join(f'{path}\n' for path in self.reverse_ql))
        config_class = 'gtdbtk.config.common.CONFIG.__class__'
        with mock.patch(f'{config_class}.SKANI_DIR', new_callable=mock.PropertyMock, return_value=self.skani_dir), \
                mock.patch.object(SkANI, '_get_version', return_value=version), \
                mock.patch.object(type(CONFIG), 'SKANI_QUERY_BATCH', batch_size), \
                mock.patch('gtdbtk.external.skani.subprocess.Popen',
                           side_effect=lambda args, **kw: FakeProc(args, int(args[1] == fail))) as popen:
            self.skani = SkANI(2, force_single=False)
            result = self.skani.run_all_vs_all(ql, self.reverse_ql, self.dir)
        return result, popen

    def test_every_shard_searched_and_hits_pooled(self):
        result, popen = self.run_search()
        shards = [call.args[0][call.args[0].index('-d') + 1] for call in popen.call_args_list
                  if call.args[0][1] == 'search']
        self.assertEqual([os.path.basename(s) for s in shards], ['shard_000', 'shard_001', 'shard_002'])
        self.assertEqual(result, {('q1', 'GCA_000000001.1', 99.1, 95.0, 96.0),
                                  ('q1', 'GCF_000000002.1', 91.2, 60.0, 61.0),
                                  ('q2', 'GCF_000000003.1', 97.5, 88.0, 90.0)})

    def test_queries_sketched_once(self):
        _, popen = self.run_search()
        self.assertEqual([call.args[0][1] for call in popen.call_args_list], ['sketch', 'search', 'search', 'search'])

    def test_batches(self):
        expected, _ = self.run_search()
        result, popen = self.run_search(batch_size=1)
        self.assertEqual(result, expected)
        self.assertEqual([call.args[0][1] for call in popen.call_args_list], ['sketch', 'search', 'search', 'search'] * 2)
        # the sketches of each batch are deleted once it has been searched
        self.assertEqual([name for name in os.listdir(self.dir) if name.startswith('skani_batch_')], [])

    def test_unreadable_genome(self):
        # a genome skani cannot read has no sketch: it is reported, the others are searched as usual
        expected, _ = self.run_search()
        self.reverse_ql['/user/unreadable.fna'] = 'q3'
        with self.assertLogs('timestamp', level='WARNING') as logs:
            result, _ = self.run_search()
        self.assertEqual(result, expected)
        self.assertEqual(self.skani.unreadable_genomes, {'q3': '/user/unreadable.fna'})
        self.assertIn('skani could not read 1 genome (e.g. q3)', logs.output[0])

    def test_queries_sharing_a_file_name(self):
        self.reverse_ql = {'/sample_a/contigs.fna': 'sample_a', '/sample_b/contigs.fna': 'sample_b'}
        result, _ = self.run_search()
        self.assertEqual(result, {('sample_a', 'GCA_000000004.1', 98.0, 90.0, 91.0),
                                  ('sample_b', 'GCA_000000004.1', 98.0, 90.0, 91.0)})

    def test_other_folders_are_not_shards(self):
        os.makedirs(os.path.join(self.shards_dir, 'shard_000.tmp'))
        os.makedirs(os.path.join(self.shards_dir, 'backup'))
        _, popen = self.run_search()
        self.assertEqual(popen.call_count, 4)

    def test_missing_shard(self):
        self.write_metadata(4)
        with self.assertRaisesRegex(GTDBTkExit, '3 skani shards but its metadata.tsv lists 4'):
            self.run_search()

    def test_no_shards(self):
        for shard in SHARDS:
            shutil.rmtree(os.path.join(self.shards_dir, shard))
        with self.assertRaisesRegex(GTDBTkExit, 'No skani shards'):
            self.run_search()

    def test_old_skani(self):
        with self.assertRaisesRegex(GTDBTkExit, 'skani >= 0.4.0 is required'):
            self.run_search(version='0.3.1')

    def test_failed_sketch(self):
        with self.assertRaisesRegex(GTDBTkExit, 'non-zero exit code on the query genomes'):
            self.run_search(fail='sketch')

    def test_failed_shard(self):
        with self.assertRaisesRegex(GTDBTkExit, 'non-zero exit code on .*shard_000'):
            self.run_search(fail='search')


if __name__ == '__main__':
    unittest.main()
