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

"""Genomes skani or GTDB-Tk cannot read: the file passed from the ANI screen to classify, the
warning in the summary rows, the check of the first character of the genome files, the reason
reported when GTDB-Tk's reader fails, and their exclusion from de novo species clustering."""

import gzip
import io
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

from gtdbtk.ani_rep import SkaniFailedGenomesFile
from gtdbtk.biolib_lite.seq_io import fasta_read_error, read_fasta
from gtdbtk.classify import Classify
from gtdbtk.de_novo_species import GenomeClustering
from gtdbtk.external.prodigal import Prodigal, UNREADABLE_GENOME_REASON, UNREADABLE_GENOME_EXIT_CODE
from gtdbtk.external.skani import SKANI_UNREADABLE_WARNING
from gtdbtk.files.classify_summary import ClassifySummaryFileBAC120, ClassifySummaryFileRow
from gtdbtk.main import OptionsParser


class TestSkaniUnreadable(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix='gtdbtk_skani_unreadable_')

    def tearDown(self):
        shutil.rmtree(self.dir)

    def test_failed_genomes_file(self):
        path = os.path.join(self.dir, 'ani_screen', 'gtdbtk.skani_failed_genomes.tsv')
        SkaniFailedGenomesFile.write(path, {'g2': '/x/g2.fna', 'g1': '/x/g1.fna'},
                                     {'g1': '/x/g1.fna', 'g2': '/x/g2.fna', 'g3': '/x/g3.fna'})
        with open(path) as fh:
            self.assertEqual(fh.read(), 'user_genome\tgenome_file\ng1\t/x/g1.fna\ng2\t/x/g2.fna\n')
        self.assertEqual(SkaniFailedGenomesFile.read(path), {'g1', 'g2'})
        SkaniFailedGenomesFile.write(path, set(), {})                       # none: header only
        self.assertEqual(SkaniFailedGenomesFile.read(path), set())

    def test_summary_warning(self):
        summary_file = ClassifySummaryFileBAC120(self.dir, 'gtdbtk')
        for gid, warnings in (('g1', None), ('g2', 'Genome has more than 10.0% of markers with multiple hits'),
                              ('g3', None)):
            row = ClassifySummaryFileRow()
            row.gid, row.classification, row.warnings = gid, 'd__Bacteria;p__;c__;o__;f__;g__;s__', warnings
            summary_file.add_row(row)
        classify = Classify.__new__(Classify)                               # no reference data needed
        classify.skani_failed_genomes = {'g1', 'g2', 'g4'}                  # g4: not in this summary file
        self.assertEqual(classify._add_skani_failed_warnings(summary_file), ['g1', 'g2'])
        self.assertEqual(summary_file.get_row('g1').warnings, SKANI_UNREADABLE_WARNING)
        self.assertEqual(summary_file.get_row('g2').warnings,
                         f'Genome has more than 10.0% of markers with multiple hits;{SKANI_UNREADABLE_WARNING}')
        self.assertIsNone(summary_file.get_row('g3').warnings)
        classify._add_skani_failed_warnings(summary_file)                   # added once
        self.assertEqual(summary_file.get_row('g1').warnings, SKANI_UNREADABLE_WARNING)

    def test_fasta_start(self):
        genomes = {}
        for name, text in (('plain', '>c1\nACGT\n'), ('comment', ';~genome: x\n>c1\nACGT\n'),
                           ('blank', '\n>c1\nACGT\n'), ('empty', '')):
            for gz in (False, True):
                path = os.path.join(self.dir, f'{name}.fna' + ('.gz' if gz else ''))
                with (gzip.open(path, 'wt') if gz else open(path, 'w')) as fh:
                    fh.write(text)
                genomes[f'{name}{"_gz" if gz else ""}'] = path
        options = OptionsParser.__new__(OptionsParser)                      # no reference data needed
        options.logger, options.warnings = logging.getLogger('timestamp'), logging.getLogger('warnings')
        with self.assertLogs('warnings', level='INFO') as listed, \
                self.assertLogs('timestamp', level='WARNING') as warned:
            options._check_fasta_start(genomes)
        self.assertEqual(sorted(line.split('\t')[0].split(':')[-1] for line in listed.output[1:]),
                         ['blank', 'blank_gz', 'comment', 'comment_gz', 'empty', 'empty_gz'])
        self.assertEqual(len(warned.output), 1)
        self.assertIn("6 genome files do not start with '>'", warned.output[0])
        # each file is checked once per run (classify_wf reads the genome list in each step)
        with self.assertNoLogs('timestamp', level='WARNING'):
            options._check_fasta_start(genomes)

    def _genome(self, name, text, gz=False, truncate=None):
        path = os.path.join(self.dir, name)
        if gz:
            data = gzip.compress(text.encode())
            with open(path, 'wb') as fh:
                fh.write(data[:truncate] if truncate else data)              # e.g. -12: no gzip trailer
        else:
            with open(path, 'w') as fh:
                fh.write(text)
        return path

    def test_fasta_read_error(self):
        fasta = '>c1 x\nACGTACGT\n\n>c2\nACGT\n' * 200
        self.assertIsNone(fasta_read_error(self._genome('plain.fna', fasta)))
        self.assertIsNone(fasta_read_error(self._genome('plain.fna.gz', fasta, gz=True)))
        self.assertIsNone(fasta_read_error(self._genome('blank.fna', '\n' + fasta)))   # read_fasta skips blank lines
        self.assertEqual(fasta_read_error(self._genome('comment.fna.gz', ';~genome: x\n' + fasta, gz=True)),
                         "line 1 is before the first '>' header")
        self.assertIn('end-of-stream', fasta_read_error(self._genome('truncated.fna.gz', fasta, gz=True,
                                                                       truncate=-12)))

    def test_read_fasta_quiet(self):
        # the Prodigal step reports the reason itself: no traceback for a file GTDB-Tk cannot read
        comment = self._genome('comment.fna', ';~genome: x\n>c1\nACGT\n')
        for quiet, printed in ((True, ''), (False, '[Error] Failed to process sequence file')):
            with mock.patch('sys.stdout', new_callable=io.StringIO) as stdout, self.assertRaises(SystemExit):
                read_fasta(comment, quiet=quiet)
            self.assertIn(printed, stdout.getvalue()) if printed else self.assertEqual(stdout.getvalue(), '')
        self.assertEqual(read_fasta(self._genome('plain.fna', '>c1\nACGT\n'), quiet=True), {'c1': 'ACGT'})

    def _prodigal(self, force):
        prodigal = Prodigal.__new__(Prodigal)                               # no prodigal binary needed
        prodigal.logger, prodigal.warnings = logging.getLogger('timestamp'), logging.getLogger('warnings')
        prodigal.marker_gene_dir, prodigal.force = self.dir, force
        prodigal.protein_file_suffix, prodigal.nt_gene_file_suffix, prodigal.gff_file_suffix = \
            '_protein.faa', '_protein.fna', '_protein.gff'
        return prodigal

    def test_prodigal_fail_reason(self):
        # BioLib Prodigal returns nothing when it fails; the reason says if GTDB-Tk could not read the file
        comment = self._genome('comment.fna', ';~genome: x\n>c1\nACGT\n')
        plain = self._genome('plain.fna', '>c1\nACGT\n')
        with mock.patch('gtdbtk.external.prodigal.BioLibProdigal') as biolib:
            biolib.return_value.run.return_value = {}
            self.assertEqual(self._prodigal(True)._run_prodigal('comment', comment, None)[-1],
                             f"{UNREADABLE_GENOME_REASON}: line 1 is before the first '>' header")
            self.assertEqual(self._prodigal(True)._run_prodigal('plain', plain, None)[-1],
                             'Prodigal failed to process the genome')
            # without --force: the reason is logged and the worker exits with its own code (no traceback)
            with self.assertLogs('timestamp', level='ERROR') as logs, self.assertRaises(SystemExit) as stop:
                self._prodigal(False)._run_prodigal('comment', comment, None)
            self.assertEqual(stop.exception.code, UNREADABLE_GENOME_EXIT_CODE)
            self.assertRegex(logs.output[0], "GTDB-Tk could not read the genome file .*comment.fna: line 1 is before")

    def test_de_novo_exclusion(self):
        clustering = GenomeClustering.__new__(GenomeClustering)             # no QC file needed
        clustering.logger = logging.getLogger('timestamp')
        with self.assertLogs('timestamp', level='WARNING') as logs:
            self.assertEqual(clustering.exclude_skani_failed(['g1', 'g2', 'g3'], {'g2', 'g9'}), {'g1', 'g3'})
        self.assertIn('1 genome(s) skani could not read are left out of de novo species clustering (e.g. g2)',
                      logs.output[0])
        with self.assertNoLogs('timestamp', level='WARNING'):
            self.assertEqual(clustering.exclude_skani_failed(['g1'], set()), {'g1'})


if __name__ == '__main__':
    unittest.main()
