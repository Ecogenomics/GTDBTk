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

import logging
import multiprocessing as mp
import os
import shutil
import subprocess
import sys

from gtdbtk.biolib_lite.prodigal_biolib import Prodigal as BioLibProdigal
from gtdbtk.biolib_lite.seq_io import fasta_read_error
from gtdbtk.config.output import CHECKSUM_SUFFIX
from gtdbtk.exceptions import ProdigalException, GTDBTkExit
from gtdbtk.files.prodigal.tln_table import TlnTableFile
from gtdbtk.tools import sha256, file_has_checksum, tqdm_log


# fail reason (failed_genomes.tsv, summary warnings) of a genome file GTDB-Tk could not read
UNREADABLE_GENOME_REASON = 'GTDB-Tk could not read the genome file'
# exit code of a Prodigal worker process that stopped on a genome file GTDB-Tk could not read
UNREADABLE_GENOME_EXIT_CODE = 3

class Prodigal(object):
    """Perform ab initio gene prediction using Prodigal."""

    def __init__(self,
                 threads,
                 failed_genomes_file,
                 marker_gene_dir,
                 protein_file_suffix,
                 nt_gene_file_suffix,
                 gff_file_suffix,
                 force):
        """Initialize."""

        self.logger = logging.getLogger('timestamp')
        self.warnings = logging.getLogger('warnings')
        self.failed_genomes_file = failed_genomes_file

        self.threads = threads

        self.marker_gene_dir = marker_gene_dir
        self.protein_file_suffix = protein_file_suffix
        self.nt_gene_file_suffix = nt_gene_file_suffix
        self.gff_file_suffix = gff_file_suffix
        self.force = force
        self.version = self._get_version()

    def _get_version(self):
        try:
            env = os.environ.copy()
            proc = subprocess.Popen(['prodigal', '-v'], stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, env=env, encoding='utf-8')

            output, error = proc.communicate()

            return error.split('\n')[1].split()[1].replace(':', '')
        except:
            return "(version unavailable)"

    def _run_prodigal(self, genome_id, fasta_path, usr_tln_table):
        """Run Prodigal.

        Parameters
        ----------
        fasta_path : str
            Path to FASTA file to process.
        usr_tln_table : int
            User-specified translation table, None if automatic.
        :return
            False if an error occurred.
        """

        # Create objects to write the output data to.
        output_dir = os.path.join(self.marker_gene_dir, genome_id)
        tln_table_file = TlnTableFile(output_dir, genome_id)

        # Set the paths for output files.
        aa_gene_file = os.path.join(output_dir, genome_id + self.protein_file_suffix)
        nt_gene_file = os.path.join(output_dir, genome_id + self.nt_gene_file_suffix)
        gff_file = os.path.join(output_dir, genome_id + self.gff_file_suffix)
        out_files = (nt_gene_file, gff_file, tln_table_file.path, aa_gene_file)

        # Check if this genome has already been processed (skip).
        if all([file_has_checksum(x) for x in out_files]):
            tln_table_file.read()
            self.warnings.info(f'Skipped Prodigal processing for: {genome_id}')
            return aa_gene_file, nt_gene_file, gff_file, tln_table_file.path, tln_table_file.best_tln_table, True , False, None

        # Run Prodigal
        prodigal = BioLibProdigal(1, False)
        summary_stats = prodigal.run([fasta_path], output_dir,
                                     called_genes=False,
                                     translation_table=usr_tln_table)

        # An error occurred in BioLib Prodigal (e.g. a FASTA header without sequence), or
        # GTDB-Tk could not read the genome file (e.g. ';' comment lines, a truncated gzip)
        if not summary_stats:
            read_error = fasta_read_error(fasta_path)
            fail_reason = 'Prodigal failed to process the genome'
            if read_error:
                fail_reason = f'{UNREADABLE_GENOME_REASON}: {read_error}'
            if self.force:
                return None, None, None, None, None, False, True, fail_reason
            elif read_error:
                # this runs in a worker process: the reason is logged here, and the exit code tells
                # run() to stop with a short message (an exception would print a traceback per worker)
                self.logger.error(f"GTDB-Tk could not read the genome file {fasta_path}: {read_error}.")
                sys.exit(UNREADABLE_GENOME_EXIT_CODE)
            else:
                raise Exception("An error was encountered while running Prodigal.")

        summary_stats = summary_stats[list(summary_stats.keys())[0]]

        if summary_stats.is_empty:
            shutil.rmtree(output_dir)
            if self.force:
                # same tuple as below (returning summary_stats unpacked its fields in another order)
                return None, None, None, None, None, False, True, 'Empty file'
            else:
                raise Exception("An error was encountered while running Prodigal.")

        else:
            # rename output files to adhere to GTDB conventions and desired genome
            # ID
            shutil.move(summary_stats.aa_gene_file, aa_gene_file)
            shutil.move(summary_stats.nt_gene_file, nt_gene_file)
            shutil.move(summary_stats.gff_file, gff_file)

            # save translation table information
            tln_table_file.best_tln_table = summary_stats.best_translation_table
            tln_table_file.coding_density_4 = round(summary_stats.coding_density_4 * 100, 2)
            tln_table_file.coding_density_11 = round(summary_stats.coding_density_11 * 100, 2)
            tln_table_file.write()

            # Create a hash of each file
            for out_file in out_files:
                if out_file is not None:
                    with open(out_file + CHECKSUM_SUFFIX, 'w') as fh:
                        fh.write(sha256(out_file))


        return aa_gene_file, nt_gene_file, gff_file, tln_table_file.path, summary_stats.best_translation_table, False , summary_stats.is_empty, None

    def _worker(self, out_dict, worker_queue, writer_queue, n_skipped):
        """This worker function is invoked in a process."""

        while True:
            data = worker_queue.get(block=True, timeout=None)
            if data is None:
                break

            genome_id, file_path, usr_tln_table = data

            rtn_files = self._run_prodigal(genome_id, file_path, usr_tln_table)

            # Only proceed if an error didn't occur in BioLib Prodigal
            if rtn_files:
                aa_gene_file, nt_gene_file, gff_file, translation_table_file, best_translation_table, was_skipped ,is_empty, fail_reason = rtn_files
                if was_skipped:
                    with n_skipped.get_lock():
                        n_skipped.value += 1
                prodigal_infos = {"aa_gene_path": aa_gene_file,
                                  "nt_gene_path": nt_gene_file,
                                  "gff_path": gff_file,
                                  "translation_table_path": translation_table_file,
                                  "best_translation_table": best_translation_table,
                                  "is_empty": is_empty,
                                  "fail_reason": fail_reason}

                out_dict[genome_id] = prodigal_infos
            writer_queue.put(genome_id)

    def _writer(self, num_items, writer_queue):
        """Store or write results of worker threads in a single thread."""
        with tqdm_log(total=num_items,  unit='genome') as p_bar:
            for _ in iter(writer_queue.get, None):
                p_bar.update()

    def run(self, genomic_files, tln_tables):
        """Run Prodigal across a set of genomes.

        Parameters
        ----------
        genomic_files : dict
            Dictionary indicating the genomic and gene file for each genome.
        tln_tables : Dict[str, int]
            Mapping of genome id to user-specified translation table.
        """

        # populate worker queue with data to process
        worker_queue = mp.Queue()
        writer_queue = mp.Queue()

        for genome_id, file_path in genomic_files.items():
            worker_queue.put((genome_id, file_path, tln_tables.get(genome_id)))

        for _ in range(self.threads):
            worker_queue.put(None)

        worker_proc = []
        writer_proc = None
        unreadable_genome = False
        try:
            manager = mp.Manager()
            out_dict = manager.dict()
            n_skipped = mp.Value('i', 0)

            worker_proc = [mp.Process(target=self._worker, args=(out_dict,
                                                                 worker_queue,
                                                                 writer_queue,
                                                                 n_skipped))
                           for _ in range(self.threads)]
            writer_proc = mp.Process(target=self._writer, args=(len(genomic_files),
                                                                writer_queue))

            writer_proc.start()
            for p in worker_proc:
                p.start()

            for p in worker_proc:
                p.join()

                # Gracefully terminate the program.
                if p.exitcode == UNREADABLE_GENOME_EXIT_CODE:
                    unreadable_genome = True
                if p.exitcode != 0:
                    raise ProdigalException('Prodigal returned a non-zero exit code.')

            writer_queue.put(None)
            writer_proc.join()
        except Exception as e:
            for p in worker_proc:
                p.terminate()
            if writer_proc:
                writer_proc.terminate()
            if unreadable_genome:
                # the worker logged the file and the reason
                raise GTDBTkExit('GTDB-Tk could not read one or more genome files (see above): genome files '
                                 'must be standard FASTA files. Use --force to skip these genomes.')
            raise ProdigalException(f'An exception was caught while running Prodigal: {e}')

        # Report if any genomes were skipped due to having already been processed.
        if n_skipped.value > 0:
            genome_s = 'genome' if n_skipped.value == 1 else 'genomes'
            self.logger.warning(f'Prodigal skipped {n_skipped.value} {genome_s} '
                                f'due to pre-existing data, see warnings.log')


        # Report on any genomes which failed to have any genes called
        result_dict = dict()
        lq_gids = list()
        empty_gids = list()
        fail_reasons = dict()
        fails = open(self.failed_genomes_file,'w')
        for gid, gid_dict in out_dict.items():
            if gid_dict['is_empty']:
                empty_gids.append(gid)
                fail_reasons[gid] = gid_dict['fail_reason']
            elif os.path.getsize(gid_dict['aa_gene_path']) <= 1:
                lq_gids.append(gid)
            else:
                result_dict[gid] = gid_dict

        if len(lq_gids + empty_gids) > 0:
            # genome files GTDB-Tk could not read are reported apart: their genome quality is not the cause
            unreadable_gids = [gid for gid in empty_gids if fail_reasons[gid].startswith(UNREADABLE_GENOME_REASON)]
            n_no_genes = len(lq_gids + empty_gids) - len(unreadable_gids)
            reasons = []
            if n_no_genes:
                reasons.append(f'{n_no_genes} as no genes were called by Prodigal (check the genome quality)')
            if unreadable_gids:
                reasons.append(f"{len(unreadable_gids)} as GTDB-Tk could not read the genome file "
                               f"(check that it is a standard FASTA file)")
            self.logger.warning(f'Skipping {len(lq_gids+empty_gids)} of {len(genomic_files)} '
                                f'genomes: {"; ".join(reasons)} (see gtdbtk.warnings.log).')
            self.warnings.warning(f'The following {len(lq_gids+empty_gids)} genomes have '
                                  f'been excluded from analysis (genome, reason):')


            # If there are few low-quality genomes just output to console.
            if len(lq_gids+empty_gids) > 10:
                for lq_gid in lq_gids:
                    self.warnings.info(lq_gid)
                    fails.write(f'{lq_gid}\tNo genes were called by Prodigal\n')
                for empty_gid in empty_gids:
                    self.warnings.info(f'{empty_gid}\t{fail_reasons[empty_gid]}')
                    fails.write(f'{empty_gid}\t{fail_reasons[empty_gid]}\n')
            else:
                for lq_gid in lq_gids:
                    self.logger.warning(f'Skipping: {lq_gid}')
                    self.warnings.info(lq_gid)
                    fails.write(f'{lq_gid}\tNo genes were called by Prodigal\n')
                for empty_gid in empty_gids:
                    self.logger.warning(f'Skipping: {empty_gid} ({fail_reasons[empty_gid]})')
                    self.warnings.info(f'{empty_gid}\t{fail_reasons[empty_gid]}')
                    fails.write(f'{empty_gid}\t{fail_reasons[empty_gid]}\n')

        fails.close()
        return result_dict
