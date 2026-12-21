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
import datetime
import logging
import multiprocessing as mp
import os
import re
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from tqdm import tqdm

from gtdbtk.biolib_lite.common import make_sure_path_exists
from gtdbtk.exceptions import GTDBTkExit
from gtdbtk.tools import tqdm_log
from gtdbtk.config.common import CONFIG

from collections import namedtuple

# the shards of the reference package are skani 0.4 databases (markers.bin2, sketches.db2)
MIN_SKANI_VERSION = (0, 4, 0)
# warning of the summary file for a genome skani could not read
SKANI_UNREADABLE_WARNING = 'skani could not read the genome: no ANI to GTDB representatives'

SkaniResult = namedtuple('SkaniResult', ['ref_file', 'query_file', 'ani', 'af_r', 'af_q'])


class SkANI(object):
    """Python wrapper for skani (https://github.com/bluenote-1577/skani)"""

    def __init__(self, cpus, force_single):
        """Instantiate the class.

        Parameters
        ----------
        cpus : int
            The number of CPUs to use.
        force_single : bool
            True if the ql and rl calls should be done individually.
        """
        self.cpus = max(cpus, 1)
        self.force_single = force_single
        self.logger = logging.getLogger('timestamp')
        self.warnings = logging.getLogger('warnings')
        # query genomes skani could not read (no sketch), see _sketch_queries: d[genome id] -> path
        self.unreadable_genomes = dict()
        self.version = self._get_version()
        self._suppress_v1_warning = False

    @staticmethod
    def _get_version():
        """Returns the version of skani on the system path.

        Returns
        -------
        str
            The string containing the skani version.
        """
        try:
            proc = subprocess.Popen(['skani', '-V'], stdout=subprocess.PIPE,
                                    stderr=subprocess.PIPE, encoding='utf-8')
            stdout, stderr = proc.communicate()
            version = re.search(r'skani (.+)', stdout)
            return version.group(1)
        except Exception as e:
            return 'unknown'

    @staticmethod
    def _get_reference_genome_id(ref_path):
        """ By default skani outputs the full path of the genome in the result
        genome id. This function retrieves the genome id from the path, get the base name
        and remove the extension _genomic.fna.gz (CONFIG.SKANI_REFERENCE_EXTENSION)"""
        ref_filename = os.path.basename(ref_path)
        return ref_filename.replace(CONFIG.SKANI_REFERENCE_EXTENSION, '')

    def parse_result_line(self, line):
        """Parses a line from Skani output into a SkaniResult."""
        tokens = line.strip().split('\t')
        if len(tokens) < 5:
            raise ValueError(f"Unexpected Skani result format: {line}")
        return SkaniResult(
            ref_file=tokens[0],
            query_file=tokens[1],
            ani=float(tokens[2]),
            af_r=float(tokens[3]),
            af_q=float(tokens[4])
        )


    def run_vs_all_reps(self, genomes, prefix,output_dir=None,skani_preset=None, report_progress=True):
        """Runs skani against all representatives in the GTDB.

        Parameters
        ----------
        genomes : dict[str, str]
            A dictionary containing the genome ids and their paths.
        ref_genomes : dict[str, str]
            A dictionary containing the reference genome ids and their paths.
        prefix : str
            The prefix to use for the output files.
        preset : str, optional
            The preset to use for skani, e.g. '--medium' or '--slow'.
        report_progress : bool, optional
            If True, report the progress of the skani run.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            A dictionary containing the ANI and AF for each comparison.
        """

        # debug only tke 5 genomes and 5 ref_genomes
        genomes = {k: genomes[k] for k in list(genomes)}

        # genomes = ref_genomes

        # Create a temporary directory to store the query and reference lists.
        with tempfile.TemporaryDirectory(prefix=prefix) as tmpdir:
            # Create the query and reference lists.
            ql = os.path.join(tmpdir, 'query_list.txt')

            # Write the query and reference lists to disk.
            reverse_dict_ql=self.write_list_to_file(genomes, ql)

            # Run skani
            results_all_vs_all= self.run_all_vs_all(ql,reverse_dict_ql,tmpdir,skani_preset,
                                                    report_progress=report_progress)

            return self.parse_results(iter(results_all_vs_all))


    def _check_skani_version(self):
        """The skani database of the reference package needs skani >= MIN_SKANI_VERSION."""
        found = re.match(r'(\d+)\.(\d+)\.(\d+)', self.version)
        if found and tuple(int(x) for x in found.groups()) < MIN_SKANI_VERSION:
            raise GTDBTkExit(f'skani {self.version} cannot read the skani database of this reference package: '
                             f'skani >= {".".join(map(str, MIN_SKANI_VERSION))} is required.')

    def _skani_shards(self):
        """The skani shards of the reference package, checked against shards_skani/metadata.tsv."""
        shards = CONFIG.SKANI_SHARDS
        if not shards:
            raise GTDBTkExit(f'No skani shards (shard_000, shard_001, ...) found in {CONFIG.SKANI_SHARDS_DIR}.')
        num_shards = CONFIG.SKANI_NUM_SHARDS
        if num_shards is not None and num_shards != len(shards):
            raise GTDBTkExit(f'{CONFIG.SKANI_SHARDS_DIR} has {len(shards)} skani shards but its metadata.tsv '
                             f'lists {num_shards}: the reference package is incomplete.')
        return shards

    def _search(self, base_args, database, query_list, result_lines):
        """Runs skani search of the genomes or sketches in query_list against one skani database
        and adds the result lines to result_lines."""
        #args += ['-t',f'{self.cpus}','-s',f'{skani_s}','--min-af',f'{skani_min_af}','--trace','--ql', ql, '--rl', rl, '-o', '/dev/stdout']
        args = base_args + ['-t',f'{self.cpus}','-d', database, '--ql', query_list,'--short-header', '-o', '/dev/stdout']

        capture_output= []

        proc = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding='utf-8')

        for line in proc.stdout:
            line = line.strip()
            capture_output.append(line)
            self.logger.debug(line)
            # if the line does not start with a timer we parse it
            if not re.match(r'^\[\d\d:\d\d:\d\d\.\d+\]', line):
                result_lines.add((line.strip()))

        proc.wait()

        if proc.returncode != 0:
            self.logger.error('STDOUT:\n' + "\n".join(capture_output))
            raise GTDBTkExit(f'skani returned a non-zero exit code on {database}.')

    def _sketch_queries(self, genome_paths, reverse_ql, tmpdir):
        """Sketches a batch of query genomes (skani sketch --separate-sketches) so that the
        search of each shard reads these sketches instead of sketching the genomes again.

        skani names each sketch after the genome file name and two query genomes can share
        one (e.g. contigs.fa in two folders), so each genome is first linked as
        <n>_<file name>. skani reports the linked path as the query file.

        skani skips the files it cannot read (e.g. not starting with '>', or a truncated gzip)
        with a warning and exits 0: a genome without a sketch is added to unreadable_genomes.

        Returns
        -------
        tuple[str, dict[str, str]]
            The path to the list of query sketches and the query id of each linked path.
        """
        link_dir = os.path.join(os.path.abspath(tmpdir), 'query_genomes')
        sketch_dir = os.path.join(os.path.abspath(tmpdir), 'query_sketches')
        make_sure_path_exists(link_dir)
        genome_list = os.path.join(tmpdir, 'query_genomes.txt')
        reverse_links, link_paths = dict(), dict()
        with open(genome_list, 'w') as fh_out:
            for idx, genome_path in enumerate(genome_paths):
                link = os.path.join(link_dir, f'{idx}_{os.path.basename(genome_path)}')
                os.symlink(os.path.abspath(genome_path), link)
                reverse_links[link] = reverse_ql.get(genome_path)
                link_paths[link] = genome_path
                fh_out.write(f'{link}\n')

        args = ['skani', 'sketch', '--separate-sketches', '-t', f'{self.cpus}',
                '-l', genome_list, '-o', sketch_dir]
        proc = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding='utf-8')
        stdout, _ = proc.communicate()
        self.logger.debug(stdout)
        if proc.returncode != 0:
            self.logger.error('STDOUT:\n' + stdout)
            raise GTDBTkExit('skani sketch returned a non-zero exit code on the query genomes.')

        sketch_list = os.path.join(tmpdir, 'query_sketches.txt')
        with open(sketch_list, 'w') as fh:
            for link in reverse_links:
                sketch = os.path.join(sketch_dir, f'{os.path.basename(link)}.sketch')
                if os.path.isfile(sketch):
                    fh.write(f'{sketch}\n')
                else:
                    self.unreadable_genomes[reverse_links[link]] = link_paths[link]
        return sketch_list, reverse_links

    def run_all_vs_all(self, ql,reverse_ql,tmpdir,skani_preset=None,report_progress=True):
        """Runs skani in batch mode against all genomes in the GTDB: the query genomes are searched
        against each shard of the reference database in turn (peak memory is that of the largest
        shard) and the hits of all shards are pooled, which gives the same hits as one database.
        The query genomes are processed in batches of CONFIG.SKANI_QUERY_BATCH: each batch is
        sketched once, searched against every shard, and its sketches are then deleted, so the
        temporary directory never holds more than one batch of sketches.

        Parameters
        ----------
        ql : str
            The path to the query list file.
        preset : str, optional
            The preset to use for skani, e.g. '--medium' or '--slow'.
        report_progress : bool, optional
            If True, report the progress of the skani run.

        Returns
        -------
        set[tuple[str, str, float, float, float]]
            A set containing tuples of the form (query_id, reference_id, ANI, AF_reference, AF_query).

        """

        ani_af = set()

        base_args = ['skani', 'search']
        if skani_preset:
            # is skani_preset doesnt start with "--" then add "--" to it
            if not skani_preset.startswith('--'):
                preset = f'--{skani_preset}'
                base_args.append(preset)

        self._check_skani_version()
        result_lines = set()

        shards = self._skani_shards()
        with open(ql) as fh:
            genome_paths = [line.strip() for line in fh if line.strip()]
        batch_size = CONFIG.SKANI_QUERY_BATCH
        batches = [genome_paths[i:i + batch_size] for i in range(0, len(genome_paths), batch_size)]

        self.logger.info(f'Searching {len(genome_paths):,} query genomes against {len(shards)} skani shards '
                         f'in {len(batches)} batch{"es" if len(batches) > 1 else ""} of up to {batch_size:,} genomes.')
        reverse_links = dict()
        # one step per shard search: the bar shows the batch and shard being searched
        with tqdm_log(total=len(batches) * len(shards), unit='shard', disable=not report_progress,
                      bar_format='==> Searched {n_fmt}/{total_fmt} {unit}s ({percentage:.0f}%) '
                                 '|{bar:15}| [ETA {remaining}{postfix}]') as p_bar:
            for batch_idx, batch in enumerate(batches, 1):
                batch_dir = os.path.join(tmpdir, f'skani_batch_{batch_idx}')
                p_bar.set_postfix_str(f'batch {batch_idx}/{len(batches)}: sketching {len(batch):,} genomes')
                self.logger.debug(f'skani batch {batch_idx}/{len(batches)}: sketching {len(batch):,} query genomes.')
                # each batch of query genomes is sketched once and the sketches searched against each shard
                query_sketches, batch_reverse_links = self._sketch_queries(batch, reverse_ql, batch_dir)
                reverse_links.update(batch_reverse_links)
                for shard_idx, shard in enumerate(shards, 1):
                    shard_name = os.path.basename(shard.rstrip(os.sep))
                    p_bar.set_postfix_str(f'batch {batch_idx}/{len(batches)}, shard {shard_idx}/{len(shards)} ({shard_name})')
                    self.logger.debug(f'skani batch {batch_idx}/{len(batches)}: searching shard '
                                      f'{shard_idx}/{len(shards)} ({shard_name}).')
                    self._search(base_args, shard, query_sketches, result_lines)
                    p_bar.update(1)
                shutil.rmtree(batch_dir)
        # skani reports the linked path of each query genome
        reverse_ql = reverse_links

        if self.unreadable_genomes:
            n = len(self.unreadable_genomes)
            self.warnings.info(f"skani could not read the following {n} genome{'' if n == 1 else 's'}:")
            for gid, path in sorted(self.unreadable_genomes.items()):
                self.warnings.info(f'{gid}\t{path}')
            self.logger.warning(f"skani could not read {n:,} genome{'' if n == 1 else 's'} "
                                f"(e.g. {sorted(self.unreadable_genomes)[0]}): no ANI to the GTDB "
                                f"representatives was computed for {'it' if n == 1 else 'them'}. "
                                f"Check that the file{'' if n == 1 else 's'} start{'s' if n == 1 else ''} with '>' "
                                f"and {'is' if n == 1 else 'are'} not truncated (list in the warnings log).")

        if len(result_lines)> 1:
            for result_line in result_lines:
                try:
                    if all(token in result_line.strip().split('\t') for token in ['Ref_file', 'Query_file', 'ANI', 'Align_fraction_ref', 'Align_fraction_query']):
                        self.logger.info('Capturing skani results.')
                        continue
                    parsed = self.parse_result_line(result_line)
                    ani_af.add((
                        reverse_ql.get(parsed.query_file),
                        self._get_reference_genome_id(parsed.ref_file),
                        parsed.ani,
                        parsed.af_r,
                        parsed.af_q
                    ))
                except Exception as e:
                    self.logger.error(f'Error parsing line: {result_line} ({e})')
                    continue
        return ani_af

    def run(self, dict_compare, dict_paths,skani_preset=None, report_progress=True):
        """Runs skani in batch mode.

        Parameters
        ----------
        dict_compare : dict[str, set[str]]
            All query to reference comparisons to be made.
        dict_paths : dict[str, str]
            The path for each genome id being compared.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            A dictionary containing the ANI and AF for each comparison."""

        # Create the multiprocessing items.
        manager = mp.Manager()
        q_worker = manager.Queue()
        q_writer = manager.Queue()
        q_results = manager.Queue()

        # Populate the queue of comparisons in forwards and reverse direction.
        n_total = 0
        list_comparisons = [(user_id, ref_id) for user_id, values in dict_compare.items() for ref_id in values]
        for qry, ref in list_comparisons:
            n_total += 1
            q_worker.put((qry, ref, dict_paths.get(qry), dict_paths.get(ref), skani_preset))

        # Set the terminate condition for each worker thread.
        [q_worker.put(None) for _ in range(self.cpus)]

        # Create each of the processes
        p_workers = [mp.Process(target=self._worker,
                                args=(q_worker, q_writer, q_results))
                     for _ in range(self.cpus)]

        p_writer = mp.Process(target=self._writer, args=(q_writer, n_total))

        # Start each of the threads.
        try:
            # Start the writer and each processing thread.
            p_writer.start()
            for p_worker in p_workers:
                p_worker.start()

            # Wait until each worker has finished.
            for p_worker in p_workers:
                p_worker.join()

                # Gracefully terminate the program.
                if p_worker.exitcode != 0:
                    raise GTDBTkExit('skani returned a non-zero exit code.')

            # Stop the writer thread.
            q_writer.put(None)
            p_writer.join()

        except Exception:
            for p in p_workers:
                p.terminate()
            p_writer.terminate()
            raise

        # Process and return each of the results obtained
        q_results.put(None)
        return self.parse_results(q_results, from_queue=True)

    def _worker(self, q_worker, q_writer, q_results):
        """Operates skani in list mode.

        Parameters
        ----------
        q_worker : mp.Queue
            A multiprocessing queue containing the available jobs.
        q_writer : mp.Queue
            A multiprocessing queue to track progress.
        q_results : mp.Queue
            A multiprocessing queue containing raw results.
        """
        while True:
            # Retrieve the next item, stop if the sentinel is found.
            job = q_worker.get(block=True)
            if job is None:
                break

            # Extract the values
            q, r, q_path,r_path,preset = job

            # Run skani
            result = self.run_proc(q, r, q_path, r_path,preset)
            q_results.put(result)
            q_writer.put(True)

        return True

    def _writer(self, q_writer, n_total):
        """The writer function, which reports the progress of the workers.

        Parameters
        ----------
        q_writer : mp.Queue
            A queue of genome ids which have been processed.
        n_total : int
            The total number of items to be processed.
        """
        with tqdm_log(unit='comparison', total=n_total) as p_bar:
            for _ in iter(q_writer.get, None):
                p_bar.update()

    def run_proc(self, qid, rid, ql, rl,skani_preset, report_progress=True):
        """Runs the skani process.

        Parameters
        ----------
        q : str
            The path to the query genome.
        r : str
            The path to the reference genome.
        ql : str
            The path to the query list file.
        rl : str
            The path to the reference list file.
        output : str
            The path to the output file.

        Returns
        -------
        dict[str, dict[str, float]]
            The ANI/AF of the query genomes to the reference genomes.
        """
        #
        args = ['skani', 'dist']
        if skani_preset:
            # is skani_preset doesnt start with "--" then add "--" to it
            if not skani_preset.startswith('--'):
                preset = f'--{skani_preset}'
                args.append(preset)
        #args += ['-s',f'{skani_s}','--min-af',f'{skani_min_af}','-q', ql, '-r', rl, '-o', '/dev/stdout']
        args += ['-q', ql, '-r', rl, '-o', '/dev/stdout']


        # self.logger.debug(' '.join(args))
        proc = subprocess.Popen(args, stdout=subprocess.PIPE,
                                stderr=subprocess.PIPE, encoding='utf-8')
        stdout, stderr = proc.communicate()

        if proc.returncode != 0:
            self.logger.error('STDOUT:\n' + stdout)
            self.logger.error('STDERR:\n' + stderr)
            raise GTDBTkExit('skani returned a non-zero exit code.')

        result_lines = stdout.splitlines()
        if len(result_lines) == 2:
            parsed = self.parse_result_line(result_lines[1])
            ani_af = (qid, rid, parsed.ani, parsed.af_r, parsed.af_q)
        else:
        #     # genomes too divergent to determine ANI and AF
        #     # with skani so default to zeros
            ani_af = "null"
        #     ani_af = (qid, rid, 0.0, 0.0, 0.0)


        return ani_af


    def run_triangle(self, genomes, prefix, skani_preset=None):
        """Runs skani triangle (all-vs-all) on a set of genomes.

        Parameters
        ----------
        genomes : dict[str, str]
            A dictionary containing the genome ids and their paths.
        prefix : str
            The prefix to use for the temporary directory.
        skani_preset : str, optional
            The preset to use for skani, e.g. '--medium' or '--slow'.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            The ANI/AF of each pair, in one direction (query -> reference).
        """
        with tempfile.TemporaryDirectory(prefix=prefix) as tmpdir:
            genome_list = os.path.join(tmpdir, 'genome_list.txt')
            reverse_dict = self.write_list_to_file(genomes, genome_list)

            args = ['skani', 'triangle', '-E', '-t', f'{self.cpus}', '-l', genome_list]
            if skani_preset:
                args.append(skani_preset if skani_preset.startswith('--') else f'--{skani_preset}')

            self.logger.debug(' '.join(args))
            proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, encoding='utf-8')
            if proc.returncode != 0:
                self.logger.error('STDERR:\n' + proc.stderr)
                raise GTDBTkExit('skani triangle returned a non-zero exit code.')

            results = []
            for line in proc.stdout.splitlines():
                if not line.strip() or line.startswith('Ref_file'):
                    continue
                parsed = self.parse_result_line(line)
                results.append((reverse_dict.get(parsed.query_file),
                                reverse_dict.get(parsed.ref_file),
                                parsed.ani,
                                parsed.af_r,
                                parsed.af_q))
            return self.parse_results(iter(results))

    def write_list_to_file(self, d_genomes, path):
        """Writes a query/reference list to disk.

        Parameters
        ----------
        d_genomes : dict[str, str]
            A dictionary containing the key as the accession and value as path.
        path : str
            The path to write the file to.
        """


        if d_genomes is None or path is None:
            return
        reverse_dict_ql = {v: k for k, v in d_genomes.items()}
        with open(path, 'w') as fh:
            for gid, gid_path in d_genomes.items():
                fh.write(f'{gid_path}\n')
        return reverse_dict_ql

    def parse_results(self, results, from_queue=False):
        """Parses results into a nested dictionary of ANI and AF values.

        Parameters
        ----------
        results : Iterable or multiprocessing.Queue
            The input results: either an iterable of tuples or a multiprocessing.Queue.
        from_queue : bool
            If True, the input is treated as a Queue and will read until a None is received.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            The ANI/AF of the query genome to all reference genomes.
        """
        out = dict()

        while True:
            if from_queue:
                job = results.get(block=True)
                if job == 'null':
                    continue
                if job is None:
                    break
            else:
                try:
                    job = next(results)
                except StopIteration:
                    break

            qid, rid, ani, af_r, af_q = job
            # Round away float noise from the /100 (e.g. 89.45/100 = 0.8945000000000001).
            # Otherwise classify (rounds AF once) and classify_wf (AF re-rounded to 5 digits in the
            # ani_summary file first) can report different 3-digit AFs for the same genome.
            max_af = round(max(af_r, af_q) / 100, 6)

            if qid not in out:
                out[qid] = {rid: {'ani': ani, 'af': max_af}}
            else:
                out[qid][rid] = {'ani': ani, 'af': max_af}

        return out

    def _parse_result_queue(self, q_results):
        """Creates the output dictionary given the results from skani

        Parameters
        ----------
        q_results : mp.Queue
            A multiprocessing queue containing raw results.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            The ANI/AF of the query genome to all reference genomes.
        """
        out = dict()
        while True:
            job = q_results.get(block=True)
            if job == 'null':
                continue
            if job is None:
                break

            qid, rid, ani, af_r, af_q = job
            max_af = max(af_r, af_q)
            # af is a percent, we need to divide it by 100
            max_af = max_af/100
            if qid not in out:
                out[qid] = {rid: {'ani': ani, 'af': max_af}}
            else:
                out[qid][rid] = {'ani': ani, 'af': max_af}

        return out

    def _parse_result_set(self, result_set):
        """Parses the result set from skani.

        Parameters
        ----------
        result_set : set[tuple[str, str, float, float, float]]
            The set of results from skani.

        Returns
        -------
        dict[str, dict[str, dict[str, float]]]
            The ANI/AF of the query genome to all reference genomes.
        """
        out = dict()
        for qid, rid, ani, af_r, af_q in result_set:
            max_af = max(af_r, af_q)
            # af is a percent, we need to divide it by 100
            max_af = max_af / 100
            if qid not in out:
                out[qid] = {rid: {'ani': ani, 'af': max_af}}
            else:
                out[qid][rid] = {'ani': ani, 'af': max_af}

        return out

