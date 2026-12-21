#!/usr/bin/env python3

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


__prog_name__ = 'generate_skani_sketchdb.py'
__prog_desc__ = 'Regenerate the SKANI sketch database from fasta files.'

__author__ = 'Pierre Chaumeil'
__copyright__ = 'Copyright 2026'
__credits__ = ['Pierre Chaumeil', 'Donovan Parks','Aaron Mussig']
__license__ = 'GPL3'
__version__ = '0.0.1'
__maintainer__ = 'Pierre Chaumeil'
__email__ = 'uqpchaum@uq.edu.au'
__status__ = 'Development'

# !/usr/bin/env python3

###############################################################################
#                                                                             #
#    This program is free software: you can redistribute it and/or modify     #
#    it under the terms of the GNU General Public License as published by     #
#    the Free Software Foundation, either version 3 of the License, or        #
#    (at your option) any later version.                                      #
#                                                                             #
###############################################################################

__prog_name__ = 'generate_skani_sketchdb.py'
__prog_desc__ = 'Regenerate the SKANI sketch database recursively from a directory, as one database and optionally as shards.'
__version__ = '0.4.0'

import hashlib
import math
import os
import sys
import argparse
import subprocess
import shutil
import re
import logging
import tempfile
import datetime
from tqdm import tqdm

# Configure Logging
logging.basicConfig(
    level=logging.INFO,
    format='[%(asctime)s] %(levelname)s: %(message)s',
    datefmt='%Y-%m-%d %H:%M:%S'
)
logger = logging.getLogger(__name__)

# Constants
METADATA_FILE = 'metadata.tsv'
# Files written by `skani sketch` (consolidated database). The names differ by skani version.
SKANI_DB_LAYOUTS = [
    {'index.db', 'markers.bin', 'sketches.db'},                                  # skani 0.3.x
    {'index.db2', 'markers.bin2', 'sketches.db2', 'markers.bin', 'README.txt'},  # skani 0.4.x
]
# Kept for compatibility: the skani 0.3.x file set.
CHECKSUM_FILES = SKANI_DB_LAYOUTS[0]
REQUIRED_FILES = CHECKSUM_FILES.union({METADATA_FILE})
ALL_DB_FILES = set().union(*SKANI_DB_LAYOUTS)

# Sub-directories of --output
FULL_DIR = 'full_skani'      # one database with every genome
SHARDS_DIR = 'shards_skani'  # the same genomes split into shard_000, shard_001, ...

SHARD_PREFIX = 'shard_'
SHARD_RE = re.compile(r'^shard_(\d+)$')
TMP_SUFFIX = '.tmp'


def get_skani_version():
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

def md5sum(file_path):
    hash_md5 = hashlib.md5()
    with open(file_path, "rb") as f:
        for chunk in iter(lambda: f.read(8192), b""):
            hash_md5.update(chunk)
    return hash_md5.hexdigest()


def genome_list_md5(genomes):
    """MD5 of the genome paths, one per line, so a shard can be matched to its genome list."""
    return hashlib.md5(''.join(g + '\n' for g in genomes).encode('utf-8')).hexdigest()


def db_layout_status(directory):
    """
    Compares the files in a database directory with the files skani writes.

    Returns (complete, missing, extra): complete is True when metadata.tsv and
    exactly one skani file layout are present; otherwise missing and extra name
    the files to add or remove, measured against the closest layout.
    """
    existing = set(os.listdir(directory))
    db_files = existing - {METADATA_FILE}
    for layout in SKANI_DB_LAYOUTS:
        if db_files == layout and METADATA_FILE in existing:
            return True, set(), set()
    extra = existing - ALL_DB_FILES - {METADATA_FILE}
    closest = max(SKANI_DB_LAYOUTS, key=lambda layout: len(layout & db_files))
    missing = (closest | {METADATA_FILE}) - existing
    return False, missing, extra


def read_metadata(directory):
    """Reads a metadata.tsv written by write_metadata into a dict."""
    meta = {}
    path = os.path.join(directory, METADATA_FILE)
    if not os.path.exists(path):
        return meta
    with open(path) as f:
        for line in f:
            key, sep, value = line.rstrip('\n').partition(':')
            if sep:
                meta[key] = value
    return meta


def write_metadata(output_dir, skani_version, genomes, args, extra_fields=None):
    """
    Writes a metadata file to the output directory to track versioning and parameters.
    """
    meta_path = os.path.join(output_dir, METADATA_FILE)
    with open(meta_path, 'w') as f:
        f.write(f"skani_version:{skani_version}\n")
        f.write(f"date_created:{datetime.datetime.now().isoformat()}\n")
        f.write(f"input_directory:{os.path.abspath(args.input)}\n")
        f.write(f"extension_filter:{args.extension}\n")
        f.write(f"num_genomes_sketches:{len(genomes)}\n")
        for key, value in (extra_fields or []):
            f.write(f"{key}:{value}\n")
        # Add Checksum values for integrity verification
        for file_name in sorted(ALL_DB_FILES):
            file_path = os.path.join(output_dir, file_name)
            if os.path.exists(file_path):
                checksum = md5sum(file_path)
                f.write(f"{file_name}_md5:{checksum}\n")


def check_output_layout(output_dir):
    """
    Exits if the output directory holds anything other than the
    full_skani and shards_skani directories this script writes.
    """
    if not os.path.exists(output_dir):
        return
    allowed = {FULL_DIR, FULL_DIR + TMP_SUFFIX, SHARDS_DIR}
    unexpected = {e for e in os.listdir(output_dir)
                  if e not in allowed or not os.path.isdir(os.path.join(output_dir, e))}
    if unexpected:
        logger.error(f"Directory {output_dir} contains unexpected files: {unexpected}")
        logger.error(f"Only {FULL_DIR} and {SHARDS_DIR} are expected. "
                     "Please remove them manually or choose a new output location.")
        sys.exit(1)


def check_full_dir(full_dir, genomes):
    """
    Checks the single (unsharded) database before sketching.

    Returns True when it is complete and was built from the same genome list, so it
    is not sketched again. An unfinished build or one from a different genome list is
    removed. Exits if the directory holds files skani does not write.
    """
    tmp_dir = full_dir + TMP_SUFFIX
    if os.path.exists(tmp_dir):
        logger.warning(f"Removing unfinished database {tmp_dir}")
        shutil.rmtree(tmp_dir)
    if not os.path.exists(full_dir):
        return False

    complete, missing, extra = db_layout_status(full_dir)
    if extra:
        logger.error(f"Directory {full_dir} contains unexpected files: {extra}")
        logger.error("Please remove this directory manually or choose a new output location.")
        sys.exit(1)
    if complete and read_metadata(full_dir).get('genome_list_md5') == genome_list_md5(genomes):
        return True
    if missing:
        logger.warning(f"Directory {full_dir} is incomplete. Missing required files: {missing}; rebuilding it.")
    else:
        logger.warning(f"Database {full_dir} was built from a different genome list; rebuilding it.")
    shutil.rmtree(full_dir)
    return False


def plan_shards(genomes, shard_size):
    """
    Splits the genomes into the fewest shards of at most shard_size genomes,
    with shard sizes differing by at most one. Genomes are sorted first so the
    split is the same on every run.
    """
    genomes = sorted(genomes)
    num_shards = math.ceil(len(genomes) / shard_size)
    base, rem = divmod(len(genomes), num_shards)
    shards, start = [], 0
    for i in range(num_shards):
        end = start + base + (1 if i < rem else 0)
        shards.append((f'{SHARD_PREFIX}{i:03d}', genomes[start:end]))
        start = end
    return shards


def check_sharded_output_dir(output_dir, shards):
    """
    Checks a sharded output directory before sketching.

    Exits if the directory holds anything this script did not write. Returns
    (done, complete): done is the set of shards that are complete and match the
    planned genome lists, which are not sketched again; complete is True when every
    shard and the top-level metadata.tsv are present. Incomplete shards and shards
    built from a different genome list are removed.
    """
    if not os.path.exists(output_dir):
        return set(), False

    entries = set(os.listdir(output_dir))
    planned = {name: genome_list_md5(genomes) for name, genomes in shards}

    unexpected = set()
    stale = set()
    for entry in entries:
        if entry == METADATA_FILE:
            continue
        name = entry[:-len(TMP_SUFFIX)] if entry.endswith(TMP_SUFFIX) else entry
        if not SHARD_RE.match(name) or not os.path.isdir(os.path.join(output_dir, entry)):
            unexpected.add(entry)
        elif name not in planned:
            stale.add(entry)
    if unexpected:
        logger.error(f"Directory {output_dir} contains unexpected files: {unexpected}")
        logger.error("Please remove this directory manually or choose a new output location.")
        sys.exit(1)
    if stale:
        logger.error(f"Directory {output_dir} contains shards that are not part of this run: {sorted(stale)}. "
                     "Was it built with a different --shard-size or input?")
        logger.error("Please remove this directory manually or choose a new output location.")
        sys.exit(1)

    done = set()
    for name, md5 in planned.items():
        shard_dir = os.path.join(output_dir, name)
        tmp_dir = shard_dir + TMP_SUFFIX
        if os.path.exists(tmp_dir):
            logger.warning(f"Removing unfinished shard {tmp_dir}")
            shutil.rmtree(tmp_dir)
        if not os.path.exists(shard_dir):
            continue
        complete, missing, extra = db_layout_status(shard_dir)
        if complete and not extra and read_metadata(shard_dir).get('genome_list_md5') == md5:
            done.add(name)
        else:
            logger.warning(f"Shard {shard_dir} is incomplete or built from a different genome list; rebuilding it.")
            shutil.rmtree(shard_dir)

    top_meta = os.path.join(output_dir, METADATA_FILE)
    if len(done) == len(planned) and os.path.exists(top_meta):
        return done, True
    if os.path.exists(top_meta):
        os.remove(top_meta)
    return done, False



def get_genome_files(input_dir, extension):
    """
    Recursively find genome files with a specific extension and non-zero size.
    """
    valid_genomes = []
    logger.info(f"Scanning {input_dir} for files ending in '{extension}'...")

    for root, dirs, files in os.walk(input_dir):
        for file in files:
            if file.endswith(extension):
                file_path = os.path.join(root, file)
                if os.path.getsize(file_path) == 0:
                    logger.warning(f"Skipping empty file: {file_path}")
                    continue
                valid_genomes.append(os.path.abspath(file_path))

    return valid_genomes


def run_skani_sketch(genome_list, output_dir, cpus, pbar=None):
    """
    Runs skani sketch using a temporary list file.

    If pbar is given, progress is added to it (used to show one bar across all
    shards); otherwise a progress bar is created for this run.
    """
    total_genomes = len(genome_list)
    if total_genomes == 0:
        logger.error("No valid genomes found to sketch.")
        sys.exit(1)

    # Create a temporary file to list the genomes
    with tempfile.NamedTemporaryFile(mode='w', delete=False) as tmp_list:
        for path in genome_list:
            tmp_list.write(path + '\n')
        list_file_path = tmp_list.name

    own_pbar = pbar is None
    try:
        args = ['skani', 'sketch']

        args += ['-o', output_dir]
        args += ['-t', str(cpus)]
        args += ['-l', list_file_path]

        logger.info(f"Starting skani sketch on {total_genomes} genomes using {cpus} threads.")

        proc = subprocess.Popen(
            args,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            encoding='utf-8',
            bufsize=1,
            universal_newlines=True
        )

        progress_re = re.compile(r"(\d+)\s+sequences sketched")
        if own_pbar:
            pbar = tqdm(total=total_genomes, desc="Sketching", unit="genomes", ncols=100)
        last_count = 0

        for line in proc.stdout:
            line = line.strip()
            # Pass through errors/warnings to console, but keep progress bar clean
            if "error" in line.lower() or "warning" in line.lower():
                if not progress_re.search(line):
                    tqdm.write(line)

            m = progress_re.search(line)
            if m:
                count = min(int(m.group(1)), total_genomes)
                delta = count - last_count
                if delta > 0:
                    pbar.update(delta)
                    last_count = count

        if last_count < total_genomes:
            pbar.update(total_genomes - last_count)

        if own_pbar:
            pbar.close()
        return_code = proc.wait()

        if return_code != 0:
            logger.error(f"Skani failed with exit code {return_code}")
            sys.exit(return_code)

    finally:
        if os.path.exists(list_file_path):
            os.remove(list_file_path)


def build_full(genomes, full_dir, args, skani_version, pbar):
    """
    Sketches all genomes into one database at full_dir. It is written to
    full_dir.tmp and renamed when finished, so an interrupted run leaves no
    half-written database behind.
    """
    tmp_dir = full_dir + TMP_SUFFIX
    tqdm.write(f"Sketching {FULL_DIR}: {len(genomes)} genomes")
    run_skani_sketch(genomes, tmp_dir, args.cpus, pbar)
    write_metadata(tmp_dir, skani_version, genomes, args, [
        ('genome_list_md5', genome_list_md5(genomes)),
    ])
    os.rename(tmp_dir, full_dir)


def build_shards(genomes, shards, done, shards_dir, args, skani_version, pbar):
    """
    Sketches the shards not in done into shards_dir/shard_000, shard_001, ... Each shard
    is a complete skani database with its own metadata.tsv; a top-level metadata.tsv is
    written once every shard is done. Each shard is sketched into shard_NNN.tmp and
    renamed when finished, so an interrupted run can be restarted and keeps the
    finished shards.
    """
    os.makedirs(shards_dir, exist_ok=True)
    for name, shard_genomes in shards:
        if name in done:
            continue
        shard_dir = os.path.join(shards_dir, name)
        tmp_dir = shard_dir + TMP_SUFFIX
        tqdm.write(f"Sketching {SHARDS_DIR}/{name}: {len(shard_genomes)} genomes")
        run_skani_sketch(shard_genomes, tmp_dir, args.cpus, pbar)
        write_metadata(tmp_dir, skani_version, shard_genomes, args, [
            ('shard', name),
            ('genome_list_md5', genome_list_md5(shard_genomes)),
        ])
        os.rename(tmp_dir, shard_dir)

    # Top-level metadata, written last: its presence marks the sharded database as complete.
    fields = [('shard_size', args.shard_size), ('num_shards', len(shards)),
              ('genome_list_md5', genome_list_md5(genomes))]
    for name, shard_genomes in shards:
        fields.append((f'{name}_num_genomes', len(shard_genomes)))
        fields.append((f'{name}_genome_list_md5', genome_list_md5(shard_genomes)))
    write_metadata(shards_dir, skani_version, genomes, args, fields)


def main():

    print(__prog_name__ + ' v' + __version__ + ': ' + __prog_desc__)
    print('  by ' + __author__ + ' (' + __email__ + ')' + '\n')


    parser = argparse.ArgumentParser(description=__prog_desc__)

    parser.add_argument('-i', '--input', required=True, help="Input directory containing genome files")
    parser.add_argument('-o', '--output', required=True,
                        help=f"Output directory. The database with every genome is written to "
                             f"<output>/{FULL_DIR}, and the shards (with --shard-size) to <output>/{SHARDS_DIR}")
    parser.add_argument('-x', '--extension', default='.gz', help="File extension to filter by (default: .gz)")
    parser.add_argument('-t', '--cpus', type=int, default=os.cpu_count(), help="Number of threads to use")
    parser.add_argument('-s', '--shard-size', type=int, default=0,
                        help=f"Also split the genomes into shards of at most this many genomes, "
                             f"written as <output>/{SHARDS_DIR}/shard_000, shard_001, ... (each a complete "
                             f"skani database). Shards are balanced so sizes differ by at most one. "
                             f"Default 0: only <output>/{FULL_DIR}.")

    args = parser.parse_args()
    if args.shard_size < 0:
        parser.error('--shard-size must be 0 (no sharding) or a positive number of genomes')

    skani_version = get_skani_version()
    logger.info(f"Running skani v{skani_version}")

    full_dir = os.path.join(args.output, FULL_DIR)
    shards_dir = os.path.join(args.output, SHARDS_DIR)
    check_output_layout(args.output)

    #Find Genomes (sorted, so the shard split is the same on every run)
    genomes = sorted(get_genome_files(args.input, args.extension))
    if not genomes:
        logger.error("No valid genomes found to sketch.")
        sys.exit(1)

    #Check what is already built
    full_done = check_full_dir(full_dir, genomes)
    shards, shards_done, shards_complete = [], set(), True
    if args.shard_size:
        shards = plan_shards(genomes, args.shard_size)
        logger.info(f"Splitting {len(genomes)} genomes into {len(shards)} shards of at most "
                    f"{args.shard_size} genomes ({min(len(g) for _, g in shards)}-{max(len(g) for _, g in shards)} each).")
        shards_done, shards_complete = check_sharded_output_dir(shards_dir, shards)
    elif os.path.exists(shards_dir):
        logger.warning(f"{shards_dir} exists but --shard-size was not given; leaving it unchanged.")

    if full_done and shards_complete:
        logger.info(f"Valid sketch database found at {full_dir} (includes metadata).")
        if args.shard_size:
            logger.info(f"Valid sharded sketch database found at {shards_dir} ({len(shards)} shards, includes metadata).")
        logger.warning("Please remove this directory manually or choose a new output location.")
        sys.exit(0)
    if full_done:
        logger.info(f"Reusing complete database {full_dir}.")
    if shards_done:
        logger.info(f"Reusing {len(shards_done)} of {len(shards)} complete shards in {shards_dir}.")

    #Run Sketch, with one progress bar for everything still to do
    os.makedirs(args.output, exist_ok=True)
    total = (0 if full_done else len(genomes)) + sum(len(g) for n, g in shards if n not in shards_done)
    pbar = tqdm(total=total, desc="Sketching", unit="genomes", ncols=100)
    if not full_done:
        build_full(genomes, full_dir, args, skani_version, pbar)
    if args.shard_size:
        build_shards(genomes, shards, shards_done, shards_dir, args, skani_version, pbar)
    pbar.close()

    logger.info(f"Sketching complete. Database and metadata saved to: {full_dir}")
    if args.shard_size:
        logger.info(f"Sharded database ({len(shards)} shards) and metadata saved to: {shards_dir}")


if __name__ == '__main__':
    main()
