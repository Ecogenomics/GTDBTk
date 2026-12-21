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
import os
import random
import sys
import tempfile
from collections import defaultdict
from operator import itemgetter

import dendropy

from numpy import median as np_median

from gtdbtk.config.common import CONFIG
from gtdbtk.ani_rep import ANIRep, ANISummaryFile, SkaniRawHitsFile, SkaniFailedGenomesFile
from gtdbtk.biolib_lite.common import make_sure_path_exists,canonical_gid
from gtdbtk.biolib_lite.execute import check_dependencies
from gtdbtk.biolib_lite.newick import parse_label
from gtdbtk.biolib_lite.seq_io import read_seq, read_fasta
from gtdbtk.biolib_lite.taxonomy import Taxonomy
from gtdbtk.config.output import *
from gtdbtk.de_novo_species import GenomeClustering
from gtdbtk.exceptions import GenomeMarkerSetUnknown, GTDBTkExit
from gtdbtk.external.gplace import GPlace
from gtdbtk.external.skani import SKANI_UNREADABLE_WARNING
from gtdbtk.jplace_table import JplaceTable, TableEdge, best_placements

from gtdbtk.files.classify_summary import ClassifySummaryFileAR53, ClassifySummaryFileBAC120, ClassifySummaryFileRow
from gtdbtk.files.marker.copy_number import CopyNumberFileAR53, CopyNumberFileBAC120
from gtdbtk.files.gplace_classification import GPlaceClassifyFileBAC120, GPlaceClassifyFileAR53
from gtdbtk.files.prodigal.tln_table_summary import TlnTableSummaryFile
from gtdbtk.files.red_dict import REDDictFileAR53, REDDictFileBAC120
from gtdbtk.files.gtdb_radii import GTDBRadiiFile
from gtdbtk.files.missing_genomes import DisappearingGenomesFileAR53, DisappearingGenomesFileBAC120
from gtdbtk.markers import Markers
from gtdbtk.relative_distance import RelativeDistance
from gtdbtk.tools import add_ncbi_prefix, symlink_f, get_reference_ids, TreeTraversal, \
    calculate_patristic_distance, tqdm_log, standardise_taxonomy, aa_percent_msa


sys.setrecursionlimit(15000)


class TreeEdge(object):
    """What the RED and topology rules read for one placed genome, from the gplace tog tree:
    the node the genome is attached to and the reference genomes below it (see
    gtdbtk.jplace_table.TableEdge for the same from the jplace table)."""

    def __init__(self, classify, leaf, tt):
        self.classify, self.tt = classify, tt
        # In some cases , gplace can associate 2 user genomes
        # on the same parent node so we need to go up the tree
        # to find a node with a reference genome as leaf.
        cur_node = leaf.parent_node
        list_subnode = [subnd.taxon.label.replace("'", '')
                        for subnd in tt.get_leaf_nodes(cur_node)]
        while len(set(list_subnode) & classify.reference_ids) < 1:
            cur_node = cur_node.parent_node
            list_subnode = [subnd.taxon.label.replace("'", '')
                            for subnd in tt.get_leaf_nodes(cur_node)]
        self.node = cur_node
        self.red = cur_node.rel_dist

        parent_taxon_node = cur_node.parent_node
        _support, parent_taxon, _aux_info = parse_label(parent_taxon_node.label)
        while parent_taxon_node is not None and not parent_taxon:
            parent_taxon_node = parent_taxon_node.parent_node
            _support, parent_taxon, _aux_info = parse_label(parent_taxon_node.label)
        self.parent_taxon = parent_taxon
        self.parent_red = parent_taxon_node.rel_dist

    def ref_ids(self):
        """Reference genomes under the node."""
        return [childnd.taxon.label.replace("'", '')
                for childnd in self.tt.get_leaf_nodes(self.node)
                if childnd.taxon.label in self.classify.reference_ids]

    def n_refs(self):
        return len(self.ref_ids())

    def first_ref(self):
        return self.ref_ids()[0]

    def unique_name(self, rank):
        """The name all reference genomes under the node have for a rank, or None."""
        names = {self.classify.gtdb_taxonomy.get(name)[self.classify.order_rank.index(rank)]
                 for name in self.ref_ids()}
        return names.pop() if len(names) == 1 else None

    def child_taxon(self, child_rk):
        """(taxon, RED) of the first internal node labelled with child_rk under the node."""
        for subranknd in self.node.preorder_iter():
            _support, subranknd_taxon, _aux_info = parse_label(subranknd.label)
            if subranknd.is_internal() \
                    and subranknd_taxon is not None \
                    and subranknd_taxon.startswith(child_rk):
                return subranknd_taxon, subranknd.rel_dist
        return None, None

    def redtax(self, closest_rank):
        list_subnode = [subnd.taxon.label.replace("'", '')
                        for subnd in self.tt.get_leaf_nodes(self.node)]
        return self.classify._get_redtax(list_subnode, closest_rank)


class Classify(object):
    """Determine taxonomic classification of genomes by ML placement."""

    def __init__(self, cpus=1, gplace_cpus=None, af_threshold=None,skip_gplace=False, use_jplace_table=False):
        """Initialize."""

        check_dependencies(['gplace', 'skani'])

        self.skip_gplace = skip_gplace
        self.use_jplace_table = use_jplace_table

        self.taxonomy_file = CONFIG.TAXONOMY_FILE
        self.af_threshold = af_threshold if af_threshold else CONFIG.AF_THRESHOLD
        self.gtdb_taxonomy = Taxonomy().read(self.taxonomy_file)

        self.order_rank = ["d__", "p__", "c__", "o__", 'f__', 'g__', 's__']

        self.DOMAIN_IDX = 0
        self.PHYLUM_IDX = 1
        self.CLASS_IDX = 2
        self.ORDER_IDX = 3
        self.FAMILY_IDX = 4

        self.logger = logging.getLogger('timestamp')

        self.cpus = max(cpus, 1)
        self.gplace_cpus = max(gplace_cpus if gplace_cpus else cpus, 1)

        self.gtdb_radii = GTDBRadiiFile()

        self.species_radius = self.parse_radius_file()

        # lowest circumscription radius across all reps (the default, ~95%);
        # used to gate the "outside ANI radius" warning to genuine near-misses
        self.min_species_radius = min(self.species_radius.values()) if self.species_radius else 95.0

        self.reference_ids = get_reference_ids()


    @staticmethod
    def parse_radius_file():
        with open(CONFIG.RADII_FILE) as f:
            return {line.split('\t')[1].replace('GB_', '').replace('RS_', ''): float(line.split('\t')[2])
                for line in f}

    def place_genomes(self,
                      user_msa_file,
                      marker_set_id,
                      out_dir,
                      prefix,
                      gplace_max_memory=None):
        """Place genomes into reference tree using gplace."""

        # No memory check here: gplace warns itself when its estimated peak is above the
        # available memory, and the warning is passed to the GTDB-Tk log (GPlace._writer).

        # run gplace to place bins in reference genome tree
        num_genomes = sum([1 for _seq_id, _seq in read_seq(user_msa_file)])

        # get path to gplace reference package
        gplace_ref_pkg = None
        if marker_set_id == 'bac120':
            self.logger.log(CONFIG.LOG_TASK,
                            f'Placing {num_genomes:,} bacterial genomes '
                            f'into reference tree with gplace using '
                            f'{self.gplace_cpus} CPUs (be patient).')
            gplace_ref_pkg = os.path.join(CONFIG.GPLACE_DIR,
                                           CONFIG.GPLACE_BAC120_REF_PKG)

        elif marker_set_id == 'ar53':
            self.logger.log(CONFIG.LOG_TASK,
                            f'Placing {num_genomes:,} archaeal genomes into '
                            f'reference tree with gplace using '
                            f'{self.gplace_cpus} CPUs (be patient).')
            gplace_ref_pkg = os.path.join(CONFIG.GPLACE_DIR,
                                           CONFIG.GPLACE_AR53_REF_PKG)
        else:
            raise GenomeMarkerSetUnknown(f'Unknown marker set: {marker_set_id}')


        # create gplace output directory
        gplace_out_dir = os.path.join(out_dir, DIR_GPLACE)
        if not os.path.exists(gplace_out_dir):
            os.makedirs(gplace_out_dir)

        # run gplace
        gplace_json_out, gplace_out = None, None
        if marker_set_id == 'bac120':
            gplace_out = os.path.join(out_dir, PATH_BAC120_GPLACE_OUT)
            gplace_json_out = os.path.join(
                out_dir, PATH_BAC120_GPLACE_JSON)
        elif marker_set_id == 'ar53':
            gplace_out = os.path.join(out_dir, PATH_AR53_GPLACE_OUT)
            gplace_json_out = os.path.join(out_dir, PATH_AR53_GPLACE_JSON)
        else:
            self.logger.error('There was an error determining the marker set.')
            raise GenomeMarkerSetUnknown

        gplace = GPlace()
        if marker_set_id == 'bac120':
            self.logger.info(f'gplace version: {gplace.version}')
        # #DEBUG: Skip gplace
        if not self.skip_gplace:
            gplace.run(self.gplace_cpus, 'wag', gplace_ref_pkg, gplace_json_out,
                        user_msa_file, gplace_out, gplace_max_memory)
        else:
            self.logger.warning('Skipping gplace for debug purposes.')

        # extract tree
        tree_file = None
        if marker_set_id == 'bac120':
            tree_file = os.path.join(
                out_dir, PATH_BAC120_TREE_FILE.format(prefix=prefix))
        elif marker_set_id == 'ar53':
            tree_file = os.path.join(
                out_dir, PATH_AR53_TREE_FILE.format(prefix=prefix))
        else:
            self.logger.error('There was an error determining the marker set.')
            raise GenomeMarkerSetUnknown
        gplace.tog(gplace_json_out, tree_file)
        return tree_file

    def _jplace_table_edges(self, marker_set_id, out_dir, user_msa_file):
        """{genome: TableEdge} for the genomes of the user MSA placed by gplace, from the
        jplace and the release's jplace table."""
        if marker_set_id == 'bac120':
            jplace = os.path.join(out_dir, PATH_BAC120_GPLACE_JSON)
            table_file, red_file = CONFIG.JPLACE_TABLE_BAC120, CONFIG.MRCA_RED_BAC120
        else:
            jplace = os.path.join(out_dir, PATH_AR53_GPLACE_JSON)
            table_file, red_file = CONFIG.JPLACE_TABLE_AR53, CONFIG.MRCA_RED_AR53
        if not os.path.isfile(table_file):
            raise GTDBTkExit(f'jplace table not found: {table_file}')
        jplace_tree, best = best_placements(jplace)
        table = JplaceTable(table_file)
        table.check(jplace_tree, red_file, self.taxonomy_file)
        user_genome_ids = set(read_fasta(user_msa_file).keys())
        return {gid: TableEdge(table, edge_num, distal_length, self.gtdb_taxonomy)
                for gid, (edge_num, distal_length) in best.items() if gid in user_genome_ids}

    def _parse_red_dict(self, red_dist_dict):
        rank_map = {'domain': 'd__', 'phylum': 'p__', 'class': 'c__',
                    'order': 'o__', 'family': 'f__', 'genus': 'g__', 'species': 's__'}

        # Combine map with existing short keys
        lookup = {**rank_map, **{v: v for v in rank_map.values()}}

        return {lookup[k]: v for k, v in red_dist_dict.items() if k in lookup}

    def parser_marker_summary_file(self, marker_summary_fh):
        results = dict()
        for gid, marker_dict in marker_summary_fh.genomes.items():
            multi_hits_percent = (100 * len(marker_dict['mul'])) / \
                                 len(marker_summary_fh.marker_names)
            if multi_hits_percent >= CONFIG.DEFAULT_MULTIHIT_THRESHOLD:
                results[gid] = round(multi_hits_percent, 1)
        return results

    def run(self,
            genomes,
            align_dir,
            out_dir,
            prefix,
            gplace_max_memory=None,
            debugopt=False,
            skip_ani_screen=False,
            genes=False,
            ani_summary_files=None,
            unassigned_hits_file=None,
            skani_failed_file=None,
            all_classified_ani=False,
            all_failed_prodigal=False,
            process_classified_genomes=False,
            de_novo_species_file=None,
            de_novo_clusters_file=None):
        """Classify genomes based on position in reference tree.

        --de_novo_species: classify clusters the genomes itself (de_novo_species_file, the QC file),
        classify_wf passes the clusters computed before identify (de_novo_clusters_file)."""
        #v2.7.1:genomes can be all identified with skani but if we use process_classified_genomes
        #We still need the  _bac_gids, _ar_gids, bac_ar_diff
        bac_ar_diff = {}  # also read by the ANI screen below, which can run when genome_domain() is skipped
        if (not all_classified_ani and not all_failed_prodigal) or process_classified_genomes:
            _bac_gids, _ar_gids, bac_ar_diff = Markers().genome_domain(align_dir, prefix)



        # If prescreen is set to True, then we will first run all genomes against a skani database
        # of all genomes in the reference package. The next step will be to classify those genomes with
        # skani.
        # All genomes classified with skani will be removed from the input genomes list for the
        # rest of the pipeline.
        skani_classified_user_genomes = {}
        # keep full per-genome skani hits per genome for below-radius reporting and under ANI radius warning
        raw_skani_results = {}
        # --genes: inputs are proteins, skani cannot compare them to the nucleotide reference genomes.
        # This check must happen before the ANI block (it used to be inside it, so skani still ran).
        if genes and not skip_ani_screen:
            self.logger.warning('The --genes flag is set to True. The ANI screening steps will be skipped.')
            skip_ani_screen = True
        if genes and de_novo_species_file:
            self.logger.warning('The --genes flag is set to True. De novo species clustering will be skipped.')
            de_novo_species_file = None
        de_novo_clusters = GenomeClustering.read_clusters(de_novo_clusters_file) if de_novo_clusters_file else None
        # de novo representatives whose cluster has been written to a summary file
        self.de_novo_reps_written, de_novo_all_reps = set(), set()
        # genomes skani could not read: a warning is added to their summary rows
        self.skani_failed_genomes = set()

        if not skip_ani_screen:
            ani_rep = ANIRep(self.cpus)
            # we store all the skani information in the classify directory
            skani_results = ani_rep.run_skani(genomes, prefix)
            self.skani_failed_genomes = ani_rep.skani_failed_genomes
            # retain raw hits for the tree stage
            raw_skani_results = skani_results

            skani_classified_user_genomes = self._sort_skani_results_pre_gplace(
                skani_results,bac_ar_diff)

            len_skani_classified_bac120 = len(skani_classified_user_genomes['bac120']) \
                if 'bac120' in skani_classified_user_genomes else 0

            len_skani_classified_ar53 = len(skani_classified_user_genomes['ar53']) \
                if 'ar53' in skani_classified_user_genomes else 0

            self.logger.info(f'{len_skani_classified_ar53+len_skani_classified_bac120} genome(s) have '
                             f'been classified using the ANI pre-screening step.')

            if process_classified_genomes:
                self.logger.warning(f'The --place_species flag is set to True. All genomes will be placed '
                                    f'in the reference tree.')

        if skip_ani_screen and ani_summary_files is not None:
            # if the ani_Screen step was run, we need to load the results from the ani_summary_files
            # and use them to generate the final taxonomy file
            skani_classified_user_genomes = self.load_skani_results_pre_gplace(ani_summary_files)

        # classify_wf / resume: skani was run by the ani_screen step, not here. Reload the raw hits
        # of genomes it did not classify so below-radius / low-AF reporting still happens (Issue #717).
        # classify_wf / resume: the genomes skani could not read in the ANI screen step
        if skip_ani_screen and not genes and skani_failed_file and os.path.isfile(skani_failed_file):
            self.skani_failed_genomes = SkaniFailedGenomesFile.read(skani_failed_file)

        if skip_ani_screen and not genes and unassigned_hits_file:
            if os.path.isfile(unassigned_hits_file):
                raw_skani_results = SkaniRawHitsFile.read(unassigned_hits_file)
            else:
                self.logger.warning(f'skani hits file from the ANI screen step not found ({unassigned_hits_file}); '
                                    f'below-radius / low-AF near misses will not be reported.')

        #import IPython; IPython.embed()  # DEBUG
        output_files = {}

        # --de_novo_species with classify alone: all genomes are clustered once, before the domain loop,
        # as classify_wf does, so cluster numbers are unique across domains and the same in both routes
        if de_novo_species_file and not all_classified_ani and not all_failed_prodigal:
            de_novo_clusters, de_novo_file = self._run_de_novo_species(
                de_novo_species_file, genomes, skani_classified_user_genomes, raw_skani_results, out_dir, prefix)
            output_files.setdefault('de_novo_species', []).append(de_novo_file)

        # if all genomes were classified with skani, we can stop here
        # we write the summary files
        if all_classified_ani and not process_classified_genomes:
            # if skani_classified_user_genomes is has key marker_set_id, we
            # need to add those genomes to the summary file and remove those genomes to the list of genomes
            # to process with gplace
            for marker_set_id in ('ar53', 'bac120'):
                if marker_set_id == 'ar53':
                    summary_file = ClassifySummaryFileAR53(out_dir, prefix)
                elif marker_set_id == 'bac120':
                    summary_file = ClassifySummaryFileBAC120(out_dir, prefix)
                if skani_classified_user_genomes and marker_set_id in skani_classified_user_genomes:
                    list_summary_rows = skani_classified_user_genomes.get(marker_set_id)
                    for row in list_summary_rows:
                        summary_file.add_row(row)
                    summary_file.write()
                # Symlink to the summary file from the root
                if summary_file.has_row():
                    if marker_set_id == 'bac120':
                        symlink_f(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix),
                                  os.path.join(out_dir,
                                               os.path.basename(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix))))
                    elif marker_set_id == 'ar53':
                        symlink_f(PATH_AR53_SUMMARY_OUT.format(prefix=prefix),
                                  os.path.join(out_dir, os.path.basename(PATH_AR53_SUMMARY_OUT.format(prefix=prefix))))
                    output_files.setdefault(marker_set_id, []).append(summary_file.path)
            return output_files
        elif not all_failed_prodigal:
            for marker_set_id in ('ar53', 'bac120'):
                warning_counter, prodigal_failed_counter = [], []
                if marker_set_id == 'ar53':
                    marker_summary_fh = CopyNumberFileAR53(align_dir, prefix)
                    marker_summary_fh.read()
                    if os.path.isfile(os.path.join(align_dir,
                                                   PATH_AR53_USER_MSA.format(prefix=prefix))):
                        user_msa_file = os.path.join(align_dir,
                                                     PATH_AR53_USER_MSA.format(prefix=prefix))
                    else:
                        user_msa_file = os.path.join(align_dir,
                                                     PATH_AR53_USER_MSA.format(prefix=prefix) + '.gz')
                    summary_file = ClassifySummaryFileAR53(out_dir, prefix)
                    red_dict_file = REDDictFileAR53(out_dir, prefix)
                    disappearing_genomes_file = DisappearingGenomesFileAR53(out_dir, prefix)
                    gplace_classify_file = GPlaceClassifyFileAR53(out_dir, prefix)
                elif marker_set_id == 'bac120':
                    marker_summary_fh = CopyNumberFileBAC120(align_dir, prefix)
                    marker_summary_fh.read()
                    if os.path.isfile(os.path.join(align_dir,
                                                   PATH_BAC120_USER_MSA.format(prefix=prefix))):
                        user_msa_file = os.path.join(align_dir,
                                                     PATH_BAC120_USER_MSA.format(prefix=prefix))
                    else:
                        user_msa_file = os.path.join(align_dir,
                                                     PATH_BAC120_USER_MSA.format(prefix=prefix) + '.gz')
                    summary_file = ClassifySummaryFileBAC120(out_dir, prefix)
                    red_dict_file = REDDictFileBAC120(out_dir, prefix)
                    disappearing_genomes_file = DisappearingGenomesFileBAC120(out_dir, prefix)
                    gplace_classify_file = GPlaceClassifyFileBAC120(out_dir, prefix)
                else:
                    raise GenomeMarkerSetUnknown('There was an error determining the marker set.')

                if (not os.path.exists(user_msa_file)) or (os.path.getsize(user_msa_file) < 30):
                    # file will not exist if there are no User genomes from a given domain
                    #
                    if marker_set_id == 'ar53':
                        # we still add the filtered genomes to the summary file
                        # add filtered genomes to the summary file
                        warning_counter = self.add_filtered_genomes_to_summary(align_dir, warning_counter, summary_file,
                                                                               marker_set_id, prefix)

                    # But if there is Unclassified genomes without domain,
                    # they still have to be written in the bac120 summary file:
                    elif marker_set_id == 'bac120':
                        # Add failed genomes from prodigal and genomes with no markers in the bac120 summary file
                        # This is an executive direction: failed prodigal and genomes with no markers are not bacterial or archaeal
                        # but they need to be included in one of the summary file
                        prodigal_failed_counter = self.add_failed_genomes_to_summary(align_dir, summary_file, prefix)
                        # we also add the filtered genomes to the summary file
                        # add filtered genomes to the summary file
                        warning_counter = self.add_filtered_genomes_to_summary(align_dir, warning_counter, summary_file,
                                                                               marker_set_id, prefix)

                    # we add all genomes classified with ANI
                    if skani_classified_user_genomes and marker_set_id in skani_classified_user_genomes:
                        list_summary_rows = skani_classified_user_genomes.get(marker_set_id)
                        for row in list_summary_rows:
                            # in some instance, when running the 3 classify steps independently, the genome might have been filtered out in the alignment step
                            # but its still present in the ani screening and have a % > 95 ( this can happen with partial genomes) so Tk would try to report it twice in
                            # the summary file, instead we report it as classify with ani, but with a warning from the alignment step
                            # skani should reduce the number of such cases
                            if row.gid in summary_file.rows:
                                row_to_update = summary_file.get_row(row.gid)
                                existing_warnings = row_to_update.warnings
                                if existing_warnings is not None and row.warnings:
                                    row.warnings.append(existing_warnings)
                                elif existing_warnings is not None:
                                    row.warnings = [existing_warnings]
                                if row.warnings:
                                    row.warnings = ';'.join(row.warnings)
                                summary_file.update_row(row)
                            else:
                                summary_file.add_row(row)

                    if summary_file.has_row():
                        warning_counter += self._add_skani_failed_warnings(summary_file)
                        summary_file.write()
                        output_files.setdefault(marker_set_id, []).append(summary_file.path)
                        # Symlink to the summary file from the root
                        if marker_set_id == 'ar53':
                            symlink_f(PATH_AR53_SUMMARY_OUT.format(prefix=prefix),
                                      os.path.join(out_dir, os.path.basename(PATH_AR53_SUMMARY_OUT.format(prefix=prefix))))
                        elif marker_set_id == 'bac120':
                            symlink_f(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix),
                                      os.path.join(out_dir, os.path.basename(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix))))
                        self._log_unclassified_failed_genomes(prodigal_failed_counter, genomes)


                    continue

                msa_dict = read_fasta(user_msa_file)

                # Read the translation table summary file (identify).
                tln_table_summary_file = TlnTableSummaryFile(align_dir, prefix)
                tln_table_summary_file.read()

                percent_multihit_dict = self.parser_marker_summary_file(marker_summary_fh)

                # run gplace to place bins in reference genome tree
                genomes_to_process = [seq_id for seq_id, _seq in read_seq(user_msa_file)]

                # if skani_classified_user_genomes has key marker_set_id, we
                # need to add those genomes to the summary file and remove those genomes to the list of genomes
                # to process with gplace
                list_summary_rows = []
                if skani_classified_user_genomes and marker_set_id in skani_classified_user_genomes and not process_classified_genomes:
                    list_summary_rows = skani_classified_user_genomes.get(marker_set_id)

                # De novo species (--de_novo_species): the genomes not assigned to a GTDB species are
                # clustered into new species. Only the representatives are placed in the reference tree,
                # the members get the taxonomy of their representative.
                sp_cluster, changing_reps_genomes, de_novo_members = {}, {}, set()
                if de_novo_clusters:
                    sp_cluster, changing_reps_genomes = de_novo_clusters
                if sp_cluster or changing_reps_genomes:
                    de_novo_all_reps.update(sp_cluster.keys())
                    de_novo_members = {gid for cluster in sp_cluster.values() for gid, _hit in cluster['members']}
                    # genomes moved out of their GTDB species are reported with their de novo species
                    list_summary_rows = [row for row in list_summary_rows if row.gid not in changing_reps_genomes]

                if list_summary_rows or de_novo_members:
                    for row in list_summary_rows:
                        row,warning_counter = self._add_warning_to_row(row,
                                                       msa_dict,
                                                       tln_table_summary_file.genomes,
                                                       percent_multihit_dict,
                                                       warning_counter)
                        summary_file.add_row(row)
                        if row.gid in genomes_to_process:
                            genomes_to_process.remove(row.gid)
                    genomes_to_process = [gid for gid in genomes_to_process if gid not in de_novo_members]

                    # if genomes are classified with pre-screen, they need to be removed from the user_msa_file
                    prescreened_msa_file_path = os.path.join(
                        out_dir, PATH_PRESCREEN_MSA.format(prefix=prefix, marker_set_id=marker_set_id))
                    #makes sure the path exists
                    make_sure_path_exists(os.path.dirname(prescreened_msa_file_path))

                    prescreened_msa_file = open(prescreened_msa_file_path, 'w')

                    for gid in genomes_to_process:
                        prescreened_msa_file.write('>{}\n{}\n'.format(gid, msa_dict.get(gid)))
                    prescreened_msa_file.close()
                    user_msa_file = prescreened_msa_file_path


                # Write the RED dictionary to disk (intermediate file).
                red_dict_file.write()

                # if the new user_msa_file is empty, we need to skip the rest of the loop
                if not os.path.exists(user_msa_file) or os.path.getsize(user_msa_file) < 30:
                    if sp_cluster or changing_reps_genomes:
                        warning_counter = self._add_de_novo_species_to_summary(
                            summary_file, sp_cluster, changing_reps_genomes, msa_dict,
                            tln_table_summary_file.genomes, percent_multihit_dict, bac_ar_diff, warning_counter,
                        marker_set_id)
                    # genomes filtered out by align, or failed in identify, are still reported
                    warning_counter = self.add_filtered_genomes_to_summary(align_dir, warning_counter, summary_file,
                                                                           marker_set_id, prefix)
                    if marker_set_id == 'bac120':
                        self.add_failed_genomes_to_summary(align_dir, summary_file, prefix)
                    if summary_file.has_row():
                        warning_counter += self._add_skani_failed_warnings(summary_file)
                        summary_file.write()
                        output_files.setdefault(marker_set_id, []).append(summary_file.path)
                        # Symlink to the summary file from the root
                        if marker_set_id == 'bac120':
                            symlink_f(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix),
                                      os.path.join(out_dir,
                                                   os.path.basename(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix))))
                        elif marker_set_id == 'ar53':
                            symlink_f(PATH_AR53_SUMMARY_OUT.format(prefix=prefix),
                                      os.path.join(out_dir, os.path.basename(PATH_AR53_SUMMARY_OUT.format(prefix=prefix))))
                    continue


                classify_tree = self.place_genomes(user_msa_file,
                                                   marker_set_id,
                                                   out_dir,
                                                   prefix,
                                                   gplace_max_memory)

                #genomes_to_process = [seq_id for seq_id, _seq in read_seq(user_msa_file)]

                # get taxonomic classification of each user genome
                debug_file = self._generate_summary_file(
                    marker_set_id, prefix, out_dir, debugopt)

                table_edges = None
                if self.use_jplace_table:
                    # RED, placement taxonomy and topology from the jplace table: the tog tree
                    # (classify_tree) is only written for the user
                    tree_to_process = None
                    table_edges = self._jplace_table_edges(marker_set_id, out_dir, user_msa_file)
                    for gid, edge in table_edges.items():
                        gplace_classify_file.add_genome(gid, standardise_taxonomy(edge.placement_taxonomy,
                                                                                  marker_set_id))
                    gplace_classify_file.write()
                    gplace_taxonomy_dict = gplace_classify_file.data
                else:
                    tree_to_process = self._assign_mrca_red(classify_tree, marker_set_id)
                    gplace_taxonomy_dict = self._get_gplace_taxonomy(gplace_classify_file,
                                                                       marker_set_id,
                                                                       user_msa_file,
                                                                       tree_to_process)

                disappearing_genomes = [seq_id for seq_id in genomes_to_process if seq_id not in gplace_taxonomy_dict]
                class_level_classification, classified_user_genomes, warning_counter = self._parse_tree(
                    tree_to_process, genomes, prefix, skani_classified_user_genomes, marker_set_id,
                    msa_dict, percent_multihit_dict,
                    genes, tln_table_summary_file.genomes,
                    bac_ar_diff, user_msa_file,
                    red_dict_file.data, summary_file,
                    gplace_taxonomy_dict, warning_counter, debug_file,
                    debugopt,
                    raw_skani_results, table_edges)
                # add filtered genomes to the summary file
                warning_counter = self.add_filtered_genomes_to_summary(align_dir,warning_counter, summary_file, marker_set_id, prefix)

                # Add failed genomes from prodigal and genomes with no markers in the bac120 summary file
                # This is a executive direction: failed prodigal and genomes with no markers are nit bacterial or archaeal
                # but they need to be included in one of the summary file
                if marker_set_id == 'bac120':
                    prodigal_failed_counter = self.add_failed_genomes_to_summary(align_dir, summary_file, prefix)
                    warning_counter = warning_counter + prodigal_failed_counter

                # Symlink to the summary file from the root
                if marker_set_id == 'bac120':
                    symlink_f(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix),
                              os.path.join(out_dir, os.path.basename(PATH_BAC120_SUMMARY_OUT.format(prefix=prefix))))
                elif marker_set_id == 'ar53':
                    symlink_f(PATH_AR53_SUMMARY_OUT.format(prefix=prefix),
                              os.path.join(out_dir, os.path.basename(PATH_AR53_SUMMARY_OUT.format(prefix=prefix))))
                else:
                    raise GenomeMarkerSetUnknown('There was an error determining the marker set.')

                if disappearing_genomes:
                    for disappearing_genome in disappearing_genomes:
                        disappearing_genomes_file.add_genome(disappearing_genome, 'N/A')

                if debugopt:
                    debug_file.close()

                # add the members of the de novo species clusters, with the taxonomy of their representative
                if sp_cluster or changing_reps_genomes:
                    warning_counter = self._add_de_novo_species_to_summary(
                        summary_file, sp_cluster, changing_reps_genomes, msa_dict,
                        tln_table_summary_file.genomes, percent_multihit_dict, bac_ar_diff, warning_counter,
                        marker_set_id)

                warning_counter = warning_counter + self._add_skani_failed_warnings(summary_file)

                if len(warning_counter) > 0:
                    sum_of_genomes =  len(set(genomes_to_process+prodigal_failed_counter))
                    if skani_classified_user_genomes and marker_set_id in skani_classified_user_genomes:
                        # lets flatting the skani_classified_user_genomes and get all the row_gid:
                        row_gids = [row.gid for row in skani_classified_user_genomes.get(marker_set_id)]
                        sum_of_genomes= len(set(genomes_to_process+prodigal_failed_counter+row_gids))
                    self.logger.warning(f"{len(set(warning_counter))} of {sum_of_genomes} "
                                        f"genome{'' if len(set(warning_counter))==1 else 's'}"
                                        f" ha{'s' if len(set(warning_counter))==1 else 've'} a warning (see summary file).")

                # Write the summary file to disk.
                if disappearing_genomes_file.data:
                    disappearing_genomes_file.write()
                    output_files.setdefault(marker_set_id, []).append(disappearing_genomes_file.path)
                summary_file.write()
                output_files.setdefault(marker_set_id, []).append(summary_file.path)
            missing_reps = de_novo_all_reps - self.de_novo_reps_written
            if missing_reps:
                self.logger.warning(f'{len(missing_reps)} de novo representative(s) have not been classified '
                                    f'(e.g. {sorted(missing_reps)[0]}); the members of their clusters are not in '
                                    f'the summary files.')
        elif all_failed_prodigal:
            for marker_set_id in ('ar53', 'bac120'):
                prodigal_failed_counter = []
                if marker_set_id == 'ar53':
                    summary_file = ClassifySummaryFileAR53(out_dir, prefix)
                else:
                    summary_file = ClassifySummaryFileBAC120(out_dir, prefix)
                    # Add failed genomes from prodigal and genomes with no markers in the bac120 summary file
                    # This is an executive direction: failed prodigal and genomes with no markers are not bacterial or archaeal
                    # but they need to be included in one of the summary file
                    prodigal_failed_counter = self.add_failed_genomes_to_summary(align_dir, summary_file, prefix)

                # genomes classified by the ANI screen (added last: their row wins over a failed one)
                for row in skani_classified_user_genomes.get(marker_set_id, []):
                    summary_file.add_row(row)

                if summary_file.has_row():
                    self._add_skani_failed_warnings(summary_file)
                    summary_file.write()
                    output_files.setdefault(marker_set_id, []).append(summary_file.path)
                    # Symlink to the summary file from the root
                    path_summary = PATH_BAC120_SUMMARY_OUT if marker_set_id == 'bac120' else PATH_AR53_SUMMARY_OUT
                    symlink_f(path_summary.format(prefix=prefix),
                              os.path.join(out_dir, os.path.basename(path_summary.format(prefix=prefix))))
                    if prodigal_failed_counter:
                        self._log_unclassified_failed_genomes(prodigal_failed_counter, genomes)


        return output_files

    def _run_de_novo_species(self, de_novo_species_file, genomes, skani_classified_user_genomes,
                             raw_skani_results, out_dir, prefix):
        """Cluster all genomes into de novo species (classify --de_novo_species), with the same
        code as classify_wf (GenomeClustering.run).

        skani_classified_user_genomes are the genomes assigned to a GTDB species by the ANI screen
        (re-checked against the new representatives), raw_skani_results the hits of the others.
        Returns ((sp_cluster, changing_reps_genomes), clusters file).
        """
        gtdb_assignment = GenomeClustering.gtdb_assignment_from_rows(
            [row for rows in skani_classified_user_genomes.values() for row in rows])

        self.logger.info(f'De novo species clustering of {len(genomes):,} genomes.')
        clustering = GenomeClustering(de_novo_species_file, genomes, self.gtdb_radii, out_dir, prefix,
                                      cpus=self.cpus, af_threshold=self.af_threshold)
        clustering.parse(clustering.exclude_skani_failed(genomes.keys(), getattr(self, 'skani_failed_genomes', set())))
        de_novo_file = os.path.join(out_dir, PATH_DE_NOVO_SPECIES.format(prefix=prefix))
        sp_cluster, _gtdb_members, changing_reps_genomes = clustering.run(gtdb_assignment, raw_skani_results,
                                                                           de_novo_file)
        return (sp_cluster, changing_reps_genomes), de_novo_file

    def _add_de_novo_species_to_summary(self, summary_file, sp_cluster, changing_reps_genomes, msa_dict,
                                        trans_table_dict, percent_multihit_dict, bac_ar_diff, warning_counter,
                                        marker_set_id):
        """Add the de novo species clusters of this domain to the summary file.

        - a representative classified in this domain keeps its classification, with the de novo
          species name if it has no species; its members get the same classification;
        - a representative moved out of a GTDB species but not placed (e.g. it failed the alignment)
          gets the genus of that GTDB species (ANI >= 95%) and the de novo species name;
        - a genome moved out of a GTDB species with no new species, and not placed, gets the genus
          of that GTDB species.
        Clusters whose representative belongs to the other domain are skipped.
        """
        rep_note = 'Selected to be representative genome for the species cluster'
        for rep_id, cluster in sorted(sp_cluster.items(), key=lambda x: x[1]['increment']):
            species_name = GenomeClustering.species_name(cluster)
            if rep_id in summary_file.rows:
                rep_row = summary_file.get_row(rep_id)
                if rep_row.classification and rep_row.classification.endswith('s__'):
                    rep_row.classification = rep_row.classification[:-3] + species_name
                notes = rep_row.note.split(';') if rep_row.note else []
                notes.append(rep_note)
                rep_row.note = ';'.join(notes)
            elif rep_id in changing_reps_genomes and rep_id not in self.de_novo_reps_written and \
                    self._gtdb_domain(changing_reps_genomes[rep_id][0]) == marker_set_id:
                previous_rep = changing_reps_genomes[rep_id][0]
                rep_row = ClassifySummaryFileRow()
                rep_row.gid = rep_id
                taxonomy = self.gtdb_taxonomy.get(add_ncbi_prefix(previous_rep))
                rep_row.classification = ';'.join(list(taxonomy[:6]) + [species_name])
                rep_row.classification_method = 'dereplication_ani'
                rep_row.note = f'{rep_note};Genus from ANI to GTDB representative {previous_rep}'
                rep_row.warnings = self._domain_warning(rep_id, bac_ar_diff)
                rep_row, warning_counter = self._add_warning_to_row(rep_row, msa_dict, trans_table_dict,
                                                                    percent_multihit_dict, warning_counter)
                summary_file.add_row(rep_row)
            else:
                # representative of the other domain, or not classified (reported after the last domain)
                continue
            self.de_novo_reps_written.add(rep_id)

            for gid, hit in cluster['members']:
                row = ClassifySummaryFileRow()
                row.gid = gid
                row.classification = rep_row.classification
                row.classification_method = 'dereplication_ani'
                notes = [f"Represented by genome {rep_id} (ANI:{round(hit['ani'], 2)}%,AF:{round(hit['af'], 3)})"]
                if gid in changing_reps_genomes:
                    notes.append(f'Previously assigned to GTDB representative {changing_reps_genomes[gid][0]} '
                                 f'by the ANI screen')
                row.note = ';'.join(notes)
                row.warnings = self._domain_warning(gid, bac_ar_diff)
                row, warning_counter = self._add_warning_to_row(row, msa_dict, trans_table_dict,
                                                                percent_multihit_dict, warning_counter)
                summary_file.add_row(row)

        # genomes moved out of their GTDB species without a new species, and not placed
        for gid, (previous_rep, new_rep) in sorted(changing_reps_genomes.items()):
            if new_rep is not None or gid in summary_file.rows or \
                    self._gtdb_domain(previous_rep) != marker_set_id:
                continue
            row = ClassifySummaryFileRow()
            row.gid = gid
            taxonomy = self.gtdb_taxonomy.get(add_ncbi_prefix(previous_rep))
            row.classification = ';'.join(list(taxonomy[:6]) + ['s__'])
            row.classification_method = 'dereplication_ani'
            row.note = (f'Outside the radius of its closest representative;'
                        f'Genus from ANI to GTDB representative {previous_rep}')
            row.warnings = self._domain_warning(gid, bac_ar_diff)
            row, warning_counter = self._add_warning_to_row(row, msa_dict, trans_table_dict,
                                                            percent_multihit_dict, warning_counter)
            summary_file.add_row(row)
        return warning_counter

    def _gtdb_domain(self, gtdb_rep):
        """Marker set of a GTDB representative, from its taxonomy."""
        taxonomy = self.gtdb_taxonomy.get(add_ncbi_prefix(gtdb_rep))
        return 'ar53' if taxonomy and taxonomy[0] == 'd__Archaea' else 'bac120'

    @staticmethod
    def _domain_warning(gid, bac_ar_diff):
        if gid in bac_ar_diff:
            return ['Genome domain questionable ( {}% Bacterial, {}% Archaeal)'.format(
                bac_ar_diff.get(gid).get('bac120'),
                bac_ar_diff.get(gid).get('ar53'))]
        return None

    def _add_warning_to_row(self,row,msa_dict,
                            trans_table_dict,
                            percent_multihit_dict,
                            warning_counter):

        if row.gid in msa_dict:
            row.msa_percent = aa_percent_msa(msa_dict.get(row.gid))
            row.tln_table = trans_table_dict.get(row.gid)

        warnings = row.warnings
        if row.gid in percent_multihit_dict:
            if warnings is not None:
                warnings.append('Genome has more than {}% of markers with multiple hits'.format(
                    percent_multihit_dict.get(row.gid)))
            else:
                warnings = ['Genome has more than {}% of markers with multiple hits'.format(
                    percent_multihit_dict.get(row.gid))]
        if warnings:
            row.warnings = ';'.join(set(warnings))
            warning_counter.append(row.gid)

        return row,warning_counter

    def _generate_summary_file(self, marker_set_id, prefix, out_dir, debugopt=None):
        debug_file = None

        if debugopt:
            debug_file = open(os.path.join(
                out_dir, prefix + '.{}.debug_file.tsv'.format(marker_set_id)), 'w')
            debug_file.write(
                "User genome\tRed value\tHigher rank\tHigher value\tLower rank\tLower value\tcase\tclosest_rank\ttool\n")
        return debug_file

    @staticmethod
    def _get_gplace_reference(tree, reference_ids):
        """

        Parameters
        ----------
        tree : dendropy.Tree
            The input tree.

        reference_ids : frozenset
            A set containing the reference ID labels.

        Returns
        -------

        """
        """For each user genome, we select the first parent node with a label.
        If, while going up the tree, we find a node with only one reference
        genome, we select this reference genome as leaf_reference.
        """
        # instead of doing the traversal for each leaf node,
        # we can do it for each internal node and assign the leaf reference genome to all the leaf nodes under this internal node,
        # this way we avoid doing the same traversal multiple times for leaf nodes that are under the same internal node
        for node in tree.postorder_node_iter():
            node.reference_count = 0
            node.leaf_reference = None

            if node.is_leaf():
                temp_label = node.taxon.label.replace("'", '')
                if temp_label in reference_ids:
                    node.leaf_reference = node
                    node.reference_count = 1
            else:
                for child in node.child_node_iter():
                    node.reference_count += child.reference_count
                    if child.reference_count == 1:
                        # this field may be overwritten multiple times if there are multiple child nodes with one reference genome,
                        # but this is not a problem because we will set leaf_reference to None if reference_count is more than 1
                        node.leaf_reference = child.leaf_reference

                if node.reference_count > 1:
                    node.leaf_reference = None


        qry_nodes = {leaf: {"gplace_g":None} for leaf in tree.leaf_node_iter(filter_fn=lambda x: x.taxon.label not in reference_ids)}
        for leaf_node in tqdm_log(qry_nodes.keys(), unit='genome'):
            # Traverse up to find the first labelled parent node.
            par_node = leaf_node.parent_node
            found_ref = None

            while par_node is not None:
                if par_node.reference_count == 1:
                    found_ref = par_node.leaf_reference
                    break
                elif par_node.reference_count > 1:
                    break

                par_node = par_node.parent_node

            if found_ref:
                qry_nodes[leaf_node]['gplace_g'] = found_ref

        # {user genome: {"gplace_g": label of the single reference genome below it, or None}}
        return {leaf_node.taxon.label: {"gplace_g": info["gplace_g"].taxon.label if info["gplace_g"] else None}
                for leaf_node, info in qry_nodes.items()}

    def _tree_edges(self, tree, user_msa_file, classified_user_genomes, tt):
        """Edge views (TreeEdge) of the genomes left to classify by RED, read from the tog tree."""
        user_genome_ids = set(read_fasta(user_msa_file).keys())
        user_genome_ids = user_genome_ids.difference(set(classified_user_genomes.keys()))
        return {leaf.taxon.label: TreeEdge(self, leaf, tt)
                for leaf in tree.leaf_node_iter(filter_fn=lambda x: x.taxon.label in user_genome_ids)}

    def _classify_red_topology(self, edges, msa_dict, percent_multihit_dict, trans_table_dict, bac_ar_diff,
                               red_dict,warning_counter, summary_file, gplace_taxonomy_dict, debug_file, debugopt,
                               unclassified_user_genomes):
        """edges: {genome: edge view} (TreeEdge from the tog tree, or TableEdge from the jplace
        table): the RED and topology rules below only read the genome's RED and the edge it
        is placed on."""
        class_level_classification = dict()
        for gid, edge in edges.items():

            current_rel_list = edge.red

            # is the node represent multiple ranks, we select the lowest one
            # i.e. if node is p__A;c__B;o__C we pick o__
            parent_taxon = edge.parent_taxon
            parent_rank = parent_taxon.split(";")[-1][0:3]
            parent_rel_dist = edge.parent_red

            debug_info = [gid, parent_rank, parent_rel_dist, '', '', '', '']

            child_taxons = []
            closest_rank = None
            detection = "taxonomic novelty determined using RED"
            # if the genome is not placed between the genus and
            # specie ranks
            if parent_rank != 'g__':
                # we select the child rank (if parent_rank = 'c__'
                # child rank will be 'o__)'
                child_rk = self.order_rank[self.order_rank.index(parent_rank) + 1]

                # if all reference genomes under the current node have one name for the child rank
                if edge.unique_name(child_rk) is not None:
                    # first node labelled with the child rank below the current node
                    child_taxon, child_rel_dist = edge.child_taxon(child_rk)
                    if child_taxon is not None:
                        child_taxons = child_taxon.split(";")
                else:
                    # case 2a and 2b
                    closest_rank = parent_rank
                    detection = "taxonomic classification fully defined by topology"
            else:
                # case 1a
                closest_rank = parent_rank
                detection = "taxonomic classification fully defined by topology"

            # case 1b
            if len(child_taxons) == 0 and closest_rank is None:
                if edge.n_refs() != 1:
                    # sub-rank = child rank of all reference genomes below
                    if edge.unique_name(child_rk) is not None:
                        raise GTDBTkExit(f'There should be only one leaf ({gid}): {edge.n_refs()} reference '
                                         f'leaves, all in {edge.unique_name(child_rk)}')
                    else:
                        closest_rank = parent_rank
                        detection = "taxonomic classification fully defined by topology"
                list_leaf_ranks = self.gtdb_taxonomy.get(edge.first_ref())[
                                  self.order_rank.index(child_rk):-1]  # We remove the species name
                for leaf_taxon in reversed(list_leaf_ranks):
                    if leaf_taxon == list_leaf_ranks[0]:
                        if abs(current_rel_list - red_dict.get(leaf_taxon[:3])) < abs(
                                current_rel_list - red_dict.get(parent_rank)):
                            closest_rank = leaf_taxon[:3]
                            debug_info[3] = leaf_taxon
                            debug_info[5] = 'case 1b - III'
                            break
                    else:
                        pchildrank = list_leaf_ranks[list_leaf_ranks.index(leaf_taxon) - 1]
                        if abs(current_rel_list - red_dict.get(leaf_taxon[:3])) < abs(
                                current_rel_list - red_dict.get(pchildrank[:3])):
                            closest_rank = leaf_taxon[:3]
                            debug_info[1] = pchildrank
                            debug_info[2] = 1.0
                            debug_info[3] = leaf_taxon
                            debug_info[5] = 'case 1b - II'
                            break
                if closest_rank is None:
                    closest_rank = parent_rank
                    debug_info[3] = list_leaf_ranks[0]
                    debug_info[5] = 'case 1b - IV'

            # if there is multiple ranks on the child node (i.e genome between p__Nitrospirae and c__Nitrospiria;o__Nitrospirales;f__Nitropiraceae)
            # we loop through the list of rank from f_ to c_ rank
            for child_taxon in reversed(child_taxons):
                # if lower rank is c__Nitropiria
                if child_taxon == child_taxons[0]:
                    if (abs(current_rel_list - red_dict.get(child_taxon[:3])) < abs(
                            child_rel_dist - red_dict.get(child_taxon[:3])) and
                            abs(current_rel_list - red_dict.get(child_taxon[:3])) < abs(
                                current_rel_list - red_dict.get(parent_rank))):
                        debug_info[3] = ';'.join(child_taxons)
                        debug_info[4] = child_rel_dist
                        debug_info[5] = 'case 3b - II'
                        closest_rank = child_taxon[:3]
                    elif closest_rank is None:
                        closest_rank = parent_rank
                        debug_info[3] = ';'.join(child_taxons)
                        debug_info[4] = child_rel_dist
                        debug_info[5] = 'case 3b - III'
                else:
                    pchildrank = child_taxons[child_taxons.index(
                        child_taxon) - 1]
                    if (abs(current_rel_list - red_dict.get(child_taxon[:3])) < abs(
                            current_rel_list - red_dict.get(pchildrank[:3])) and
                            abs(current_rel_list - red_dict.get(child_taxon[:3])) < abs(
                                child_rel_dist - red_dict.get(child_taxon[:3]))):
                        closest_rank = child_taxon
                        debug_info[3] = ';'.join(child_taxons)
                        debug_info[4] = child_rel_dist
                        debug_info[5] = 'case 3b - I'
                        break

            # case 1b
            if closest_rank is None:
                raise Exception('closest rank is None')

            debug_info[6] = closest_rank

            red_taxonomy = edge.redtax(closest_rank)
            notes = []
            warnings = []

            standardised_red_tax= standardise_taxonomy(';'.join(red_taxonomy))

            class_level_classification[gid] = standardised_red_tax



            del debug_info[0]
            summary_row = ClassifySummaryFileRow()
            if gid in unclassified_user_genomes:
                summary_row = unclassified_user_genomes.get(gid)
                if summary_row.note == '':
                    summary_row.note = None
            summary_row.gid = gid
            summary_row.classification = standardise_taxonomy(';'.join(red_taxonomy))
            summary_row.placement_tax = gplace_taxonomy_dict.get(gid)
            if summary_row.classification_method is None:
                summary_row.classification_method = detection
            summary_row.msa_percent = aa_percent_msa(msa_dict.get(summary_row.gid))
            summary_row.tln_table = trans_table_dict.get(summary_row.gid)
            summary_row.red_value = current_rel_list

            if summary_row.gid in percent_multihit_dict:
                warnings.append('Genome has more than {}% of markers with multiple hits'.format(
                    percent_multihit_dict.get(summary_row.gid)))
            if summary_row.gid in bac_ar_diff:
                warnings.append('Genome domain questionable ( {}% Bacterial, {}% Archaeal)'.format(
                    bac_ar_diff.get(summary_row.gid).get('bac120'),
                    bac_ar_diff.get(summary_row.gid).get('ar53')))

            if len(warnings) > 0:
                if summary_row.warnings is not None:
                    warnings.extend(summary_row.warnings.split(';'))
                summary_row.warnings = ';'.join(set(warnings))
                warning_counter.append(summary_row.gid)
            if len(notes) > 0:
                if summary_row.note is not None:
                    notes.extend(summary_row.note.split(';'))
                summary_row.note = ';'.join(set(notes))
            summary_file.add_row(summary_row)

            if debugopt:
                debug_file.write('{0}\t{1}\t{2}\t{3}\n'.format(
                    gid, current_rel_list, '\t'.join(str(x) for x in debug_info), detection))


        return class_level_classification,warning_counter

    def _parse_tree(self, tree, genomes, prefix,skani_classified_user_genomes,marker_set_id, msa_dict, percent_multihit_dict,genes,
                    trans_table_dict, bac_ar_diff,user_msa_file, red_dict, summary_file, gplace_taxonomy_dict,
                    warning_counter,debug_file, debugopt,all_skani_results=None, table_edges=None):
        """table_edges: {genome: TableEdge} to classify from the jplace table instead of the tree."""
        # Genomes can be classified by using skani or RED values
        # We go through all leaves of the tree. if the leaf is a user
        # genome we take its parent node and look at all the leaves
        # for this node.

        # Persist descendant information for efficient traversal.
        tt = TreeTraversal()

        self.logger.log(CONFIG.LOG_TASK, 'Traversing tree to determine classification method.')
        run_ANI = False if genes else True

        if table_edges is None:
            qury_nodes = self._get_gplace_reference(tree, self.reference_ids)
        else:
            qury_nodes = {gid: {"gplace_g": edge.single_ref()} for gid, edge in table_edges.items()}

        #DEBUG: Skip skani step
        #run_ANI = False

        # we run a skani comparison for each user genomes against the full skani database as we only have
        # a sketch of the database now

        #import IPython; IPython.embed()
        classified_user_genomes, unclassified_user_genomes,warning_counter = self._sort_skani_results(
            qury_nodes, gplace_taxonomy_dict, skani_classified_user_genomes,marker_set_id, msa_dict, percent_multihit_dict,
            trans_table_dict, bac_ar_diff,warning_counter, summary_file,all_skani_results)
        #if not prescreening:
        if not genes:
            self.logger.info(f'{len(classified_user_genomes):,} genome(s) have '
                             f'been classified using skani and gplace.')
        else:
            self.logger.info('ANI classification has been skipped (--genes option used).')


        if table_edges is None:
            edges = self._tree_edges(tree, user_msa_file, classified_user_genomes, tt)
        else:
            user_genome_ids = set(read_fasta(user_msa_file).keys()).difference(classified_user_genomes)
            edges = {gid: edge for gid, edge in table_edges.items() if gid in user_genome_ids}
        class_level_classification,warning_counter = self._classify_red_topology(edges, msa_dict, percent_multihit_dict,
                                                                 trans_table_dict, bac_ar_diff,
                                                                 red_dict,warning_counter, summary_file,
                                                                 gplace_taxonomy_dict,
                                                                 debug_file, debugopt,
                                                                 unclassified_user_genomes)

        return class_level_classification,classified_user_genomes,warning_counter

    def _assign_mrca_red(self, input_tree, marker_set_id):
        """Parse the gplace tree and write the partial taxonomy for each user genome based on their placements

        Parameters
        ----------
        input_tree : gplace tree
        marker_set_id : bacterial or archeal id (bac120 or ar53)

        Returns
        -------
        tree: gplace tree with RED value added to nodes of interest

        """

        self.logger.info('Calculating RED values based on reference tree.')
        tree = dendropy.Tree.get_from_path(input_tree,
                                           schema='newick',
                                           rooting='force-rooted',
                                           preserve_underscores=True)

        # Persist descendant information for efficient traversal.
        tt = TreeTraversal()

        red_file = CONFIG.MRCA_RED_BAC120
        if marker_set_id == 'ar53':
            red_file = CONFIG.MRCA_RED_AR53

        # create map from leave labels to tree nodes
        leaf_node_map = {}
        for leaf in tree.leaf_node_iter():
            leaf_node_map[leaf.taxon.label] = leaf

        # parse RED file and associate reference RED value to reference node in
        # the tree
        reference_nodes = set()
        with open(red_file) as rf:
            for line in rf:
                label_ids, red_value = line.strip().split('\t')
                labels = label_ids.split('|')
                if len(labels) == 2:
                    taxa = [leaf_node_map[label].taxon for label in labels]
                    node = tree.mrca(taxa=taxa)
                elif len(labels) == 1:
                    node = leaf_node_map[labels[0]]

                node.rel_dist = float(red_value)
                reference_nodes.add(node)

        # For all leaf nodes that are not reference genomes
        # We only give RED value to added nodes placed on a reference edge ( between a reference parent and a reference child)
        # The new red value for the gplace node =
        # RED_parent + (RED_child -RED_parent) * ( (gplace_disttoroot - parent_disttoroot) / (child_disttoroot - parent_disttoroot) )

        count = 0
        for nd in tree.leaf_nodes():
            if nd not in reference_nodes:
                nd.rel_dist = 1.0
                gplace_node = nd
                gplace_parent_node = gplace_node.parent_node

                while not bool(tt.get_leaf_nodes(gplace_node) & reference_nodes):
                    gplace_node = gplace_parent_node
                    gplace_parent_node = gplace_node.parent_node

                # perform level-order tree search to find first child
                # node that is part of the reference set
                for child in gplace_node.levelorder_iter():
                    if child in reference_nodes:
                        child_node = child
                        break

                # find first parent node that is part of the reference set
                while not gplace_parent_node in reference_nodes:
                    gplace_parent_node = gplace_parent_node.parent_node

                # we go up the tree until we reach gplace_parent_node
                current_node = child_node.parent_node

                edge_length = max(child_node.edge_length,1e-9)
                # This will avoid a division by zero if gplace place the genome with a branch length of 0
                # Rare but it happens
                on_gplace_branch = False
                gplace_edge_length = 0

                while current_node != gplace_parent_node:
                    if on_gplace_branch or current_node == gplace_node:
                        on_gplace_branch = True
                        gplace_edge_length += current_node.edge_length
                    edge_length += current_node.edge_length
                    current_node = current_node.parent_node

                ratio = gplace_edge_length / edge_length

                branch_rel_dist = child_node.rel_dist - gplace_parent_node.rel_dist
                branch_rel_dist = gplace_parent_node.rel_dist + branch_rel_dist * ratio

                gplace_node.rel_dist = branch_rel_dist

        return tree

    def _get_gplace_taxonomy(self, gplace_classify_file, marker_set_id, user_msa_file, tree):
        """Parse the gplace tree and write the partial taxonomy for each user genome based on their placements

        Parameters
        ----------
        gplace_classify_file : output file object to write
        marker_set_id : bacterial or archaeal id (bac120 or ar53)
        user_msa_file : msa file listing all user genomes for a certain domain
        tree : gplace tree including the user genomes

        Returns
        -------
        dictionary[genome_label]=gplace_taxonomy

        """

        # We get the gplace taxonomy for comparison
        user_genome_ids = set(read_fasta(user_msa_file).keys())
        for leaf in tree.leaf_node_iter():
            if leaf.taxon.label in user_genome_ids:
                taxa = []
                cur_node = leaf
                while cur_node.parent_node:
                    _support, taxon, _aux_info = parse_label(cur_node.label)
                    if taxon:
                        for t in taxon.split(';')[::-1]:
                            taxa.append(t.strip())
                    cur_node = cur_node.parent_node
                taxa_str = ';'.join(taxa[::-1])
                gplace_classify_file.add_genome(leaf.taxon.label,
                                                 standardise_taxonomy(taxa_str, marker_set_id))
        gplace_classify_file.write()

        return gplace_classify_file.data

    def add_filtered_genomes_to_summary(self, align_dir,warning_counter, summary_file, marker_set_id,prefix):
        if marker_set_id == 'bac120':
            filtered_file = os.path.join(align_dir,PATH_BAC120_FILTERED_GENOMES.format(prefix=prefix))
            domain = 'Bacteria'
        else:
            filtered_file = os.path.join(align_dir,PATH_AR53_FILTERED_GENOMES.format(prefix=prefix))
            domain = 'Archaea'
        # if file exists:
        if os.path.exists(filtered_file):
            with open(filtered_file) as fin:
                for line in fin:
                    infos = line.strip().split('\t')
                    # in some instance, when running the 3 classify steps independently, the genome might have been filtered out in the alignment step
                    # but its still present in the ani screening and have a % > 95 ( this can happen with partial genomes) so Tk would try to report it twice in
                    # the summary file, instead we report it as classified with ani, but with a warning from the alignment step
                    # skani should reduce the number of such cases
                    if infos[0] in summary_file.rows:
                        row_to_update = summary_file.rows[infos[0]]
                        # extra check
                        if row_to_update.classification_method == 'ani_screen':
                            existing_warnings = row_to_update.warnings
                            if existing_warnings is not None:
                                row_to_update.warnings = existing_warnings + ';' + infos[1]
                            else:
                                row_to_update.warnings = infos[1]
                                warning_counter.append(infos[0])
                    else:
                        summary_row = ClassifySummaryFileRow()
                        summary_row.gid = infos[0]
                        summary_row.classification = f'Unclassified {domain}'
                        summary_row.warnings = infos[1]
                        summary_file.add_row(summary_row)
                        warning_counter.append(infos[0])

        return warning_counter

    def _add_skani_failed_warnings(self, summary_file):
        """Add SKANI_UNREADABLE_WARNING to the summary rows of the genomes skani could not read
        (self.skani_failed_genomes): they were classified without ANI. Returns their ids."""
        gids = []
        for gid in sorted(getattr(self, 'skani_failed_genomes', set())):
            if gid not in summary_file.rows:
                continue
            row = summary_file.get_row(gid)
            if isinstance(row.warnings, list):
                warnings = row.warnings
            else:
                warnings = row.warnings.split(';') if row.warnings else []
            if SKANI_UNREADABLE_WARNING not in warnings:
                row.warnings = ';'.join(warnings + [SKANI_UNREADABLE_WARNING])
            gids.append(gid)
        return gids

    def add_failed_genomes_to_summary(self, align_dir, summary_file, prefix):
        warning_counter = []
        prodigal_failed_file = os.path.join(align_dir, PATH_FAILS.format(prefix=prefix))
        align_failed_file = os.path.join(align_dir, PATH_FAILED_ALIGN_GENOMES.format(prefix=prefix))
        for failfile in (prodigal_failed_file, align_failed_file):
            if os.path.exists(failfile):
                with open(failfile) as pff:
                    for line in pff:
                        infos = line.strip().split('\t')
                        summary_row = ClassifySummaryFileRow()
                        summary_row.gid = infos[0]
                        summary_row.classification = f'Unclassified'
                        summary_row.warnings = infos[1]
                        summary_file.add_row(summary_row)
                        warning_counter.append(infos[0])
        return warning_counter

    def _log_unclassified_failed_genomes(self, failed_gids, genomes):
        """Warn how many genomes were labelled 'Unclassified' because prodigal or the alignment failed.

        failed_gids is the list returned by add_failed_genomes_to_summary.
        """
        n_failed = len(set(failed_gids))
        if n_failed > 0:
            self.logger.warning(f"{n_failed} of {len(genomes)} "
                                f"genome{'' if n_failed == 1 else 's'} "
                                f"ha{'s' if n_failed == 1 else 've'} been labeled as 'Unclassified'.")

    @property
    def canonical_taxonomy(self):
        """GTDB taxonomy keyed by canonical genome id, built once on first use (see formatnote)."""
        cached = self.__dict__.get('_canonical_taxonomy')
        if cached is None:
            cached = {canonical_gid(k): v for k, v in self.gtdb_taxonomy.items()}
            self._canonical_taxonomy = cached
        return cached

    @staticmethod
    def formatnote(sorted_dict, canonical_taxonomy, species_radius, labels, top_n=50):
        """Format the note field by concatenating all information in a sorted dictionary.

        sorted_dict is expected closest-first (ANI desc), so the first `top_n`
        kept entries are the top_n closest references. Pass top_n=None for no cap.

        canonical_taxonomy must be keyed by canonical genome id (e.g. G005435135):
        Classify.canonical_taxonomy, or Taxonomy().read(..., canonical_ids=True).
        It used to be re-keyed here on every call (~700k entries, ~0.5-1 s per genome).
        """
        note_list = []
        for element in sorted_dict:
            if element[0] not in labels:
                note_str = "{}, {}, {}, {}, {}".format(element[0],
                                                       canonical_taxonomy[canonical_gid(element[0])][6],
                                                       species_radius.get(
                                                           element[0]),
                                                       round(
                                                           element[1].get('ani'), 2),
                                                       round(element[1].get('af'), 3))
                note_list.append(note_str)
                if top_n is not None and len(note_list) >= top_n:
                    break
        return note_list


    def _sort_skani_results_pre_gplace(self,skani_results,bac_ar_diff):
        """ When run skani on all genomes before using gplace, we need to sort those results and store them for
        a later use

        Parameters
        ----------
        skani_results : dictionary listing the skani ANI for each user genomes against the potential genomes

        """
        classified_user_genomes = {}

        # sort the dictionary by ani then af
        for gid in skani_results.keys():
            thresh_results = [(ref_gid, hit) for (ref_gid, hit) in skani_results[gid].items() if \
                              hit['af'] >= self.af_threshold]
            closest = sorted(thresh_results, key=lambda x: (-x[1]['ani'], -x[1]['af']))
            if len(closest) > 0:
                set_to_closest_rep = False
                closest_rep,closet_rep_infos = closest[0]
                if closet_rep_infos['ani'] >= self.gtdb_radii.get_rep_ani(canonical_gid(closest_rep)):
                    set_to_closest_rep = True
                    # remove the closest rep from the list
                    trimmed_closest = closest[1:]
                    other_ref = None
                    summary_row = ClassifySummaryFileRow()
                    summary_row.gid = gid
                    summary_row.classification_method = 'ani_screen'

                    if len(trimmed_closest) > 0:
                        other_ref = '; '.join(self.formatnote(
                            closest,self.canonical_taxonomy,self.species_radius, [closest_rep]))
                        summary_row.other_related_refs = other_ref
                    summary_row.note = 'classification based on ANI only'

                    skani_matching_reference = closest_rep
                    current_ani = skani_results.get(gid).get(
                        skani_matching_reference).get('ani')
                    current_af = skani_results.get(gid).get(
                        skani_matching_reference).get('af')

                    summary_row.closest_genome_ref = skani_matching_reference
                    summary_row.closest_genome_ref_radius = str(
                        self.species_radius.get(skani_matching_reference))
                    summary_row.closest_genome_tax = ";".join(self.gtdb_taxonomy.get(
                        add_ncbi_prefix(skani_matching_reference)))
                    summary_row.closest_genome_ani = round(current_ani, 2)
                    summary_row.closest_genome_af = round(current_af, 3)
                    taxa_str = ";".join(self.gtdb_taxonomy.get(
                        add_ncbi_prefix(skani_matching_reference)))
                    summary_row.classification = standardise_taxonomy(
                        taxa_str)

                    warnings = []
                    if gid in bac_ar_diff:
                        warnings.append('Genome domain questionable ( {}% Bacterial, {}% Archaeal)'.format(
                            bac_ar_diff.get(gid).get('bac120'),
                            bac_ar_diff.get(gid).get('ar53')))

                    if len(warnings) > 0:
                        summary_row.warnings = warnings

                    if (taxa_str.split(';')[0]).split('__')[1] == 'Bacteria':
                        domain = 'bac120'
                    else:
                        domain = 'ar53'
                    classified_user_genomes.setdefault(domain, []).append(summary_row)

        return classified_user_genomes

    @staticmethod
    def parse_related_refs(ref_string):
        """
        Parses string: "GCF_123, s__Name, 95.0, 87.5, 0.5; GCF_456, ..."
        Returns: {'GCF_123': {'ani': 87.5, 'af': 0.5}, ...}
        """
        if not ref_string or ref_string == 'None':
            return {}

        lookup = {}
        for ref_entry in ref_string.split(';'):
            parts = [p.strip() for p in ref_entry.split(',')]
            # Expecting at least 5 parts: ID, Species, Radius, ANI, AF
            if len(parts) >= 5:
                r_id = parts[0]
                try:
                    r_ani = float(parts[3])
                    r_af = float(parts[4])
                    lookup[r_id] = {'ani': r_ani, 'af': r_af}
                except ValueError:
                    continue
        return lookup

    def filter_related_refs_string(self,ref_string, genome_id):
        """
        Removes the entry starting with `genome_id` from the semicolon-separated string.
        Returns: Cleaned string or None if empty.
        """
        if not ref_string or ref_string == 'None':
            return None

        kept_refs = []
        for ref_entry in ref_string.split(';'):
            ref_entry = ref_entry.strip()
            parts = [p.strip() for p in ref_entry.split(',')]

            # Check if the ID (first part) matches the one we want to remove
            if len(parts) > 0 and parts[0] != genome_id:
                kept_refs.append(ref_entry)

        if not kept_refs:
            return None

        return '; '.join(kept_refs)

    def _parse_genome_warnings(self, gid, percent_multihit_dict, bac_ar_diff):
        """
        Find if a specific genomes has any warning to report.

        Returns:
            list: A list of warning strings.
        """
        warnings = []
        if gid in percent_multihit_dict:
            warnings.append(
                f'Genome has more than {percent_multihit_dict.get(gid)}% of markers with multiple hits'
            )

        if gid in bac_ar_diff:
            bac_perc = bac_ar_diff.get(gid).get('bac120')
            arc_perc = bac_ar_diff.get(gid).get('ar53')
            warnings.append(
                f'Genome domain questionable ( {bac_perc}% Bacterial, {arc_perc}% Archaeal)'
            )

        return warnings

    def _sort_skani_results(self, qury_nodes, gplace_taxonomy_dict,
                              results_subtree_vs_all,marker_set_id, msa_dict, percent_multihit_dict,
                              trans_table_dict, bac_ar_diff,warning_counter, summary_file,all_skani_results=None):
        """Format the note field by concatenating all information in a sorted dictionary

        Parameters
        ----------
        "gplace_g": genome_of_reference_selected_by_gplace(if any)}
        all_skani_dict : dictionary listing the skani ANI for each user genomes against the potential genomes
        d[user_genome]={ref_genome1:{"af":af,"ani":ani},ref_genome2:{"af":af,"ani":ani}}
        summaryfout: output file

        Returns
        -------
        classified_user_genomes: list of genomes where skani and Placement in the reference tree have
        predicted a taxonomy
        unclassified_user_genomes: dictionary of genomes where skani and Placement in the reference tree have not
        predicted a taxonomy

        """
        classified_user_genomes = {}
        unclassified_user_genomes = {}

        # Flatten the results_subtree_vs_all dictionary: {'Genome_id':ClassifySummaryFileRow}
        genome_results_map = {}
        for marker_set, rows in results_subtree_vs_all.items():
            for row in rows:
                genome_results_map[row.gid] = row

        for gid, gplace_info in qury_nodes.items():
            #import IPython; IPython.embed()

            summary_row = ClassifySummaryFileRow()

            warnings = self._parse_genome_warnings(gid,percent_multihit_dict,bac_ar_diff)
            
            existing_result = genome_results_map.get(gid)

            # Parse the (other references) immediately
            related_refs_lookup = {}
            if existing_result:
                related_refs_lookup = self.parse_related_refs(existing_result.other_related_refs)

            # Genomes that reached the tree without a pre-screen assignment lost their
            # below-radius / low-AF reporting. Recover it from the raw skani hits

            if existing_result is None and all_skani_results and gid in all_skani_results:
                gplace_leafnode = None

                if gplace_info.get("gplace_g"):
                    gplace_leafnode = gplace_info.get("gplace_g")
                    if gplace_leafnode[0:3] in ('RS_', 'GB_'):
                        gplace_leafnode = gplace_leafnode[3:]
                self._resolve_ani_unassigned_genome(
                    gid, gplace_leafnode,
                    all_skani_results.get(gid),
                    gplace_taxonomy_dict, msa_dict, trans_table_dict,
                    percent_multihit_dict, bac_ar_diff, warning_counter,
                    summary_file, classified_user_genomes, unclassified_user_genomes)
                continue

            if gplace_info.get("gplace_g"):
                gplace_leafnode = gplace_info.get("gplace_g")
                if gplace_leafnode[0:3] in ['RS_', 'GB_']:
                    gplace_leafnode = gplace_leafnode[3:]
                if gid in genome_results_map:
                    # import IPython; IPython.embed()
                    skani_matching_reference = existing_result.closest_genome_ref

                    if skani_matching_reference == 'None':
                        skani_matching_reference = None
                    if skani_matching_reference:
                        current_ani = existing_result.closest_genome_ani
                        current_af = existing_result.closest_genome_af
                    else:
                        warnings.append(
                            "Genome not assigned to closest species as it falls outside its pre-defined ANI radius")
                        warning_counter.append(gid)

                    taxa_str = ";".join(self.gtdb_taxonomy.get(
                        add_ncbi_prefix(gplace_leafnode)))

                    summary_row.gid = gid
                    summary_row.placement_tax = gplace_taxonomy_dict.get(gid)
                    summary_row.classification_method = 'taxonomic classification defined by topology and ANI'
                    summary_row.msa_percent = aa_percent_msa(
                        msa_dict.get(summary_row.gid))
                    summary_row.tln_table = trans_table_dict.get(summary_row.gid)
                    if len(warnings) > 0:
                        summary_row.warnings = ';'.join(warnings)
                        warning_counter.append(gid)

                    if skani_matching_reference is not None:
                        summary_row.closest_genome_ref = skani_matching_reference
                        summary_row.closest_genome_ref_radius = str(
                            self.species_radius.get(skani_matching_reference))
                        summary_row.closest_genome_tax = ";".join(self.gtdb_taxonomy.get(
                            add_ncbi_prefix(skani_matching_reference)))
                        summary_row.closest_genome_ani = round(current_ani, 2)
                        summary_row.closest_genome_af = round(current_af,3)

                        if gplace_leafnode == skani_matching_reference:
                            if taxa_str.endswith("s__"):
                                taxa_str = taxa_str + gplace_leafnode
                            summary_row.classification = standardise_taxonomy(
                                taxa_str)
                            summary_row.closest_placement_ref = summary_row.closest_genome_ref
                            summary_row.closest_placement_radius = summary_row.closest_genome_ref_radius
                            summary_row.closest_placement_tax = summary_row.closest_genome_tax
                            summary_row.closest_placement_ani = summary_row.closest_genome_ani
                            summary_row.closest_placement_af = summary_row.closest_genome_af
                            summary_row.note = 'topological placement and ANI have congruent species assignments'
                            summary_row.other_related_refs = existing_result.other_related_refs

                        else:
                            taxa_str = ";".join(self.gtdb_taxonomy.get(
                                add_ncbi_prefix(skani_matching_reference)))
                            summary_row.classification = standardise_taxonomy(
                                taxa_str)
                            summary_row.closest_placement_ref = gplace_leafnode
                            summary_row.closest_placement_radius = str(
                                self.species_radius.get(gplace_leafnode))
                            summary_row.closest_placement_tax = ";".join(self.gtdb_taxonomy.get(
                                add_ncbi_prefix(gplace_leafnode)))
                            if gplace_leafnode in related_refs_lookup:
                                summary_row.closest_placement_ani = related_refs_lookup[gplace_leafnode]['ani']
                                summary_row.closest_placement_af = related_refs_lookup[gplace_leafnode]['af']
                            summary_row.classification_method = 'taxonomic classification defined by topology and ANI'
                            # Filter gplace node out of the other references list
                            summary_row.other_related_refs = self.filter_related_refs_string(
                                existing_result.other_related_refs,
                                gplace_leafnode
                            )
                        summary_file.add_row(summary_row)
                        classified_user_genomes[gid] = standardise_taxonomy(taxa_str)
                    else:
                        summary_row.closest_placement_ref = gplace_leafnode
                        summary_row.closest_placement_radius = str(
                            self.species_radius.get(gplace_leafnode))
                        summary_row.closest_placement_tax = ";".join(self.gtdb_taxonomy.get(
                            add_ncbi_prefix(gplace_leafnode)))
                        if gplace_leafnode in related_refs_lookup:
                            summary_row.closest_placement_ani = related_refs_lookup[gplace_leafnode]['ani']
                            summary_row.closest_placement_af = related_refs_lookup[gplace_leafnode]['af']

                        summary_row.other_related_refs = self.filter_related_refs_string(
                            existing_result.other_related_refs,
                            gplace_leafnode
                        )


                        unclassified_user_genomes[gid] = summary_row

            elif existing_result:
                summary_row.gid = gid
                summary_row.placement_tax = gplace_taxonomy_dict.get(
                    gid)
                summary_row.classification_method = 'taxonomic classification defined by topology and ANI'
                summary_row.msa_percent = aa_percent_msa(
                    msa_dict.get(summary_row.gid))
                summary_row.tln_table = trans_table_dict.get(summary_row.gid)

                skani_matching_reference = existing_result.closest_genome_ref
                if skani_matching_reference == 'None':
                    skani_matching_reference = None

                if skani_matching_reference:
                    if len(warnings) > 0:
                        summary_row.warnings = ';'.join(warnings)
                        warning_counter.append(gid)

                    taxa_str = ";".join(self.gtdb_taxonomy.get(add_ncbi_prefix(skani_matching_reference)))
                    summary_row.classification = standardise_taxonomy(taxa_str)

                    summary_row.closest_genome_ref = skani_matching_reference
                    summary_row.closest_genome_ref_radius = str(self.species_radius.get(skani_matching_reference))
                    summary_row.closest_genome_tax = ";".join(
                        self.gtdb_taxonomy.get(add_ncbi_prefix(skani_matching_reference)))
                    summary_row.closest_genome_ani = existing_result.closest_genome_ani
                    summary_row.closest_genome_af = existing_result.closest_genome_af
                    summary_row.note = 'topological placement and ANI have incongruent species assignments'

                    # No gplace node here to remove, just pass through
                    summary_row.other_related_refs = existing_result.other_related_refs

                    summary_file.add_row(summary_row)
                    classified_user_genomes[gid] = standardise_taxonomy(taxa_str)
                else:
                    warnings.append(
                        "Genome not assigned to closest species as it falls outside its pre-defined ANI radius")
                    summary_row.warnings = ';'.join(warnings)
                    warning_counter.append(gid)
                    summary_row.classification_method = 'taxonomic classification defined by topology and ANI'
                    summary_row.other_related_refs = existing_result.other_related_refs
                    unclassified_user_genomes[gid] = summary_row
        return classified_user_genomes, unclassified_user_genomes,warning_counter

    def _resolve_ani_unassigned_genome(self, label, gplace_leafnode, hits,
                                   gplace_taxonomy_dict, msa_dict, trans_table_dict,
                                   percent_multihit_dict, bac_ar_diff, warning_counter,
                                   summary_file, classified_user_genomes, unclassified_user_genomes):

        """Report species-non-assignment for a genome that reached the reference tree
        without a pre-screen (ANI) species assignment.

        Restores the previous behaviour: below-radius and low-AF near-misses are
        written in `other_related_references` + `warnings` instead of being dropped.
        Returns True if the genome was handled here.
        """
        if not hits:
            return False

        summary_row = ClassifySummaryFileRow()
        summary_row.gid = label
        summary_row.placement_tax = gplace_taxonomy_dict.get(label)
        summary_row.classification_method = 'taxonomic classification defined by topology and ANI'
        summary_row.msa_percent = aa_percent_msa(msa_dict.get(label))
        summary_row.tln_table = trans_table_dict.get(label)

        # placement neighbour (the gplace-chosen reference), independent of species assignment
        if gplace_leafnode:
            summary_row.closest_placement_ref = gplace_leafnode
            summary_row.closest_placement_radius = str(self.species_radius.get(gplace_leafnode))
            placement_tax = self.gtdb_taxonomy.get(add_ncbi_prefix(gplace_leafnode))
            if placement_tax:
                summary_row.closest_placement_tax = ";".join(placement_tax)
            placement_hit = hits.get(gplace_leafnode)
            if placement_hit:
                summary_row.closest_placement_ani = round(placement_hit['ani'], 2)
                summary_row.closest_placement_af = round(placement_hit['af'], 3)


        warnings = self._parse_genome_warnings(label, percent_multihit_dict, bac_ar_diff)

        sorted_hits = sorted(hits.items(), key=lambda kv: (kv[1]['ani'], kv[1]['af']), reverse=True)
        # Issue #717 : cap the other references list at the alignment-fraction threshold
        af_pass = [(r, h) for r, h in sorted_hits if h['af'] >= self.af_threshold]

        if af_pass:
            best_ref, best = af_pass[0]
            radius = self.species_radius.get(best_ref)
            if radius is not None and best['ani'] >= radius:
                # within radius -> species assignment (reachable via --place_species / full tree)
                taxa_str = ";".join(self.gtdb_taxonomy.get(add_ncbi_prefix(best_ref)))
                summary_row.closest_genome_ref = best_ref
                summary_row.closest_genome_ref_radius = str(radius)
                summary_row.closest_genome_tax = taxa_str
                summary_row.closest_genome_ani = round(best['ani'], 2)
                summary_row.closest_genome_af = round(best['af'], 3)
                summary_row.classification = standardise_taxonomy(taxa_str)
                summary_row.note = 'topological placement and ANI have incongruent species assignments'
                other = '; '.join(self.formatnote(af_pass, self.canonical_taxonomy, self.species_radius, [best_ref]))
                summary_row.other_related_refs = other or None
                if warnings:
                    summary_row.warnings = ';'.join(set(warnings))
                    warning_counter.append(label)
                summary_file.add_row(summary_row)
                classified_user_genomes[label] = standardise_taxonomy(taxa_str)
                return True
            # within AF but ANI below this representative's circumscription radius
            other = '; '.join(self.formatnote(af_pass, self.canonical_taxonomy, self.species_radius, []))
            summary_row.other_related_refs = other or None
            summary_row.closest_genome_ref = None
            if best['ani'] >= self.min_species_radius:
                # genome is above the default species cutoff but this rep has a raised radius
                warnings.append(
                    "Genome not assigned to closest species as it falls outside its pre-defined ANI radius "
                    "(closest {} ANI={}%, AF={}, radius={}%)".format(
                        best_ref, round(best['ani'], 2), round(best['af'], 3), radius))
                warning_counter.append(label)
            if warnings:
                summary_row.warnings = ';'.join(set(warnings))
            unclassified_user_genomes[label] = summary_row
            return True

        # no AF-passing hit: distinguish a high-ANI / low-AF near miss from a genuine novelty
        top_ref, top = sorted_hits[0]
        if top['ani'] >= 95.0:
            warnings.append(
                "Closest reference {} has ANI={}% but alignment fraction AF={} below the {} "
                "threshold; no species assignment".format(
                    top_ref, round(top['ani'], 2), round(top['af'], 3), self.af_threshold))
            warning_counter.append(label)
        if warnings:
            summary_row.warnings = ';'.join(set(warnings))
        unclassified_user_genomes[label] = summary_row
        return True

    def _get_redtax(self, list_subnode, closest_rank):
        """
        Provide a taxonomy string to a user genome based on the reference genomes of the same clade.
        If the clade contains multiple reference genomes we are comparing their taxonomies.
        -If all reference genomes have the same taxonomy up to the 'closest rank' ,
        the taxonomy string including the closest rank is returned.
        -If **NOT** all reference genomes have the same taxonomy up to the 'closest rank',
        the taxonomy string **NOT** including the closest rank is returned.

        Parameters
        ----------
        list_subnode : list of leaf nodes including multiple reference genome.
        closest_rank : last rank of the reference taxonomy

        Returns
        -------
        string
            Taxonomy string.

        """

        subtax, multirefrank = self._parse_subnodes(list_subnode, closest_rank)
        # if all orders in the list are the same, the user genomes gets the
        # same order
        if len(set(multirefrank)) == 1:
            # case d
            subtax.append(multirefrank[0])
        else:
            # otherwise it's stored as undefined
            # case a,b
            subtax.append(closest_rank + "undefined")
        return subtax

    def _parse_subnodes(self, list_subnode, closest_rank):
        subtax = []
        multirefrank = []
        initial_loop = True
        for item in list_subnode:
            # We get the taxonomy of all reference genomes
            if item in self.reference_ids:
                taxonomy_from_file = self.gtdb_taxonomy.get(item)
                # we store the selected rank (i.e. order) for each reference
                # genome
                for rank in taxonomy_from_file:
                    if rank.startswith(closest_rank):
                        multirefrank.append(rank)
                        initial_loop = False
                        break
                    elif initial_loop:
                        # The first iteration is used to stored upper level (
                        # i.e. domain,phylum,class )
                        subtax.append(rank)
        return subtax, multirefrank

    def _calculate_red_distances(self, input_tree, out_dir):
        """
        Provide a taxonomy string to a user genome based on the reference genomes of the same clade.
        If the clade contains multiple reference genomes we are comparing their taxonomies.
        -If all reference genomes have the same taxonomy up to the 'closest rank' ,
        the taxonomy string including the closest rank is returned.
        -If **NOT** all reference genomes have the same taxonomy up to the 'closest rank',
        the taxonomy string **NOT** including the closest rank is returned.

        Parameters
        ----------
        list_subnode : list of leaf nodes including multiple reference genome.
        closest_rank : last rank of the reference taxonomy

        Returns
        -------
        dendropy.Tree
            Taxonomy string.
        """

        # read tree
        self.logger.info('Reading tree.')
        tree = dendropy.Tree.get_from_path(input_tree,
                                           schema='newick',
                                           rooting='force-rooted',
                                           preserve_underscores=True)

        self.logger.info('Reading taxonomy from file.')
        taxonomy = Taxonomy().read(CONFIG.TAXONOMY_FILE)

        # determine taxa to be used for inferring distribution
        trusted_taxa = None
        taxa_for_dist_inference = self._filter_taxa_for_dist_inference(tree,
                                                                       taxonomy,
                                                                       trusted_taxa,
                                                                       CONFIG.RED_MIN_CHILDREN,
                                                                       CONFIG.RED_MIN_SUPPORT)

        phylum_rel_dists, rel_node_dists = self.median_rd_over_phyla(tree,
                                                                     taxa_for_dist_inference,
                                                                     taxonomy)

        # set edge lengths to median value over all rootings
        tree.seed_node.rel_dist = 0.0
        for n in tree.preorder_node_iter(lambda x: x != tree.seed_node):
            n.rel_dist = np_median(rel_node_dists[n.id])
            rd_to_parent = n.rel_dist - n.parent_node.rel_dist
            if rd_to_parent < 0:
                # This can occur since we are setting all nodes
                # to their median RED value.
                # self.logger.warning('Not all branches are positive after scaling.')
                pass
            n.edge_length = rd_to_parent

        if False:
            # These plots can be useful for debugging and internal use,
            # but are likely to be confusing to users.
            rd = RelativeDistance()

            input_tree_name = os.path.splitext(os.path.basename(input_tree))[0]
            plot_file = os.path.join(out_dir, '{}.png'.format(input_tree_name))
            rd._distribution_summary_plot(
                phylum_rel_dists, taxa_for_dist_inference, plot_file)

            gtdb_parent_ranks = Taxonomy().parents(taxonomy)
            median_outlier_table = os.path.join(
                out_dir, '{}.tsv'.format(input_tree_name))
            median_rank_file = os.path.join(
                out_dir, '{}.dict'.format(input_tree_name))
            rd._median_summary_outlier_file(phylum_rel_dists,
                                            taxa_for_dist_inference,
                                            gtdb_parent_ranks,
                                            median_outlier_table,
                                            median_rank_file,
                                            False)

            input_tree_name = os.path.splitext(os.path.basename(input_tree))[0]
            output_tree = os.path.join(
                out_dir, '{}.scaled.tree'.format(input_tree_name))
            tree.write_to_path(output_tree,
                               schema='newick',
                               suppress_rooting=True,
                               unquoted_underscores=True)

        return tree

    def _filter_taxa_for_dist_inference(self, tree, taxonomy, trusted_taxa, min_children, min_support):
        """Determine taxa to use for inferring distribution of relative divergences.

        Parameters
        ----------
        tree : Dendropy Tree
            Phylogenetic tree.
        taxonomy : d[taxon ID] -> [d__x; p__y; ...]
            Taxonomy for each taxon.
        trusted_taxa : iterable
            Trusted taxa to consider when inferring distribution.
        min_children : int
            Only consider taxa with at least the specified number of children taxa when inferring distribution.
        min_support : float
            Only consider taxa with at least this level of support when inferring distribution.
        """

        # determine children taxa for each named group
        taxon_children = Taxonomy().taxon_children(taxonomy)

        # get all named groups
        taxa_for_dist_inference = set()
        for taxon_id, taxa in taxonomy.items():
            for taxon in taxa:
                taxa_for_dist_inference.add(taxon)

        # sanity check species names as these are a common problem
        species = set()
        for taxon_id, taxa in taxonomy.items():
            if len(taxa) > Taxonomy.rank_index['s__']:
                species_name = taxa[Taxonomy.rank_index['s__']]
                valid, error_msg = True, None
                if species_name != 's__':
                    valid, error_msg = Taxonomy().validate_species_name(
                        species_name, require_full=True, require_prefix=True)
                if not valid:
                    self.logger.warning('Species name {} for {} is invalid: {}'.format(
                        species_name, taxon_id, error_msg))
                    continue

                species.add(species_name)

        # restrict taxa to those with a sufficient number of named children
        # Note: a taxonomic group with no children will not end up in the
        # taxon_children data structure so care must be taken when applying
        # this filtering criteria.
        if min_children > 0:
            valid_taxa = set()
            for taxon, children_taxa in taxon_children.items():
                if len(children_taxa) >= min_children:
                    valid_taxa.add(taxon)

            taxa_for_dist_inference.intersection_update(valid_taxa)

            # explicitly add in the species since they have no
            # children and thus be absent from the taxon_child dictionary
            taxa_for_dist_inference.update(species)

        # restrict taxa used for inferring distribution to those with
        # sufficient support
        if min_support > 0:
            for node in tree.preorder_node_iter():
                if not node.label or node.is_leaf():
                    continue

                # check for support value
                support, taxon_name, _auxiliary_info = parse_label(node.label)

                if not taxon_name:
                    continue

                if support and float(support) < min_support:
                    taxa_for_dist_inference.difference_update([taxon_name])
                elif not support and min_support > 0:
                    # no support value, so inform user if they were trying to
                    # filter on this property
                    self.logger.error(
                        'Tree does not contain support values. As such, --min_support should be set to 0.')
                    continue

        # restrict taxa used for inferring distribution to the trusted set
        if trusted_taxa:
            taxa_for_dist_inference = trusted_taxa.intersection(
                taxa_for_dist_inference)

        return taxa_for_dist_inference

    def median_rd_over_phyla(self,
                             tree,
                             taxa_for_dist_inference,
                             taxonomy):
        """Calculate the median relative divergence over all phyla rootings.

        Parameters
        ----------
        tree : Tree
          Dendropy tree.
        taxa_for_dist_inference : set
          Taxa to use for inference relative divergence distributions.
        taxonomy : d[taxon_id] -> [d__, p__, ..., s__]
          Taxonomy of extant taxa.
        """

        # get list of phyla level lineages
        all_phyla = self._get_phyla_lineages(tree)
        self.logger.info('Identified %d phyla.' % len(all_phyla))

        phyla = [p for p in all_phyla if p in taxa_for_dist_inference]
        self.logger.info(
            'Using %d phyla as rootings for inferring RED distributions.' % len(phyla))
        if len(phyla) < 2:
            self.logger.error('Rescaling requires at least 2 valid phyla.')
            sys.exit(-1)

        # give each node a unique id
        for i, n in enumerate(tree.preorder_node_iter()):
            n.id = i

        # calculate relative divergence for tree rooted on each phylum
        phylum_rel_dists = {}
        rel_node_dists = defaultdict(list)
        rd = RelativeDistance()
        for p in phyla:
            phylum = p.replace('p__', '').replace(' ', '_').lower()
            status_msg = '==> Calculating information with rooting on {}.              '.format(
                phylum.capitalize())
            sys.stdout.write('\r{}'.format(status_msg))
            sys.stdout.flush()

            cur_tree = self.root_with_outgroup(tree, taxonomy, p)

            # calculate relative distance to taxa
            rel_dists = rd.rel_dist_to_named_clades(cur_tree)
            rel_dists.pop(0, None)  # remove results for Domain

            # remove named groups in outgroup
            children = Taxonomy().children(p, taxonomy)
            for r in rel_dists.keys():
                rel_dists[r].pop(p, None)

            for t in children:
                for r in rel_dists.keys():
                    rel_dists[r].pop(t, None)

            phylum_rel_dists[phylum] = rel_dists

            # calculate relative distance to all nodes
            rd.decorate_rel_dist(cur_tree)

            # determine which lineages represents the 'ingroup'
            ingroup_subtree = None
            for c in cur_tree.seed_node.child_node_iter():
                _support, taxon_name, _auxiliary_info = parse_label(c.label)
                if not taxon_name or p not in taxon_name:
                    ingroup_subtree = c
                    break

            # do a preorder traversal of 'ingroup' and record relative
            # divergence to nodes
            for n in ingroup_subtree.preorder_iter():
                rel_node_dists[n.id].append(n.rel_dist)

        sys.stdout.write(
            '==> Inference for RED distributions finished.                         ')
        sys.stdout.flush()
        sys.stdout.write('\n')

        return phylum_rel_dists, rel_node_dists

    def _get_phyla_lineages(self, tree):
        """Get list of phyla level lineages.

        Parameters
        ----------
        tree : Dendropy Tree
            Phylogenetic tree.

        Returns
        -------
        list
            List of phyla level lineages.
        """
        phyla = []
        for node in tree.preorder_node_iter():
            if not node.label or node.is_leaf():
                continue

            _support, taxon_name, _auxiliary_info = parse_label(node.label)
            if taxon_name:
                taxa = [x.strip() for x in taxon_name.split(';')]
                if taxa[-1].startswith('p__'):
                    phyla.append(taxa[-1])

        return phyla

    def root_with_outgroup(self, input_tree, taxonomy, outgroup_taxa):
        """Reroot the tree using the given outgroup.

        Parameters
        ----------
        input_tree : Dendropy Tree
          Tree to rerooted.
        taxonomy : dict
            Taxonomy for taxa.
        outgroup_taxa : iterable
          Labels of taxa in outgroup.

        Returns
        -------
        Dendropy Tree
            Deep-copy of original tree rerooted on outgroup.
        """

        new_tree = input_tree.clone()

        outgroup = set()
        for genome_id, taxa in taxonomy.items():
            if outgroup_taxa in taxa:
                outgroup.add(genome_id)

        outgroup_in_tree = set()
        ingroup_in_tree = set()
        for n in new_tree.leaf_node_iter():
            if n.taxon.label in outgroup:
                outgroup_in_tree.add(n.taxon)
            else:
                ingroup_in_tree.add(n)

        if len(outgroup_in_tree) == 0:
            self.logger.warning('No outgroup taxa identified in the tree.')
            self.logger.warning('Tree was not rerooted.')
            sys.exit(0)

        # There is a complication here. We wish to find the MRCA of the outgroup
        # taxa. Finding the MRCA requires a rooted tree and we have no guarantee
        # that the tree isn't currently rooted within the outgroup clade. There is
        # also no way to identify a node that is guaranteed to be outside the outgroup
        # clade. As such, the tree is randomly rooted on a leaf node not in the outgroup.
        # This random re-rooting is performed until the MRCA does not spans all taxa in
        # the tree.

        leaves_in_tree = sum([1 for _ in new_tree.leaf_node_iter()])
        while True:
            rnd_ingroup_leaf = random.sample(tuple(ingroup_in_tree), 1)[0]
            new_tree.reroot_at_edge(rnd_ingroup_leaf.edge,
                                    length1=0.5 * rnd_ingroup_leaf.edge_length,
                                    length2=0.5 * rnd_ingroup_leaf.edge_length)

            mrca = new_tree.mrca(taxa=outgroup_in_tree)
            leaves_in_mrca = sum([1 for _ in mrca.leaf_iter()])
            if leaves_in_mrca != leaves_in_tree:
                break

        if leaves_in_mrca == leaves_in_tree:
            self.logger.error('The MRCA spans all taxa in the tree.')
            self.logger.error(
                'This indicating the selected outgroup is likely polyphyletic in the current tree.')
            self.logger.error(
                'This should never occur. Please report this as a bug.')
            sys.exit(-1)

        if mrca.edge_length is None:
            # self.logger.info('Tree appears to already be rooted on this outgroup.')
            pass
        else:
            new_tree.reroot_at_edge(mrca.edge,
                                    length1=0.5 * mrca.edge_length,
                                    length2=0.5 * mrca.edge_length)

        return new_tree


    def load_skani_results_pre_gplace(self,ani_summary_files):
        """Load the skani results for the genomes classified with ANI Screen."""
        skani_results={}
        for domain,ani_summary_file_path in ani_summary_files.items():
            ani_summary_file = ANISummaryFile(ani_summary_file_path)
            skani_results[domain]=ani_summary_file.read()

        classified_user_genomes = {}

        # sort the dictionary by ani then af
        for domain,skani_results in skani_results.items():
            for gid,ani_results in skani_results.items():
                summary_row = ClassifySummaryFileRow()
                summary_row.gid = gid
                summary_row.classification_method = 'ani_screen'
                summary_row.note = 'classification based on ANI only'

                skani_matching_reference = list(ani_results)[0]

                if 'other_refs' in skani_results.get(gid).get(
                    skani_matching_reference):
                    other_refs = skani_results.get(gid).get(
                        skani_matching_reference).get('other_refs')
                    if other_refs:
                        summary_row.other_related_refs = other_refs
                current_ani = skani_results.get(gid).get(
                        skani_matching_reference).get('ani')
                current_af = skani_results.get(gid).get(
                        skani_matching_reference).get('af')

                summary_row.closest_genome_ref = skani_matching_reference
                summary_row.closest_genome_ref_radius = str(
                        self.species_radius.get(skani_matching_reference))
                summary_row.closest_genome_tax = skani_results.get(gid).get(
                        skani_matching_reference).get('taxonomy')
                summary_row.closest_genome_ani = round(current_ani, 2)
                summary_row.closest_genome_af = round(current_af,3)
                taxa_str = ";".join(self.gtdb_taxonomy.get(
                        add_ncbi_prefix(skani_matching_reference)))
                summary_row.classification = standardise_taxonomy(
                        taxa_str)

                classified_user_genomes.setdefault(domain, []).append(summary_row)
        return classified_user_genomes

    def convert_rows_to_dict(self,list_of_summary_rows):
        """Convert a list of rows to a dictionary."""
        dict_of_rows = {}
        for domain,rows in list_of_summary_rows.items():
            for row in rows:
                if row.other_related_refs:
                    infos ={row.gid:{row.closest_genome_ref: {'ani': row.closest_genome_ani,
                                                 'af': row.closest_genome_af,
                                                 'other_refs': row.other_related_refs}}}
                else:
                    infos ={row.gid:{row.closest_genome_ref: {'ani': row.closest_genome_ani, 'af': row.closest_genome_af}}}
                dict_of_rows.setdefault(domain, {}).update(infos)

        return dict_of_rows



