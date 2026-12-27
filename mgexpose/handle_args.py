# pylint: disable=R0913,R0915,R0917
""" Module for argument handling """

import argparse
import logging

from . import __version__


def add_data_args(
    ap,
    with_recombinases=True,
    with_species=True,
    with_conjugation_data=True,
    with_phage_and_cargo_data=True,
    with_cluster_data=True,
):
    """
    Set up data arguments shared by different modules.
    """
    # ap.add_argument("genome_id", type=str)
    ap.add_argument("--input_genes", type=str)
    ap.add_argument("--genome_fasta", type=str)
    ap.add_argument(
        "--input_gene_type",
        type=str,
        choices=("prodigal", "preannotated",),
        default="prodigal",
    )

    if with_recombinases:
        ap.add_argument("--recombinases", "--recombinase_hits", dest="recombinases", type=str)
        ap.add_argument("--mge_rules", type=str)
    if with_species:
        ap.add_argument("--speci", "--species", dest="species", type=str, default="unknown_species")
    if with_conjugation_data:
        ap.add_argument(
            "--conjugation_data", "--secretion_data", "--txs_macsy_report",
            dest="conjugation_data", type=str
        )
        ap.add_argument(
            "--conjugation_rules", "--secretion_rules", "--txs_macsy_rules",
            dest="conjugation_rules", type=str
        )
    if with_phage_and_cargo_data:
        ap.add_argument(
            "--phage_and_cargo_data", "--phage_eggnog_data",
            dest="phage_and_cargo_data", type=str
        )
        ap.add_argument("--phage_filter_terms", type=str)

    if with_cluster_data:
        ap.add_argument("--cluster_data", type=str)
        ap.add_argument(
            "--cluster_type",
            choices=("y_spire", "y_denovo", "trec", "pg3_denovo", "pg3_precomputed",),
            default="y_denovo"
        )
        # ap.add_argument(
        #     "--use_y_clusters",
        #     action="store_true",
        #     help=(
        #         "Gene clustering is performed against annotated"
        #         " and redundancy-reduced reference sets."
        #     ),
        # )
        ap.add_argument("--core_threshold", type=float, default=0.95)

    ap.add_argument(
        "--allow_batch_data",
        action="store_true",
        help=(
            "SPIRE annotation may have data that does not relate to the current bin."
            " Ignore those data."
        ),
    )  # deprecated

    ap.add_argument("--pyhmmer_input", action="store_true")  # deprecated


def handle_args(args):
    """ Argument handling """

    log_ap = argparse.ArgumentParser(prog="mgexpose", add_help=False)
    log_ap.add_argument("-l", "--log_level", type=int, choices=range(6), default=logging.INFO)
    log_args, _ = log_ap.parse_known_args(args)

    try:
        logging.basicConfig(
            level=10 * log_args.log_level,
            format='[%(asctime)s] %(message)s'
        )
    except ValueError as invalid_loglevel_err:
        raise ValueError(f"Invalid log level: {log_args.log_level}") from invalid_loglevel_err

    ap = argparse.ArgumentParser(
        prog="mgexpose",
        formatter_class=argparse.RawTextHelpFormatter,
        parents=(log_ap,),
    )

    ap.add_argument(
        "--version", action="version", version="%(prog)s " + __version__
    )

    subparsers = ap.add_subparsers(dest="command", required=True)

    parent_subparser = argparse.ArgumentParser(add_help=False)
    parent_subparser.add_argument("--output_dir", "-o", type=str, default=".")
    parent_subparser.add_argument(
        "--source_db",
        "--dbformat",
        dest="source_db",
        type=str,
        choices=("PG3", "SPIRE")
    )
    parent_subparser.add_argument("--dump_intermediate_steps", action="store_true")  # deprecated
    parent_subparser.add_argument(
        "--output_suffix", type=str, default="mge_islands",
    )  # deprecated
    parent_subparser.add_argument("--debug", action="store_true")  # deprecated

    denovo_ap = subparsers.add_parser(
        "denovo",
        help="Classify and annotate mobile genomic regions from annotated genes.",
        parents=(parent_subparser,),
    )

    denovo_ap.add_argument("genome_id", type=str)
    add_data_args(denovo_ap)

    # denovo_ap.add_argument("--core_threshold", type=float, default=0.95)

    # denovo_ap.add_argument(
    #     "--use_y_clusters",
    #     action="store_true",
    #     help=(
    #         "Gene clustering is performed against annotated"
    #         " and redundancy-reduced reference sets."
    #     ),
    # )
    denovo_ap.add_argument(
        "--single_island",
        type=str,
        help="Input is genomic region, skips island computation."
    )
    denovo_ap.add_argument(
        "--precomputed_islands",
        type=str,
        help="Input is set of genomic regions, skips island computation."
    )
    denovo_ap.add_argument(
        "--contigs_are_islands",
        action="store_true",
        help="Island boundaries are determined by contig boundaries."
    )

    denovo_ap.add_argument(
        "--precomputed_core_genes",
        action="store_true",
        help="Core/accessory gene sets were precomputed."
    )

    # denovo_ap.add_argument("--extract_islands", type=str)

    denovo_ap.set_defaults(func=None)  # TODO

    # identify_mobile_islands_ap = subparsers.add_parser(
    #     "identify_mobile_islands",
    #     help="Identify and classify genomic islands as mobile.",
    #     parents=(parent_subparser,),
    # )

    # identify_mobile_islands_ap.add_argument("island_gff", type=str)

    # identify_mobile_islands_ap.set_defaults(func=None)  # TODO

    reannotate_ap = subparsers.add_parser(
        "reannotate",
        help="Reannotate previous MGExpose output",
        parents=(parent_subparser,),
    )

    reannotate_ap.add_argument("genome_id", type=str)
    add_data_args(reannotate_ap)

    reannotate_ap.add_argument(
        "--annotation_mode",
        type=str, choices=("mges", "raw_islands", "genes"), default="mges",
    )

    reannotate_ap.add_argument(
        "--keep_non_mobile_islands",
        action="store_true",
    )

    reannotate_ap.set_defaults(func=None)  # TODO

    # reannotate_ap.add_argument("--recombinase_hits", type=str)
    # reannotate_ap.add_argument("--pyhmmer_input", action="store_true")
    # reannotate_ap.add_argument("--phage_eggnog_data", type=str)
    # reannotate_ap.add_argument("--phage_filter_terms", type=str)
    # reannotate_ap.add_argument("--cluster_data", type=str)

    # reannotate_ap.add_argument("--core_threshold", type=float, default=0.95)
    # reannotate_ap.add_argument(
    #     "--use_y_clusters",
    #     action="store_true",
    #     help=(
    #         "Gene clustering is performed against annotated"
    #         " and redundancy-reduced reference sets."
    #     ),
    # )

    reannotate_ap.set_defaults(func=None)  # TODO


    liftover_ap = subparsers.add_parser(
        "liftover",
        help="Lift over gene annotations between identical islands",
        parents=(parent_subparser,),
    )

    liftover_ap.add_argument("genome_id", type=str)
    liftover_ap.add_argument("--mge_rules", type=str)
    liftover_ap.add_argument("--source_islands", type=str,)
    liftover_ap.add_argument("--dest_islands", "--destination_islands", type=str,)
    liftover_ap.add_argument("--island_mapping", type=str,)
    # liftover_ap.add_argument("--island_mapping_file", type=str,)
    liftover_ap.add_argument("--extract_islands", type=str)
    liftover_ap.set_defaults(func=None)


    # call_genes_ap = subparsers.add_parser(
    gene_calling_ap = subparsers.add_parser(
        "call_genes",
        help="Call genes with Pyrodigal",
        parents=(parent_subparser,),
    )

    gene_calling_ap.add_argument("genome_fasta", type=str)
    gene_calling_ap.add_argument("genome_id", type=str)
    gene_calling_ap.add_argument("--meta", action="store_true")
    gene_calling_ap.add_argument("--threads", "-t", type=int, default=1)
    gene_calling_ap.set_defaults(func=None)  # TODO

    gene_hashing_ap = subparsers.add_parser(
        "hash_genes",
        help="Compute gene hashes.",
        parents=(parent_subparser,),
    )

    gene_hashing_ap.add_argument("genes_fasta", type=str)
    gene_hashing_ap.add_argument("genome_id", type=str)
    gene_hashing_ap.set_defaults(func=None)  # TODO


    island_calling_ap = subparsers.add_parser(
        "call_islands",
        help="Call genomic islands",
        parents=(parent_subparser,),
    )

    island_calling_ap.add_argument("genome_id", type=str)
    add_data_args(
        island_calling_ap,
        with_recombinases=False,
        with_species=False,
        with_conjugation_data=False,
        with_phage_and_cargo_data=False,
        with_cluster_data=True,
    )

    island_calling_ap.set_defaults(func=None)  # TODO



    recombinase_scan_ap = subparsers.add_parser(
        "recombinase_scan",
        help="Detect recombinases with PyHMMer",
        parents=(parent_subparser,),
    )

    recombinase_scan_ap.add_argument("recombinase_hmms", type=str)
    recombinase_scan_ap.add_argument("genome_id", type=str)
    recombinase_scan_ap.add_argument("--genome_fasta", type=str)
    recombinase_scan_ap.add_argument("--protein_fasta", type=str)
    recombinase_scan_ap.add_argument("--protein_coords", type=str)
    recombinase_scan_ap.add_argument("--mge_rules", type=str)
    recombinase_scan_ap.add_argument("--threads", "-t", type=int, default=1)
    recombinase_scan_ap.set_defaults(func=None)  # TODO

    # functional_annotation_ap = subparsers.add_parser(
    #     "functional_annotation",
    #     help="Orthology-based functional protein annotation with eggnog-mapper",
    #     parents=(parent_subparser,),
    # )

    # functional_annotation_ap.add_argument("proteins_fasta", type=str)
    # functional_annotation_ap.add_argument("genome_id", type=str)
    # functional_annotation_ap.add_argument("--threads", "-t", type=int, default=1)
    # functional_annotation_ap.add_argument("--eggnog_db", type=str,)

    return ap.parse_args()
