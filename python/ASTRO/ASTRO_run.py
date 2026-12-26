#!/usr/bin/env python
from ASTRO.ASTRO_core import ASTRO
from ASTRO.featurefilter import filtMATbyRT
import argparse
import json
import subprocess
import sys


def main():
    """
    Command-line interface for the ASTRO spatial transcriptomics pipeline.

    This function provides the main entry point for running ASTRO from the command line.
    It parses command-line arguments and JSON configuration files, then launches the
    complete ASTRO workflow for spatial transcriptomics data processing.

    The function supports both command-line parameters and JSON configuration files,
    with command-line arguments taking precedence over JSON values.

    Returns:
        None: Executes the ASTRO pipeline with the provided configuration

    Command-line Usage:
        ASTRO [json_file] [--param value] ...
        ASTRO addunmap outputfolder
        ASTRO --json_file_path config.json
        ASTRO --R1 reads1.fq --R2 reads2.fq --barcode_file barcodes.txt ...

    See README.md for complete parameter documentation and usage examples.
    """
    if sys.argv[1:2] == ["addunmap"]:
        from .genomemapping import addunmap

        parser = argparse.ArgumentParser(
            prog="ASTRO addunmap",
            description="Restore unmapped reads in STAR/tempfiltered.bam.",
        )
        parser.add_argument("outputfolder", help="Existing ASTRO output directory")
        parser.add_argument("--threadnum", type=int, default=4, help="Threads for samtools and STAR")
        args = parser.parse_args(sys.argv[2:])
        try:
            addunmap(args.outputfolder, args.threadnum)
        except subprocess.CalledProcessError as exc:
            parser.exit(1, f"ASTRO addunmap: {exc.stderr or exc}\n")
        except (OSError, ValueError, RuntimeError) as exc:
            parser.exit(1, f"ASTRO addunmap: {exc}\n")
        return

    parser = argparse.ArgumentParser(
        description="get information",
        epilog="Use ASTRO addunmap OUTPUTFOLDER to restore unmapped reads in STAR/tempfiltered.bam.",
    )

    parser.add_argument(
        "json_file_path1", nargs="?", default=None, help="json file for the input"
    )
    parser.add_argument(
        "--json_file_path", required=False, help="json file for the input"
    )
    parser.add_argument("--R1", '--barcode_read', dest='R1', help="fastq files including barcode information")
    parser.add_argument("--R2", "--transcript_read", "--genomic-read", dest="R2",
                        help="RNA read or full genomic mate for ATAC")
    parser.add_argument("--atac", action="store_true", default=None,
                        help="Use paired spatial ATAC reads and minimap2 (default steps 1+2)")
    parser.add_argument("--genome-fasta", help="Reference FASTA for ATAC genome mapping")
    parser.add_argument("--barcode_file", help="files including spatial barcodes")
    parser.add_argument("--outputfolder", help="output folder")
    parser.add_argument("--starref", help="STAR referebce folder")
    parser.add_argument("--gtffile", help="gtf file")
    parser.add_argument(
        "--PrimerStructure",
        help="structure for R1, like AAGCAGTGGTATCAACGCAGAGTGAATGGG_b_A{10}N{150}",
    )
    parser.add_argument(
        "--StructureUMI", help="structure for UMI, like CAAGCGTTGGCTTCTCGCATCT_10"
    )
    parser.add_argument(
        "--StructureBarcode",
        help="structure for UMI, like 20_ATCCACGTGCTTGAGAGGCCAGAGCATTCG:ATCCACGTGCTTGAGAGGCCAGAGCATTCG...GTGGCCGATGTTTCGCATCGGCGTACGACT",
    )
    parser.add_argument("--barcodemode", choices=["singlecell", "spatial"], help="Barcode processing mode: 'singlecell' or 'spatial'")
    parser.add_argument("--genes2check", help="path to a file listing targets to validate (each line must equal GTF col9)") 
    parser.add_argument(
        "--barcode-rescue", choices=("star", "linker-aware"),
        help="Spatial barcode rescue after exact lookup (default: star). "
             "linker-aware adjusts boundaries for imperfect linkers (dual spatial tags).",
    )
    parser.add_argument("--barcode-lengths", metavar=("X", "Y"), nargs=2, type=int,
                        help="Axis lengths for ambiguous manual linker-aware layouts")
    parser.add_argument("--barcodeposition")
    parser.add_argument("--barcodelengthrange")
    parser.add_argument("--threadnum", required=False)
    parser.add_argument(
        "--options",
        default="",
        help="H:hardmode for gene2tsv; M: samtools markdup for redup",
    )
    parser.add_argument(
        "--steps", help="1 => demultiplexing; 2 => genomemapping; 4 => feature counting"
    )
    parser.add_argument(
        "--STARparamfile4genome",
        help="whether change the input of STAR for genome mapping",
    )
    parser.add_argument("--qualityfilter", help="quality filter for reads")
    parser.add_argument("--addlowqreads", action="store_const", const=True,  default=None, help="add low quality reads which pass spatial-aware examination.")
    parser.add_argument("--filterlogratio", help="filter genes by this log ratio")
    parser.add_argument(
        "--workflow", default="new", help="which workflow to run, old or new"
    )
    parser.add_argument(
        "--ReadLayout",
        choices=("singleend", "pairedend"),
        help="which Read Layout, singleend or pairedend",
    )
    parser.add_argument("--limitOutSAMoneReadBytes4barcodeMapping", help="limitOutSAMoneReadBytes for barcode mapping")
    parser.add_argument("--not_organize_result", action="store_const", const=True,  default=None, help="not try to organize outputfolder by removing tmp,  compresing files and moving important intermediate files to interim")
    parser.add_argument("--manually_set_barcode_details", action="store_const", const=True,  default=None, help="not automatically set barcode details, mannually set by StructureBarcode, barcodeposition and barcodelengthrange")

    args = parser.parse_args()
    workflow = args.workflow

    if workflow == "old":
        if args.atac:
            parser.error("--atac requires the new workflow")
        if args.barcode_rescue == "linker-aware":
            parser.error("Conditional barcode rescue requires the new workflow")
        from .olddriver import run_old_pipeline

        all_args = dict(vars(args))
        allowed_keys = {
            "R1",
            "R2",
            "barcode_file",
            "outputfolder",
            "starref",
            "gtffile",
            "PrimerStructure",
            "StructureUMI",
            "StructureBarcode",
            "scriptFolder",
            "barcodeposition",
            "barcodelengthrange",
            "threadnum",
        }

        call_args = {}
        for k, v in all_args.items():
            if k in allowed_keys:
                call_args[k] = v

        run_old_pipeline(**call_args)
    else:
        from .ASTRO_core import ASTRO

        ASTRO(**vars(args))


def filtmatbyrt():
    parser = argparse.ArgumentParser(description="get information")

    parser.add_argument(
        "pos_expmatgood", nargs="?", default=None, help="Positional: expmatgood"
    )
    parser.add_argument(
        "pos_expmatbad", nargs="?", default=None, help="Positional: expmatbad"
    )
    parser.add_argument(
        "pos_finalexpmat", nargs="?", default=None, help="Positional: finalexpmat"
    )
    parser.add_argument(
        "pos_filterlogratio", nargs="?", default=None, help="Positional: filterlogratio"
    )

    parser.add_argument("--expmatgood", required=False, help="json file for the input")
    parser.add_argument("--expmatbad", help="fastq files containing input RNA")
    parser.add_argument(
        "--finalexpmat", help="fastq files including barcode information"
    )
    parser.add_argument(
        "--filterlogratio", default=2, help="files including spatial barcodes"
    )
    args = parser.parse_args()

    expmatgood = args.expmatgood if args.expmatgood else args.pos_expmatgood
    expmatbad = args.expmatbad if args.expmatbad else args.pos_expmatbad
    finalexpmat = args.finalexpmat if args.finalexpmat else args.pos_finalexpmat
    filterlogratio = (
        args.filterlogratio if args.filterlogratio else args.pos_filterlogratio
    )

    filtMATbyRT(expmatgood, expmatbad, finalexpmat, filterlogratio)
