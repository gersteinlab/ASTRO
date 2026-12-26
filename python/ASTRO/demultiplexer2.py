"""Paired spatial libraries. The barcode read also carries a short genomic mate."""

import os
import math
import subprocess
import tempfile
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

from .demultiplexer import _fastq_open, singleCutadapt


def _records(handle):
    for header in handle:
        sequence = handle.readline().rstrip()
        plus = handle.readline()
        quality = handle.readline()
        if (not header.startswith("@") or not plus.startswith("+") or
                not quality or len(sequence) != len(quality.rstrip())):
            raise ValueError(f"Invalid FASTQ record near {header.strip()}")
        name = header[1:].split()[0]
        if name.endswith(("/1", "/2")):
            name = name[:-2]
        yield name, sequence, quality.rstrip()


def read_together(*paths):
    """Keep mates synchronized, including empty second reads."""
    with ExitStack() as stack:
        streams = [_records(stack.enter_context(_fastq_open(path))) for path in paths]
        for records in zip_longest(*streams):
            if None in records or any(r[0] != records[0][0] for r in records[1:]):
                raise ValueError("FASTQ records are missing or out of order")
            yield records


def _barcode_hits(sam):
    with open(sam) as handle:
        for line in handle:
            if not line.startswith("@"):
                name, flag, spot, _ = line.split("\t", 3)
                yield name, None if int(flag) & 20 else spot


def demultiplexingPair(read1, read2, barcode_file, PrimerStructure, StructureUMI,
                       StructureBarcode, threadnum, outputfolder,
                       limitOutSAMoneReadBytes4barcodeMapping):
    """Extract two spatial tags and a genomic tail from read1, keeping read2 intact."""
    parts = StructureBarcode.split(":")
    if len(parts) != 3:
        raise ValueError("Paired reads require X:Y:genomic_tail in StructureBarcode")
    out = Path(outputfolder)
    threads = str(threadnum)
    with tempfile.TemporaryDirectory(dir=out, prefix=".paired-") as temp:
        tmp = Path(temp)
        if PrimerStructure != "NA":
            left, right = PrimerStructure.split("_", 1)[0], PrimerStructure.rsplit("_", 1)[-1]
            clean = tmp / "genomic.fq.gz"
            subprocess.run(["cutadapt", "-Z", "-e", "0.25", "-a", right, "--times", "4",
                            "-g", left, "-j", threads, "-o", str(clean), "-p", os.devnull,
                            read2, read1], check=True)
            read2 = clean

        tags, tail, umi = (str(tmp / (name + ".fq.gz")) for name in ("tags", "tail", "umi"))
        singleCutadapt(":".join(parts[:2]), tags, read1, threads)
        singleCutadapt(parts[2], tail, read1, threads, require_adapter=True)
        reads = [read2, tail]
        if StructureUMI and StructureUMI != "NA":
            singleCutadapt(StructureUMI, umi, read1, threads)
            reads.append(umi)

        # STAR maps only the tags. One record per query keeps genomic sequences
        # and qualities out of SAM read names and avoids a sample-wide read set.
        bases = 0
        with open(barcode_file) as src, open(tmp / "spots.fa", "w") as dst:
            for row in src:
                seq, x, y, *_ = row.split()
                bases += len(seq)
                dst.write(f">{x}_{y}\n{seq}\n")
        if not bases:
            raise ValueError("Empty barcode reference")
        index_bases = str(max(1, min(7, int(math.log2(bases) / 2 - 1))))
        prefix = str(tmp / "barcode.")
        common = ["STAR", "--runThreadN", threads, "--genomeDir", str(tmp / "index"),
                  "--outFileNamePrefix", prefix]
        subprocess.run(common + ["--runMode", "genomeGenerate", "--genomeFastaFiles",
                                 str(tmp / "spots.fa"), "--genomeSAindexNbases", index_bases,
                                 "--genomeChrBinNbits", "8"], check=True)
        extra = []
        if limitOutSAMoneReadBytes4barcodeMapping != "NA":
            extra = ["--limitOutSAMoneReadBytes", str(limitOutSAMoneReadBytes4barcodeMapping)]
        subprocess.run(common + [
            "--readFilesIn", tags, "--readFilesCommand", "gzip", "-dc",
            "--outSAMtype", "SAM", "--outSAMorder", "PairedKeepInputOrder",
            "--outSAMunmapped", "Within", "--outFilterMultimapNmax", "1",
            "--outFilterMultimapScoreRange", "0", "--outFilterMismatchNmax", "3",
            "--outFilterMatchNmin", "13", "--alignEndsType", "Local",
            "--scoreGapNoncan", "-1000", "--scoreGapATAC", "-1000",
            "--alignIntronMax", "1", "--seedSearchStartLmax", "12",
            "--outFilterScoreMinOverLread", "0", "--outFilterMatchNminOverLread", "0",
            "--outFilterMismatchNoverLmax", "0.7", "--outFilterMismatchNoverReadLmax", "0.7",
        ] + extra, check=True)

        hits = _barcode_hits(prefix + "Aligned.out.sam")
        with open(tmp / "combine1.fq", "w") as first, open(tmp / "combine2.fq", "w") as second:
            for i, (pair, hit) in enumerate(zip_longest(read_together(*reads), hits)):
                if not pair or not hit or pair[0][0] != hit[0]:
                    raise ValueError(f"Barcode and genomic reads differ at record {i+1}")
                if not hit[1] or len(pair[0][1]) < 10:
                    continue
                tag = pair[2][1] if len(pair) == 3 else ""
                name = f"@{i//1000000}_{i%1000000}|:_:|{hit[1]}:{tag}"
                for dest, (_, seq, qual) in zip((first, second), pair):
                    dest.write(f"{name}\n{seq}\n+\n{qual}\n")
        if not (tmp / "combine1.fq").stat().st_size:
            raise ValueError("No reads matched a unique spatial barcode")
        for filename in ("combine1.fq", "combine2.fq"):
            os.replace(tmp / filename, out / filename)
        os.replace(prefix + "Log.final.out", out / "barcodeMapping.out")
