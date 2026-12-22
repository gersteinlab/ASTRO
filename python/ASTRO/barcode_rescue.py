"""Opt-in conditional rescue for spatial, two-axis barcodes."""
from collections import Counter
from contextlib import ExitStack
from itertools import islice, zip_longest
import sys
import logging
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from .demultiplexer import _fastq_open, parse4barcodeposition


def layout_lengths(structure):
    match = re.fullmatch(r"(\d+)_([ACGT]+):\2_(\d+)_([ACGT]+)", structure)
    if not match:
        raise ValueError("Expected X_LINKER:LINKER_Y_TAIL for linker-aware rescue")
    return [int(match[1]), int(match[3])]


def load_whitelist(path, lengths=None):
    """Infer a split only when axis labels uniquely identify it."""
    rows = []
    codes = {}
    with open(path) as src:
        for line in src:
            if not line.strip():
                continue
            seq, x, y, *_ = line.rstrip("\r\n").split("\t")
            if not x.isdigit() or not y.isdigit() or not re.fullmatch("[ACGT]+", seq):
                raise ValueError("Expected ACGT barcode, numeric X and numeric Y")
            if seq in codes:
                raise ValueError("Duplicate spatial barcode")
            codes[seq] = x + "_" + y
            rows.append((seq, x, y))
    if not rows or len({len(seq) for seq in codes}) != 1:
        raise ValueError("Expected one consistent pair of tag lengths per whitelist")
    total = len(rows[0][0])

    def valid(k):
        by_label = [{}, {}]
        by_word = [{}, {}]
        for seq, x, y in rows:
            for a, word, label in ((0,seq[:k],x),(1,seq[k:],y)):
                if (by_label[a].setdefault(label,word) != word or
                        by_word[a].setdefault(word,label) != label):
                    return False
        return True

    if lengths is None:
        splits = [k for k in range(1,total) if valid(k)]
        if len(splits) != 1:
            raise ValueError("Cannot infer a unique X/Y split. Specify --barcode-lengths X Y "
                             "and check that axis sequences and labels are one-to-one")
        k = splits[0]
    else:
        if (not isinstance(lengths, (list,tuple)) or len(lengths) != 2 or any(type(n) is not int or n<1 for n in lengths)
                or sum(lengths) != total or not valid(lengths[0])):
            raise ValueError("Invalid barcode lengths or inconsistent axis labels")
        k = lengths[0]
    return codes, [(seq[:k],seq[k:],x,y) for seq,x,y in rows]


def worker_command(pairs, linker, tail, threads):
    # Resolve the installed extension before spawning. Isolate the worker
    # from source checkouts, site packages and the rest of the pipeline.
    from . import _barcode_rescue
    directory = str(Path(_barcode_rescue.__file__).parent)
    return [sys.executable, "-I", "-S", "-c",
            "import sys; sys.path.insert(0, sys.argv[1]); "
            "from _barcode_rescue import run; run(*sys.argv[2:5], int(sys.argv[5]))",
            directory, str(pairs), linker, tail, str(threads)]


class ConditionalRescue:
    def __init__(self, structure, barcode_file, position, length_range, threads, lengths=None,
                 umi_structure=None):
        from cutadapt.adapters import BackAdapter, FrontAdapter

        match = re.fullmatch(r"(\d+)_([ACGT]{1,64}):\2\.\.\.([ACGT]{1,64})", structure)
        if not match:
            raise ValueError("Conditional rescue needs N_LINKER:LINKER...TAIL "
                             "and 1-64 nt ACGT adapters after barcode configuration")
        self.linker, self.tail = match[2], match[3]
        self.left_length = int(match[1])
        self.front = FrontAdapter(self.linker, max_errors=0.25).aligner.locate
        self.back = BackAdapter(self.tail, max_errors=0.25).aligner.locate
        self.left = BackAdapter(self.linker, max_errors=0.25).aligner.locate
        if position == "NA":
            raise ValueError("Conditional rescue requires an exact barcode position")
        self.position = slice(*parse4barcodeposition(position))
        self.codes, self.pairs = load_whitelist(barcode_file, lengths)
        nx, ny = map(len, self.pairs[0][:2])
        if self.left_length < nx:
            raise ValueError("The retained left component must accommodate the X tag")
        width = (self.position.stop or 0) - self.position.start
        if width != nx + ny:
            raise ValueError("Exact barcode window width must equal X plus Y length")
        self.min_len, self.max_len = (1, 10000) if length_range == "NA" else (
            map(int, length_range.split("_")))
        if self.min_len < 1 or self.min_len > self.max_len or threads < 1:
            raise ValueError("Invalid barcode length range or thread count")
        self.threads = threads
        # The UMI ends a fixed distance before the linker. That distance, read
        # from the first reads, places the left end of the X tag.
        self.x_length = nx
        self.umi_end = self.x_offset = None
        after = re.fullmatch(r"([ACGT]{1,64})_(\d+)", umi_structure or "")
        before = re.fullmatch(r"(\d+)_([ACGT]{1,64})", umi_structure or "")
        fixed = re.fullmatch(r"(\d+)_(\d+)", umi_structure or "")
        if after:
            # ADAPTER_N: the UMI is the N bases after the adapter.
            locate = FrontAdapter(after[1], max_errors=0.25).aligner.locate
            self.umi_size = int(after[2])

            def umi_end(sequence):
                found = locate(sequence)
                return found[3] + self.umi_size if found else None
            self.umi_end = umi_end
        elif before:
            # N_ADAPTER: the UMI is the N bases before the adapter.
            locate = BackAdapter(before[2], max_errors=0.25).aligner.locate
            self.umi_size = int(before[1])

            def umi_end(sequence):
                found = locate(sequence)
                return found[2] if found else None
            self.umi_end = umi_end
        elif fixed:
            # START_N: the UMI is N bases from a fixed position.
            self.umi_size = int(fixed[2])
            end = int(fixed[1]) - 1 + self.umi_size
            self.umi_end = lambda sequence: end
        try:
            from . import _barcode_rescue
        except ImportError as exc:
            raise RuntimeError("Linker-aware rescue needs the optional native decoder. "
                               "Reinstall ASTRO with a C++17 compiler and OpenMP or "
                               "use --barcode-rescue star.") from exc

    def _bounds(self, sequence, query):
        # Recover coordinates only on misses. Verify the API agrees with the
        # actual Cutadapt CLI output before using the alignment boundaries.
        front = self.front(sequence)
        end = self.back(sequence[front[3]:]) if front else None
        if not end:
            return None
        u, v = front[2:4]
        w = v + end[2]
        left = self.left(sequence)
        prefix = sequence[:left[2] if left else len(sequence)][-self.left_length:]
        if prefix + sequence[v:w] != query:
            raise ValueError("Cutadapt CLI and API disagree on the barcode query. "
                             "Check that they come from the same environment.")
        return u, v, w

    def _learn_x_start(self, raw, sample=20000, minimum=100):
        # Distance from the end of the UMI to the linker in the first reads.
        # One dominant value means the UMI sits a fixed distance before X.
        import dnaio

        self.x_offset = None
        if self.umi_end is None:
            logging.info("X start: not anchored, the UMI structure gives no position in the barcode read")
            return
        seen = Counter()
        with _fastq_open(raw, "rb") as handle, dnaio.open(handle, fileformat="fastq") as reads:
            for record in islice(reads, sample):
                front = self.front(record.sequence)
                end = self.umi_end(record.sequence)
                if front and end is not None:
                    seen[front[2] - end] += 1
        total = sum(seen.values())
        distance, count = seen.most_common(1)[0] if seen else (0, 0)
        if total < minimum or 2 * count < total or distance < self.x_length:
            logging.info("X start: not anchored, no dominant distance from the UMI to the linker "
                         "(%d reads, most frequent %d nt in %d)", total, distance, count)
            return
        self.x_offset = distance - self.x_length
        logging.info("X start: anchored %d nt after the UMI (UMI to linker is %d nt in %d of %d reads)",
                     self.x_offset, distance, count, total)

    def _x_start(self, sequence, umi):
        # -1 when the position of the UMI is unknown or disagrees with the
        # UMI that the Cutadapt CLI extracted.
        if self.x_offset is None:
            return -1
        end = self.umi_end(sequence)
        size = self.umi_size
        if end is None or end < size or len(umi) != size or sequence[end - size:end] != umi:
            return -1
        return end + self.x_offset

    def _stream(self, paths, direct, pipe):
        import dnaio

        exact = missing = 0
        chunk = -1
        with ExitStack() as stack:
            inputs = [stack.enter_context(dnaio.open(
                stack.enter_context(_fastq_open(path, "rb")), fileformat="fastq"))
                for path in paths]
            for ordinal, records in enumerate(zip_longest(*inputs)):
                if any(r is None for r in records):
                    raise ValueError("Unequal FASTQ record counts")
                raw, query, transcript, umi = records
                barcode = query.sequence
                if not self.min_len <= len(barcode) <= self.max_len:
                    continue
                if len({r.name.split(" ", 1)[0] for r in records}) != 1:
                    raise ValueError(f"FASTQ names differ at record {ordinal+1}")
                pixel = self.codes.get(barcode[self.position])
                seq = transcript.sequence
                if pixel and len(seq) < 10:
                    continue
                if ordinal // 1000000 != chunk:
                    chunk, counter = ordinal // 1000000, 0
                name = f"{chunk}_{counter}"
                counter += 1
                if len(seq) < 10:
                    continue
                if pixel:
                    exact += 1
                    direct.write(f"@{name}|:_:|{pixel}:{umi.sequence}\n{seq}\n+\n{transcript.qualities}\n")
                    continue
                bounds = self._bounds(raw.sequence, barcode)
                if bounds is None:
                    missing += 1
                    continue
                u,v,w = bounds
                start = self._x_start(raw.sequence, umi.sequence)
                pipe.write(f"{name}\t{raw.sequence}\t{u}\t{v}\t{w}\t{start}\t{seq}\t"
                           f"{umi.sequence or '-'}\t{transcript.qualities}\n")
        logging.info("Direct barcode hits written=%d, missing linked boundaries=%d", exact, missing)

    def run(self, raw, index, transcript, umi, combined, temp_dir):
        logging.info("Spatial barcode rescue: linker-aware, threads=%d", self.threads)
        self._learn_x_start(raw)
        with tempfile.TemporaryDirectory(dir=temp_dir) as tmp:
            base = Path(tmp)
            pairs = base / "pairs.tsv"
            with pairs.open("w") as out:
                for pair in self.pairs:
                    print(*pair, file=out)
            command = worker_command(pairs, self.linker, self.tail, self.threads)
            result = base / "combined.fq"
            hits = str(base / "direct.fq.gz")
            with result.open("wb") as out, (base / "decoder.log").open("w+") as log:
                with _fastq_open(hits, "wt") as direct:
                    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=out,
                                          stderr=log, text=True) as process:
                        try:
                            with process.stdin:
                                self._stream((raw, index, transcript, umi), direct, process.stdin)
                        except BrokenPipeError:
                            process.wait()
                            log.seek(0)
                            raise RuntimeError(log.read() or "Conditional decoder failed")
                        except BaseException:
                            process.kill()
                            raise
                    log.seek(0)
                    report = log.read()
                    if process.returncode:
                        raise RuntimeError(report or "Conditional decoder failed")
                    logging.info("%s", report.strip())
                with _fastq_open(hits, "rb") as exact:
                    shutil.copyfileobj(exact, out, 1024*1024)
            os.replace(result, combined)
