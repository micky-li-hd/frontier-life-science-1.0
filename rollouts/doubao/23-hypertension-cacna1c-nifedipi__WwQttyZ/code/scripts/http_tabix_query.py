#!/usr/bin/env python3
"""Minimal read-only tabix range client using HTTP byte ranges.

This avoids downloading multi-GB eQTL matrices when htslib's remote opener is
unreliable. It parses the .tbi bin/linear index and decompresses BGZF members.
"""
import gzip
import json
import struct
import sys
import time
import zlib
from pathlib import Path

import requests


class TabixIndex:
    def __init__(self, path):
        data = Path(path).read_bytes()
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        if data[:4] != b"TBI\x01":
            raise ValueError("not TBI version 1")
        offset = 4
        (n_ref, self.format, self.col_seq, self.col_beg, self.col_end,
         self.meta, skip, l_nm) = struct.unpack_from("<8i", data, offset)
        offset += 32
        names_blob = data[offset:offset + l_nm]
        offset += l_nm
        self.names = [x.decode() for x in names_blob.rstrip(b"\0").split(b"\0")]
        self.bins = {}
        self.linear = {}
        for tid in range(n_ref):
            n_bin = struct.unpack_from("<i", data, offset)[0]
            offset += 4
            bins = {}
            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack_from("<Ii", data, offset)
                offset += 8
                chunks = []
                for _ in range(n_chunk):
                    beg, end = struct.unpack_from("<QQ", data, offset)
                    offset += 16
                    chunks.append((beg, end))
                bins[bin_id] = chunks
            n_intv = struct.unpack_from("<i", data, offset)[0]
            offset += 4
            linear = list(struct.unpack_from(f"<{n_intv}Q", data, offset))
            offset += 8 * n_intv
            self.bins[self.names[tid]] = bins
            self.linear[self.names[tid]] = linear
        self.offset = offset

    @staticmethod
    def reg2bins(beg, end):
        # Half-open, zero-based coordinates; standard 16 kb tabix bin hierarchy.
        end -= 1
        bins = {0}
        for start, shift, base in [(1, 26, 1), (9, 23, 9), (73, 20, 73),
                                   (585, 17, 585), (4681, 14, 4681)]:
            first = base + (beg >> shift)
            last = base + (end >> shift)
            bins.update(range(first, last + 1))
        return bins

    def chunks(self, chrom, beg, end):
        wanted = self.reg2bins(beg, end)
        chunks = []
        for bin_id in wanted:
            chunks.extend(self.bins.get(chrom, {}).get(bin_id, []))
        return sorted(chunks)


def merge_ranges(chunks, extra=65536):
    ranges = []
    for beg, end in chunks:
        start = beg >> 16
        stop = (end >> 16) + extra
        if ranges and start <= ranges[-1][1]:
            ranges[-1] = (ranges[-1][0], max(ranges[-1][1], stop))
        else:
            ranges.append((start, stop))
    return ranges


def fetch_range(url, start, stop, attempts=8):
    for attempt in range(attempts):
        try:
            response = requests.get(url, headers={"Range": f"bytes={start}-{stop}"}, timeout=(20, 180))
            if response.status_code not in (200, 206):
                raise RuntimeError(f"HTTP {response.status_code}")
            return response.content
        except Exception as exc:
            if attempt == attempts - 1:
                raise
            time.sleep(1.5 * (attempt + 1))


def decompress_bgzf(data):
    output = []
    offset = 0
    while offset + 18 <= len(data):
        if data[offset:offset + 2] != b"\x1f\x8b":
            break
        bsize = struct.unpack_from("<H", data, offset + 16)[0]
        block_size = bsize + 1
        if offset + block_size > len(data):
            break
        member = data[offset:offset + block_size]
        obj = zlib.decompressobj(16 + zlib.MAX_WBITS)
        output.append(obj.decompress(member))
        output.append(obj.flush())
        offset += block_size
    return b"".join(output)


def query(url, index_path, chrom, start, end, out_path):
    index = TabixIndex(index_path)
    print("index", index.col_seq, index.col_beg, index.col_end, "refs", len(index.names))
    chunks = index.chunks(chrom, start, end)
    ranges = merge_ranges(chunks)
    print("chunks", len(chunks), "merged ranges", len(ranges), "bytes", sum(b-a for a,b in ranges))
    lines = set()
    header = None
    try:
        first_block = fetch_range(url, 0, 65535)
        first_text = decompress_bgzf(first_block).decode(errors="replace")
        for line in first_text.splitlines():
            if line.startswith("molecular_trait_id"):
                header = line
                break
    except Exception as exc:
        print("header fetch warning", exc)
    for number, (byte_start, byte_stop) in enumerate(ranges, 1):
        raw = fetch_range(url, byte_start, byte_stop)
        text = decompress_bgzf(raw).decode(errors="replace")
        for line in text.splitlines():
            if line.startswith("molecular_trait_id") or line.startswith("chromosome"):
                header = line
                continue
            fields = line.split("\t")
            try:
                row_chrom = fields[index.col_seq - 1]
                row_start = int(fields[index.col_beg - 1])
                row_end = int(fields[index.col_end - 1])
            except Exception:
                continue
            if row_chrom == chrom and row_end >= start and row_start <= end:
                lines.add(line)
        print(f"range {number}/{len(ranges)} {byte_start}-{byte_stop}: {len(raw)} bytes, unique lines {len(lines)}", flush=True)
    with open(out_path, "w") as handle:
        if header:
            handle.write(header + "\n")
        for line in sorted(lines):
            handle.write(line + "\n")
    print("wrote", out_path, "lines", len(lines))


if __name__ == "__main__":
    url, index_path, chrom, start, end, out_path = sys.argv[1:7]
    query(url, index_path, chrom, int(start), int(end), out_path)
