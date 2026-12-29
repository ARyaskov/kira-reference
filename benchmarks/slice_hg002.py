"""Extract a small coordinate-sorted BAM slice through its BAI and BGZF offsets."""
from pathlib import Path
import gzip
import argparse
import struct
import sys
import zlib

ROOT = Path.cwd()

def blocks(data):
    position = 0
    while position + 18 <= len(data):
        if data[position:position+4] != b"\x1f\x8b\x08\x04":
            raise ValueError(f"invalid BGZF block at {position}")
        extra = struct.unpack_from("<H", data, position + 10)[0]
        i, end_extra = position + 12, position + 12 + extra
        size = None
        while i + 4 <= end_extra:
            name, length = struct.unpack_from("<2sH", data, i)
            if name == b"BC" and length == 2:
                size = 1 + struct.unpack_from("<H", data, i + 4)[0]
                break
            i += 4 + length
        if size is None:
            raise ValueError("missing BGZF block size")
        if position + size > len(data):
            break
        yield position, gzip.decompress(data[position:position + size])
        position += size

def header(contig):
    data = b"".join(payload for _, payload in blocks((ROOT / "header.bgzf").read_bytes()))
    assert data.startswith(b"BAM\x01")
    text_len = struct.unpack_from("<I", data, 4)[0]
    text = data[8:8 + text_len]
    num_refs = struct.unpack_from("<I", data, 8 + text_len)[0]
    p = 12 + text_len
    selected = None
    for i in range(num_refs):
        name_len = struct.unpack_from("<I", data, p)[0]
        name = data[p + 4:p + 4 + name_len - 1].decode("ascii")
        length = struct.unpack_from("<I", data, p + 4 + name_len)[0]
        if name == contig:
            selected = (i, length)
        p += 8 + name_len
    if selected is None:
        raise ValueError(f"BAM does not contain {contig}")
    return data[:p], selected, text

def linear_index(ref_id):
    data = (ROOT / "source.bai").read_bytes()
    assert data.startswith(b"BAI\x01")
    p = 8
    for index in range(ref_id + 1):
        n_bins = struct.unpack_from("<I", data, p)[0]
        p += 4
        for _ in range(n_bins):
            chunks = struct.unpack_from("<I", data, p + 4)[0]
            p += 8 + chunks * 16
        slots = struct.unpack_from("<I", data, p)[0]
        p += 4
        if index == ref_id:
            return struct.unpack_from(f"<{slots}Q", data, p)
        p += 8 * slots

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["range", "slice"])
    parser.add_argument("--chrom", default="chr22")
    parser.add_argument("--start", type=int, default=20000000)
    parser.add_argument("--end", type=int, default=20100000)
    args = parser.parse_args()
    begin, end = args.start, args.end
    head, (reference, length), text = header(args.chrom)
    assert 0 <= begin < end <= length
    offsets = linear_index(reference)
    start_vo = offsets[begin >> 14]
    end_vo = next(vo for vo in offsets[(end >> 14)+2:] if vo > start_vo)
    start, stop = start_vo >> 16, (end_vo >> 16) + 65535
    assert 0 < stop - start < 32 * 1024 * 1024
    if args.action == "range":
        print(f"{start}-{stop}")
        return
    data = b"".join(payload for _, payload in blocks((ROOT / "slice.bgzf").read_bytes()))
    p = start_vo & 0xffff
    count = 0
    sys.stdout.buffer.write(head)
    while p + 36 <= len(data):
        block_size, tid, position, bin_mq_nl, flag_nc = struct.unpack_from("<IiiII", data, p)
        assert block_size >= 32
        stop = p + block_size + 4
        if tid != reference or position >= end:
            break
        if stop > len(data):
            raise ValueError("BAM window does not include the complete alignment")
        n_cigar = flag_nc & 0xffff
        read_name_length = bin_mq_nl & 0xff
        cigar = struct.unpack_from(f"<{n_cigar}I", data, p + 36 + read_name_length)
        aligned_span = max(1, sum(value >> 4 for value in cigar if value & 0xf in {0, 2, 3, 7, 8}))
        if position + aligned_span > begin:
            sys.stdout.buffer.write(data[p:stop])
            count += 1
        p = stop
    if not count:
        raise ValueError("empty BAM slice")
    print(f"{count} alignments across {args.chrom}:{begin + 1}-{end}", file=sys.stderr)

if __name__ == "__main__":
    main()
