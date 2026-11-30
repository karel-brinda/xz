#!/usr/bin/env python3
"""LZMA2 chunk census of a single-block .xz file (AGENTS.md 2.3 check).

Usage: lzma2_chunks.py FILE.xz [...]
Prints, per file, the number of chunks by control class and the largest
packed chunk, and exits non-zero if any chunk after the first resets the
dictionary (control 0x01 or 0xE0-0xFF) or the file has more than one block.
"""
import sys


def census(path):
    data = open(path, 'rb').read()
    if data[:6] != b'\xfd7zXZ\x00':
        raise SystemExit(f'{path}: not an .xz file')
    pos = 12                                   # stream header
    hsize = (data[pos] + 1) * 4                # block header size
    pos += hsize
    counts = {}
    nchunks = 0
    bad = 0
    max_packed = 0
    while True:
        ctrl = data[pos]
        if ctrl == 0x00:                       # end of LZMA2 data
            pos += 1
            break
        if ctrl in (0x01, 0x02):               # uncompressed chunk
            usize = ((data[pos + 1] << 8) | data[pos + 2]) + 1
            cls = 'U1' if ctrl == 0x01 else 'U2'
            if ctrl == 0x01 and nchunks > 0:
                bad += 1
            pos += 3 + usize
        elif ctrl >= 0x80:
            packed = ((data[pos + 3] << 8) | data[pos + 4]) + 1
            cls = '%02X' % (ctrl & 0xE0)
            if (ctrl & 0xE0) == 0xE0 and nchunks > 0:
                bad += 1
            max_packed = max(max_packed, packed)
            pos += 5 + (1 if ctrl >= 0xC0 else 0) + packed
        else:
            raise SystemExit(f'{path}: invalid LZMA2 control byte {ctrl:#x}')
        counts[cls] = counts.get(cls, 0) + 1
        nchunks += 1
    # Block padding, check (CRC64: 8 bytes), then the index.
    while pos % 4:
        pos += 1
    pos += 8
    nrec = data[pos + 1] if data[pos] == 0x00 else -1   # index: records
    return nchunks, counts, max_packed, bad, nrec


def main():
    rc = 0
    for path in sys.argv[1:]:
        n, counts, mx, bad, nrec = census(path)
        cs = ' '.join(f'{k}:{v}' for k, v in sorted(counts.items()))
        ok = bad == 0 and nrec == 1
        print(f'{path}: {n} chunks ({cs}), max packed {mx} B, '
              f'mid-stream dict resets {bad}, index records {nrec} '
              f'{"OK" if ok else "FAIL"}')
        rc |= not ok
    sys.exit(rc)


if __name__ == '__main__':
    main()
