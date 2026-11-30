"""Run with python3 tests/bxz.py BUILD/BXZ STOCK/XZ."""
import gzip
import io
import os
from pathlib import Path
import random
import subprocess
import sys
import tarfile
import tempfile

BXZ, XZ = (Path(arg).resolve() for arg in sys.argv[1:])


def run(*args):
    return subprocess.check_output(args)


def check_chunks(archive):
    data = archive.read_bytes()
    pos = 12 + (data[12] + 1) * 4
    first = True
    while control := data[pos]:
        if control <= 2:
            assert first or control == 2
            length = int.from_bytes(data[pos + 1:pos + 3], 'big') + 1
            pos += 3 + length
        else:
            assert control >= 128 and (first or control < 224)
            length = int.from_bytes(data[pos + 3:pos + 5], 'big') + 1
            pos += 5 + (control >= 192) + length
        first = False
    listing = run(XZ, '--robot', '-l', archive).splitlines()
    assert any(line.split(b'\t')[:3] == [b'file', b'1', b'1'] for line in listing)


def suite(directory):
    os.chdir(directory)
    Path('A.fa').write_bytes(b'>aBC  !\r\nacg\r\n\r\ntn\r\n>empty\r\n>other\nryswkmbdhv-*')
    a = b'>aBC  !\nACGTN\n>empty\n\n>other\nRYSWKMBDHV-*\n'
    # Large enough to make LZMA2 emit at least one chunk within this member.
    b = b'>second\n' + bytes(random.Random(7).choices(b'ACGT', k=650000)) + b'\n'
    with gzip.open('B.fa.gz', 'wb') as stream:
        stream.write(b)
    Path('C.fa').write_bytes(b'>C\n' + b'N' * 2048 + b'\n')
    c = Path('C.fa').read_bytes()
    Path('list').write_bytes(b'A.fa\r\n\nB.fa.gz\nC.fa\n')
    cap = max(1, (os.cpu_count() or 1) // 2)
    for t in sorted({1, min(4, cap), cap}):
        for preset in ('--small', '--fast'):
            cmd = [BXZ, preset, '-T', str(t)]
            run(*cmd, '-d', 'set/', 'list', 'one.tar.xz')
            arc = Path('one.tar.xz')
            check_chunks(arc)
            raw = run(XZ, '-dc', arc)
            run('tar', '-xf', arc)
            with tarfile.open(fileobj=io.BytesIO(raw)) as tar:
                assert tar.getnames() == ['set/A.fa', 'set/B.fa', 'set/C.fa']
            assert [Path('set', n).read_bytes() for n in ('A.fa', 'B.fa', 'C.fa')] == [a, b, c]
            plain = run(*cmd, '-i', 'A.fa', '-')
            with tarfile.open(fileobj=io.BytesIO(plain)) as tar:
                assert tar.getnames() == ['A.fa'] and tar.extractfile('A.fa').read() == a
            run(*cmd, '--max-size', '0.05M', '-d', 'set', '-o', 'batch.tar.xz', 'A.fa', 'B.fa.gz', 'C.fa')
            batches = sorted(Path.cwd().glob('batch__*.tar.xz'))
            assert [p.name for p in batches] == ['batch__0001.tar.xz', 'batch__0002.tar.xz']
            names, payloads = [], []
            for index, path in enumerate(batches, 1):
                check_chunks(path)
                with tarfile.open(fileobj=io.BytesIO(run(XZ, '-dc', path))) as tar:
                    for member in tar:
                        prefix, name = member.name.split('/')
                        assert prefix == f'set__{index:04}'
                        names.append(name)
                        payloads.append(tar.extractfile(member).read())
            assert names == ['A.fa', 'B.fa', 'C.fa'] and payloads == [a, b, c]
    run(BXZ, '-T0', '-i', 'A.fa', 'auto.xz')
    duplicate = subprocess.run([BXZ, '-o', 'duplicate.xz', 'A.fa', 'A.fa.gz'], capture_output=True)
    assert duplicate.returncode and b'A.fa and A.fa.gz' in duplicate.stderr
    assert not Path('duplicate.xz').exists()


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as directory:
        suite(directory)
