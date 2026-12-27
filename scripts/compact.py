"""Lossless AC01 codec. No pickle loads, imports of certificate code or floating point.
Each archive contains a variable-length integer dictionary, a recipe (literal run
length, dictionary index), and an XZ stream of all other bytes. The decoder is
standard-library only. The canonical file's SHA-256 must be supplied separately.
"""
import argparse, hashlib, io, lzma, os, pickletools, struct, tempfile, time, zlib
from pathlib import Path

def check(ok, message):
    if not ok:
        raise ValueError(message)

def digest(path):
    with open(path, 'rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def word(v):
    return struct.pack('<I', v)

def read(f, n):
    b = f.read(n)
    check(len(b) == n, 'truncated input')
    return b

def number(f):
    return int.from_bytes(read(f, 4), 'little')

def big(f):
    return int.from_bytes(read(f, number(f)), 'little')

def values(data, fractions=False):
    if not data:
        return
    check(data[:5] == b'ACGR1', 'bad predictor')
    f = io.BytesIO(zlib.decompress(data[5:]))
    scales = []
    for _ in range(number(f)):
        m, i = number(f), number(f)
        if i == len(scales):
            scales.append(big(f))
        scale = scales[i]
        yield scale
        for _ in range(m * (m + 1) // 2):
            flag = read(f, 1)[0]
            d, a = big(f), big(f)
            check(flag < 4 and d > 0, 'bad coefficient')
            num = -a if flag & 1 else a
            if fractions:
                yield num
                yield scale // d if flag & 2 else d
            else:
                yield num * (d if flag & 2 else scale // d)
    check(not f.read(1), 'extra coefficients')

def encode(src, dst, predictor=None):
    acgr = Path(predictor).read_bytes() if predictor else b''
    index = {}
    fractions = src.name.startswith('exact3_')
    for i, v in enumerate(values(acgr, fractions)):
        if v.bit_length() > 120:
            index[encode_long(v)] = i
    hits = bytearray()
    start = 0
    with open(src, 'rb') as f, open(src, 'rb') as raw, open(dst, 'wb') as out:
        out.write((b'AC02' if fractions else b'AC01') + word(len(acgr)) + acgr)
        out.write(word(0))
        with lzma.LZMAFile(out, 'wb', preset=3) as stream:
            if index:
                for op, v, pos in pickletools.genops(f):
                    if op.name not in ('LONG1', 'LONG4') or v.bit_length() <= 120:
                        continue
                    ref = index.get(encode_long(v))
                    if ref is None:
                        continue
                    off = pos + (2 if op.name == 'LONG1' else 5)
                    hits.extend(word(off-start) + word(ref))
                    stream.write(read(raw, off-start))
                    start = f.tell()
                    raw.seek(start)
            while chunk := raw.read(1<<20):
                stream.write(chunk)
        out.write(hits)
        out.seek(8+len(acgr))
        out.write(word(len(hits)//8))
    print(src.name, 'dictionary hits',len(hits)//8, '->',dst.stat().st_size,flush=True)

def decode(src, dst, sha, size):
    h = hashlib.sha256()
    written = 0
    with open(src, 'rb') as f, open(src, 'rb') as recipe:
        magic = read(f,4)
        check(magic in (b'AC01',b'AC02'),'unknown archive')
        table = [encode_long(v) for v in values(read(f, number(f)), magic==b'AC02')]
        cnt = number(f)
        recipe.seek(-8*cnt,2)
        def emit(b):
            nonlocal written
            written += len(b)
            check(written <= size, 'size limit')
            h.update(b)
            dst.write(b)
        with lzma.LZMAFile(f) as literals:
            for _ in range(cnt):
                n, i = number(recipe), number(recipe)
                check(n <= size-written, 'bad run')
                emit(read(literals,n))
                emit(table[i])
            while b := literals.read(1<<20):
                emit(b)
    check(written==size and h.hexdigest()==sha, 'reconstructed size or SHA-256 mismatch')

def encode_long(v):
    n = ((v if v >= 0 else ~v).bit_length()+8)//8
    return v.to_bytes(n, 'little', signed=True) if v else b''

def restore(src, dest, sha, size, packed_sha):
    check(digest(src)==packed_sha, 'packed SHA-256 mismatch')
    dest = Path(dest)
    if dest.exists():
        check(dest.stat().st_size==size and digest(dest)==sha,'existing output differs')
        return
    with tempfile.NamedTemporaryFile(dir=dest.parent, delete=False) as f:
        tmp = Path(f.name)
    try:
        with tmp.open('wb') as out:
            decode(src, out, sha, size)
        if os.name == 'nt':
            # On Windows rename refuses an existing destination.
            tmp.rename(dest)
        else:
            os.link(tmp, dest)
    finally:
        tmp.unlink(missing_ok=True)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('source', type=Path)
    p.add_argument('archive', type=Path)
    p.add_argument('--predictor', type=Path)
    p.add_argument('--sha256', required=True)
    a=p.parse_args()
    check(digest(a.source)==a.sha256,'unrecognized input')
    encode(a.source,a.archive,a.predictor)
    with open(os.devnull,'wb') as out:
        decode(a.archive,out,a.sha256,a.source.stat().st_size)
    print('ROUNDTRIP OK',digest(a.archive))
