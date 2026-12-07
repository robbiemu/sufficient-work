"""Price first-seal dictionaries and losslessly compressed prefixes on fixed paid masks."""
import argparse
import gzip
import json
from pathlib import Path
import struct
import zlib

import numpy as np
import replay_kv_progressive_key_mass as packed
from replay_join import read_operands, sha, stats, write_gzip
from replay_paired_mass import index_rows


def dictionary(word):
    counts = np.bincount(((word >> 7) & 255).ravel(), minlength=256)
    book = np.argsort(-counts, kind="stable")[:16].astype("u1")
    inverse = np.full(256, 255, dtype="u1")
    inverse[book] = np.arange(16)
    return book.tobytes(), inverse


class DeflateCache(packed.Cache):
    """Independent records with one compressed prefix and unchanged pair lines."""
    def append(self, rows):
        self.n += len(rows)
        rows = np.concatenate((self.tail, rows))
        end = len(rows) // 128 * 128
        for word in rows[:end].reshape(-1, 128, 128):
            if not self.entries:
                self.book, self.inverse = dictionary(word)
            block, size = packed.seal(word, inverse=self.inverse)
            if size != 65535:
                prefix = block[:packed.PREFIX_BYTES] + block[packed.PAYLOAD_BYTES:
                                                            packed.PAYLOAD_BYTES + 1 + 3*size]
                compressed = packed.pad(zlib.compress(prefix, level=1))
                candidate = compressed + block[packed.PREFIX_BYTES:packed.PAYLOAD_BYTES]
                if len(candidate) <= 32768:
                    block = candidate
                else:
                    block, size = packed.pad(word.astype("<u2").tobytes() + b"\0"), 65535
            self.entries.append((len(self.stream) << 16) | size)
            self.stream.extend(block)
        self.tail = rows[end:].copy()

    def metadata(self):
        meta = super().metadata()
        # Bit zero is the existing adaptive-width flag, bit one declares this codec.
        return meta[:8] + struct.pack("<Q", 3) + meta[16:]


class DeflateReader(packed.Reader):
    def __init__(self, cache):
        super().__init__(cache)
        assert self.adaptive == 3

    def peek(self, index):
        start, size = divmod(int(self.entries[index]), 65536)
        if size == 65535:
            return super().peek(index)
        stop = (int(self.entries[index+1]) >> 16) - 8192
        decompressor = zlib.decompressobj()
        raw = decompressor.decompress(self.stream[start:stop]) + decompressor.flush()
        assert decompressor.eof and not any(decompressor.unused_data)
        assert len(raw) == packed.PREFIX_BYTES + 1 + 3*size
        assert raw[packed.PREFIX_BYTES] == 1
        nibble = np.frombuffer(raw, dtype="u1", count=packed.EXP_BYTES)
        codes = np.stack((nibble & 15, nibble >> 4), axis=1).ravel()
        exp = self.book[codes]
        positions = np.frombuffer(raw, dtype="<u2", count=size, offset=packed.PREFIX_BYTES + 1)
        exp[positions] = np.frombuffer(raw, dtype="u1", count=size,
                                       offset=packed.PREFIX_BYTES + 1 + 2*size)
        exp = exp.reshape(128,128)
        widths = packed.widths(exp)
        top = np.frombuffer(raw, dtype="u1", count=8192, offset=packed.EXP_BYTES)
        sm = packed.expand(top.reshape(-1,64), ~packed.low_bits(widths))
        word = (exp.astype("u2") << 7) | (sm & 127) | ((sm & 128) << 8)
        self.prefix += stop - start
        return word, widths

    def reveal(self, index, word, widths, pairs):
        if widths is None:
            return super().reveal(index, word, widths, pairs)
        end = int(self.entries[index+1]) >> 16
        suffix = np.frombuffer(self.stream, dtype="u1", count=8192, offset=end - 8192)
        selected = suffix.reshape(64,128)[pairs].reshape(-1,64)
        self.suffix += selected.nbytes
        return (word.reshape(64,2,128)[pairs].reshape(-1,128) |
                packed.expand(selected, packed.low_bits(widths)))


def verified_layouts(words):
    caches = dict(original=packed.Cache(), first_seal=packed.Cache(first_dictionary=True),
                  deflate=DeflateCache())
    for start in range(0,len(words),371):
        for cache in caches.values():
            cache.append(words[start:start+371])
    readers = {name:(DeflateReader(cache) if name == "deflate" else packed.Reader(cache))
               for name,cache in caches.items()}
    for page, target in enumerate(words.reshape(-1,128,128)):
        refs = {}
        for name, reader in readers.items():
            prefix, widths = reader.peek(page)
            refs[name] = (prefix,widths)
            actual = reader.reveal(page, prefix, widths, packed.REGIONS)
            assert np.array_equal(actual,target)
        for prefix, widths in refs.values():
            assert (widths is None) == (refs["original"][1] is None)
            assert np.array_equal(prefix, refs["original"][0])
            assert np.array_equal(widths, refs["original"][1])
    layouts = {}
    for name,r in readers.items():
        assert r.fixed + r.raw + r.prefix + r.suffix == r.exact_bytes
        offsets = r.entries.astype("uint64") >> 16
        pages = np.diff(offsets)
        layouts[name] = dict(fixed=r.fixed,raw=r.raw,prefix=r.prefix,packed=r.exact_bytes,
                             pages=len(pages),raw_pages=r.raw_records,largest_page=int(pages.max()),
                             book=bytes(r.book).hex())
    return layouts


def codec_tests():
    rng = np.random.default_rng(41)
    words = rng.integers(0, 0x7f80, (3*128,128), dtype="u2")
    words |= rng.integers(0,2,words.shape,dtype="u2") << 15
    # Force both the verbatim path and compressed pages, including many escapes.
    words[:128] = (np.uint16(122) << 7) | (words[:128] & np.uint16(0x807f))
    words[256:] = ((rng.integers(115,135,(128,128),dtype="u2") << 7) |
                   (words[256:] & np.uint16(0x807f)))
    cache = DeflateCache()
    for block in np.array_split(words,11):
        cache.append(block)
    r = DeflateReader(cache)
    for page, oracle in enumerate(words.reshape(-1,128,128)):
        upper, widths = r.peek(page)
        lines = np.array([0,12,63]) if widths is not None else packed.REGIONS
        expected = oracle.reshape(64,2,128)[lines].reshape(-1,128)
        assert np.array_equal(r.reveal(page,upper,widths,lines), expected)
    assert 0 < r.raw_records < 3


def replay(args):
    codec_tests()
    panel=json.loads(args.manifest.read_bytes())
    with gzip.open(args.paid,"rt") as f:
        base=index_rows(json.load(f))
    layouts, rows = [], []
    for p in panel["prompts"]:
        if args.prompt and p["id"] not in args.prompt:
            continue
        for file, digest in p["layer_file_sha256"].items():
            layer=int(Path(file).stem.rsplit("_",1)[1])
            _, keys, _ = read_operands(args.captures,p,file,digest)
            for group in range(2):
                by_pool={}
                for offset in panel["primary_offsets"]:
                    pos=p["query_positions"][offset]
                    row=base[p["id"],layer,group,pos]
                    n,m=row["n"],row["pool"]
                    if m not in by_pool:
                        by_pool[m]=verified_layouts(keys[:m,group])
                        layouts.append(dict(prompt=p["id"],layer=layer,group=group,pool=m,
                                            layouts=by_pool[m]))
                    old=by_pool[m]["original"]
                    assert (old["fixed"],old["raw"],old["prefix"],old["packed"]+row["tail_bytes"]) == (
                        row["directory_bytes"],row["raw_page_bytes"],row["prefix_bytes"],row["packed_bytes"])
                    arms={"sample":row["sample"]}
                    for denominator in ("40","20"):
                        for kind in ("pure","joint"):
                            arms[kind+denominator]=row["arms"][denominator][kind]
                    treatments={}
                    for name,record in by_pool[m].items():
                        base_bytes=record["fixed"]+record["raw"]+record["prefix"]+row["tail_bytes"]
                        treatments[name] = dict(
                            prefix_bytes=record["prefix"],packed=record["packed"]+row["tail_bytes"],
                            keys={key:base_bytes+128*arm["lines"] for key,arm in arms.items()})
                    assert all(treatments["original"]["keys"][key]==arm["paid_key_bytes"]
                               for key,arm in arms.items())
                    rows.append(dict(prompt=p["id"],workload=p["workload"],group=group,layer=layer,
                                     position=pos,n=n,pool=m,dense=n*256,treatments=treatments))
            print(p["id"],layer,flush=True)
    return layouts,rows


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("captures","manifest","paid","output"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--prompt",nargs="+")
    args=ap.parse_args()
    layouts,rows=replay(args)
    summary = {}
    for work in sorted({r["workload"] for r in rows}):
        panel=[r for r in rows if r["workload"]==work]
        summary[work]={}
        for name in ("original","first_seal","deflate"):
            t=lambda r:r["treatments"][name]
            out=dict(calls=len(panel),full_dense=stats(t(r)["packed"]/r["dense"] for r in panel))
            for kind in t(panel[0])["keys"]:
                out[kind]=dict(dense=stats(t(r)["keys"][kind]/r["dense"] for r in panel),
                               packed=stats(t(r)["keys"][kind]/t(r)["packed"] for r in panel))
            summary[work][name]=out
    write_gzip(args.output,dict(sha256=dict(source=sha(Path(__file__)),reader=sha(Path(packed.__file__)),
        paid=sha(args.paid),manifest=sha(args.manifest),dictionary=sha(packed.DICTFILE)),
        numpy=np.__version__,zlib=zlib.ZLIB_RUNTIME_VERSION,layouts=layouts,rows=rows,summary=summary))

if __name__=="__main__":
    main()
