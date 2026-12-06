"""Select the first four unused PG-19 test books reaching 32,768 Qwen tokens."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.request import urlopen

LIST_URL = ("https://huggingface.co/datasets/Tanushreeeeee/pg19/resolve/"
            "f3b7166d67da89cc875a79c15b848fe5edf74221/data/test_files.txt")
LIST_SHA256 = "c84c08139695f3312df83239a1a41e7b9cde1baf7c08bfcf230ae09eaaf18d8c"
BOOK_BASE = "https://storage.googleapis.com/deepmind-gutenberg/test/"
TOKENIZER_SHA256 = "c0382117ea329cdf097041132f6d735924b697924d6f6fc3945713e96ce87539"
CONTEXT = 32768
SEEDS = (28, 29, 30, 31)
RULE = ("Traverse the complete pinned official PG-19 test split in lexicographic "
        "filename order. Skip books named in the prior manifests. Select the first "
        "four whole books reaching 32768 pinned Qwen tokens and use each first "
        "32768-token prefix. Use consecutive unused RULER seeds 28 through 31. "
        "Selection uses source IDs and token lengths only.")
PRIOR = (
    "artifacts/kv_decoder_trace_manifest_16k.json",
    "artifacts/kv_decoder_trace_manifest_16k_follow_up.json",
    "artifacts/kv_decoder_context_ladder_manifest.json",
    "artifacts/kv_decoder_fresh_continuation_manifest.json",
    "artifacts/rekv-solve/holdout-layer0.json",
    "artifacts/rekv-solve/validation/tokens-second.json",
    "artifacts/rekv-solve/validation/tokens-expanded.json",
    "artifacts/rekv-solve/validation/tokens-compact-final.json",
    "artifacts/rekv-solve/validation/terminal-holdout-tokens.json",
    "artifacts/rekv-solve/directional/resident/source-pin.json",
    "artifacts/rekv-solve/directional/resident/token-pin.json",
    "prior-fourth/source-receipt.json",
    "prior-fourth/prepared.json",
    "prior-fourth/capture-manifest.json",
)
BOOK = re.compile(r'pg19-test-(\d+)|"book_id"\s*:\s*"?(\d+)')
SEED = re.compile(r'niah_multikey_1-seed-(\d+)|"generator_seed"\s*:\s*(\d+)')
TOKEN_HASH = re.compile(r'"token_ids_sha256_le_u32"\s*:\s*"([a-f0-9]{64})"')


def digest(raw):
    return sha256(raw).hexdigest()


FOURTH = {
    "prior-fourth/source-receipt.json": "artifacts/rekv-solve/directional/resident/fourth/sources/receipt.json",
    "prior-fourth/prepared.json": "artifacts/rekv-solve/directional/resident/fourth/pins/prepared.json",
    "prior-fourth/capture-manifest.json": "artifacts/rekv-solve/directional/resident/fourth/pins/manifest.json",
}


def prior_sources(repo):
    files = {}
    books, seeds, tokens = set(), set(), set()
    for name in PRIOR:
        path = repo / name
        if not path.exists() and name in FOURTH:
            path = repo / FOURTH[name]
        raw = path.read_bytes()
        files[name] = digest(raw)
        manifest = raw.decode("utf-8")
        books.update(int(m[1] or m[2]) for m in BOOK.finditer(manifest))
        seeds.update(int(m[1] or m[2]) for m in SEED.finditer(manifest))
        tokens.update(TOKEN_HASH.findall(manifest))
    return files, books, seeds, tokens


def fetch(url):
    with urlopen(url, timeout=45) as response:
        return response.read(), response.headers


def scan(args):
    from tokenizers import Tokenizer

    source = args.sources
    source.mkdir(parents=True, exist_ok=True)
    pg19 = source / "pg19"
    pg19.mkdir(exist_ok=True)
    list_file = source / "test_files.txt"
    raw = list_file.read_bytes() if list_file.exists() else fetch(LIST_URL)[0]
    if digest(raw) != LIST_SHA256:
        raise ValueError("the PG-19 split listing differs from the pinned listing")
    list_file.write_bytes(raw)
    entries = sorted(re.findall(r"^test/([0-9]+)\.txt$", raw.decode("utf-8"), re.M))
    if len(entries) != 100 or len(set(entries)) != 100:
        raise ValueError("expected 100 distinct PG-19 test filenames")
    files, excluded, seen_seeds, _ = prior_sources(args.repo)
    if not set(SEEDS).isdisjoint(seen_seeds):
        raise ValueError("a requested RULER seed has already been used")
    tokenizer_file = args.tokenizer / "tokenizer.json"
    if digest(tokenizer_file.read_bytes()) != TOKENIZER_SHA256:
        raise ValueError("tokenizer.json differs from the pinned checkpoint")
    tokenizer = Tokenizer.from_file(str(tokenizer_file))
    records, selected = [], []
    for name in entries:
        book = int(name)
        if book in excluded:
            continue
        file = pg19 / f"{name}.txt"
        base_url = BOOK_BASE + file.name
        if file.exists():
            payload, generation = file.read_bytes(), None
        else:
            payload, headers = fetch(base_url)
            generation = headers.get("x-goog-generation")
        ids = tokenizer.encode(payload.decode("utf-8"), add_special_tokens=False).ids
        url = f"{base_url}?generation={generation}" if generation else base_url
        record = dict(id=f"pg19-test-{book}", book_id=book, url=url,
                      sha256=digest(payload), bytes=len(payload), source_full_token_length=len(ids))
        records.append(record)
        file.write_bytes(payload)
        print(f"PG-19 {book} {len(ids)} tokens {record['sha256']}", flush=True)
        if len(ids) >= CONTEXT:
            selected.append(book)
            if len(selected) == 4:
                break
    if len(selected) != 4:
        raise ValueError("four PG-19 books reaching the threshold are required")
    result = dict(schema=1, selection_rule=RULE, list_url=LIST_URL, list_sha256=LIST_SHA256,
                  prior_manifests_sha256=files, excluded_book_ids=sorted(excluded),
                  prior_ruler_seeds=sorted(seen_seeds), ruler_seeds=list(SEEDS),
                  scanned_pg19_objects=records, selected_pg19_books=selected)
    receipt = source / "receipt.json"
    if receipt.exists():
        prior = json.loads(receipt.read_bytes())
        for actual, recorded in zip(records, prior["scanned_pg19_objects"]):
            if actual["url"] == recorded["url"].split("?", 1)[0]:
                actual["url"] = recorded["url"]
        if prior != result:
            raise ValueError("existing source receipt does not reproduce")
    receipt.write_text(json.dumps(result, indent=2) + "\n")
    print("Source receipt SHA-256", digest(receipt.read_bytes()), flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--sources", type=Path, required=True)
    parser.add_argument("--tokenizer", type=Path, required=True)
    scan(parser.parse_args())


if __name__ == "__main__":
    main()
