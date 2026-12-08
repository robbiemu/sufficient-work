"""Reproduce retained fine-page exports across a valid chronological append."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np


def main(packet, repo, config):
    sys.path.insert(0, str(packet))
    import check_conditional as fixture
    mod = fixture.mod
    mod.configure(repo, config)
    words = np.zeros((256, 128), dtype='<u2')
    values = np.zeros_like(words)
    values[:, 0] = fixture.bf16(1)
    writer = fixture.writer(1024)
    writer.write(words, 128, values)
    reader = mod.Reader(writer, np.zeros((4, 128)), 0, 'conditional', {})
    reader.get((0, 8))
    before = (writer.raw_m, writer.fine.m)
    caught = None
    try:
        writer.write(words, 256, values)
    except (BufferError, ValueError) as error:
        caught = type(error).__name__ + ' ' + str(error)
    after = (writer.raw_m, writer.fine.m)
    evidence = {'first_fine_read_B': reader.ledger()['fine_codes'],
                'before': before, 'after': after, 'error': caught}
    if caught:
        del reader
        writer.write(words, 256, values)
        evidence['retry_after_reader_release'] = [writer.raw_m, writer.fine.m]
    print(json.dumps(evidence, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    for arg in ('packet', 'repo', 'config'):
        parser.add_argument(arg, type=Path)
    main(**vars(parser.parse_args()))

