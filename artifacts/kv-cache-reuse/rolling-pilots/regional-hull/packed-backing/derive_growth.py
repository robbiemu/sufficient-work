"""Attach the lossless backing to the exact geometric-mark query."""
import argparse
from hashlib import sha256
from pathlib import Path


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    a=parser.parse_args()
    original=a.source.read_bytes()
    assert sha256(original).hexdigest()=="662309849a349b3eb1de415dccd19d9f58a85c62ccf5cf5334e72efa44f5e60f"
    text=original.decode()

    def change(old,new):
        nonlocal text
        assert text.count(old)==1,old
        text=text.replace(old,new)

    change("budget,rng):\n    p,iv=", "budget,rng,packed):\n    p,iv=")
    change("    keys=family.walker.KeyReads(q,key,m,n)\n",
           "    assert packed.rows==m\n"
           "    exact_source=packed.reader(key[m:n])\n"
           "    keys=family.walker.KeyReads(q,exact_source,m,n)\n")
    change("(len(keys.dots)+len(vals.stored)+n-m+extra)*p.ROW",
           "exact_source.paid_bytes()+(len(vals.stored)+n-m)*p.ROW+640*extra")
    change("        keys.read(low)\n","        keys.read(low)\n        check_budget()\n")
    change("                    paid_K_B=base_price()+len(keys.dots)*p.ROW,",
           "                    paid_K_B=base_price()+exact_source.paid_bytes(),\n"
           "                    exact_K_ledger=exact_source.ledger(),summary_K_ledger=index.price(),")
    change("        out,ratios=family.completion.dense_words(q,p.prior.decode(key[:n]),p.prior.decode(val[:n]),iv,family.gate)\n"
           "        return dict(pool=m,paid_K_B=base_price()+(len(keys.dots)+n)*p.ROW,",
           "        dense=packed.reader(key[m:n])\n"
           "        out,ratios=family.completion.dense_words(q,p.prior.decode(dense[:n]),p.prior.decode(val[:n]),iv,family.gate)\n"
           "        return dict(pool=m,paid_K_B=base_price()+exact_source.paid_bytes()+dense.paid_bytes(),\n"
           "                    exact_K_ledger=exact_source.ledger(),summary_K_ledger=index.price(),dense_K_ledger=dense.ledger(),")
    with a.out.open("x") as f:
        f.write(text[:text.index("\ndef main():")].rstrip()+"\n")


if __name__=="__main__":
    main()
