"""Build the finite-seed variant on top of the exact checked paid-source revision."""
import hashlib
from pathlib import Path
import sys

source=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(source).hexdigest()=="8953fb4f5dc6fad66ba2ef93c623aaaba16c563ae03350a19fdb2fc1a63d11ca"
code=source.decode()


def replace(old,new):
    global code
    assert code.count(old)==1,old
    code=code.replace(old,new)


replace("import numpy as np","import numpy as np\nimport gf32")
first=code.index("def random_words(")
last=code.index("\ndef bit_layout(",first)
code=code[:first]+"def random_words(page,seed):\n    return gf32.digits(page,seed)\n\n"+code[last:]
replace("SEED = 0x134D97BA","POLYNOMIAL_LAYOUT = 1")
replace("u=random_words(start//128+j,SEED)","u=random_words(start//128+j,gf32.SEED)")
replace("for b in runs),SEED],dtype='<u8')","for b in runs),POLYNOMIAL_LAYOUT],dtype='<u8')")
replace("descriptor=padded(info.tobytes()),","descriptor=padded(info.tobytes()+gf32.SEED),")
replace("dither_seed=int(desc[8])","assert int(desc[8])==POLYNOMIAL_LAYOUT\n        dither_seed=rec['descriptor'][72:120]")
replace("rng='Philox(seed,page) uint16 grid, full ideal independence assumed in confidence theorem'",
        "rng='low 16 bits of degree-11 GF(2^32) polynomial at absolute coordinate address'")
first=code.index("              randomness=dict(")
last=code.index("calibration={",first)
code=code[:first]+"""              randomness=dict(theorem='12 independent uniform 32-bit coefficients independent of fixed operands and original ideal marks',
                              replay='first predeclared 48-byte public seed, reconstructed from paid descriptors',
                              seed_payload_B=48,field_modulus='0x10000008d',field_multiplies_per_generated_digit=11),
              public_seed_hex=gf32.SEED.hex(),recent_runs_policy=a.recent_runs,
              """+code[last:]
replace("generated_uniforms_per_row=128,ideal_tape_matched_full_raw_write_B=count*256,",
        "generated_digits_per_row=128,published_seed_B_inside_descriptor=48,")
first=code.index("                    public_iid_tape_result=dict(")
last=code.index("        value_store",first)
code=code[:first]+"""                    public_seed_result=dict(distinct_row_digits=control.get('row_codes',0)*128,
                        seed_B_charged_in_each_descriptor=48,additional_tape_B=0))
"""+code[last:]
replace("    first=[];second=[];challenge=[];max_row=[]","    first=[];second=[];challenge=[];max_row=[]\n    generated_digits=0")
replace("            u=random_words(start//128+j,dither_seed)[select]",
        "            u=random_words(start//128+j,dither_seed)[select]\n            generated_digits+=PAGESIZE*128")
replace("row_codes=code_seen,z_upper=z","row_codes=code_seen,generated_query_digits=generated_digits,z_upper=z")
with Path(sys.argv[2]).open("x") as f:
    f.write(code)
