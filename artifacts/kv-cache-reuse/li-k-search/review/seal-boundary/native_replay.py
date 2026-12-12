"""Intercept the actual native SDPA operands, additive masks and returned cache on the frozen timeline."""
import argparse
from collections import Counter
from importlib.metadata import version
from pathlib import Path
import platform

import numpy as np
import torch
from torch.nn import functional as F
from transformers import AutoModelForCausalLM, AutoTokenizer
from transformers.integrations import sdpa_attention
from transformers.models.qwen3 import modeling_qwen3

from boundary_common import (CAPTURE, CAP_SHA, HERE, LAYERS, NEW, OLD, OLD_SHA, POSITIONS, PREVIOUS, REG_SHA,
                    REV, SUBJECT, TEXT, arrays, digest, file_hash, read, write)


def as_words(tensor):
    assert tensor.dtype == torch.bfloat16 and tensor.device.type == 'cpu'
    return tensor.contiguous().view(torch.uint16).numpy()


def equal(tensor, archived):
    words = as_words(tensor)
    assert words.dtype.str == '<u2' and np.array_equal(words, archived)
    return digest(words.tobytes())


def replay(snapshot):
    assert file_hash(CAPTURE/'manifest.json') == CAP_SHA and file_hash(SUBJECT/'registration.json') == REG_SHA
    assert file_hash(PREVIOUS/'manifest.json') == OLD_SHA
    m, old = read(CAPTURE/'manifest.json'), read(PREVIOUS/'manifest.json')
    assert m['previous_manifest_sha256'] == OLD_SHA and m['registration_sha256'] == REG_SHA
    assert snapshot.name == m['revision'] == REV
    sf = {p.name:file_hash(p) for p in snapshot.iterdir() if p.is_file()}
    assert sf == m['model_files'] == old['model_files'] and len(sf) == 9
    assert file_hash(modeling_qwen3.__file__) == m['rotary_source_sha256']
    assert platform.python_version() == m['python'] and platform.platform() == m['platform']
    assert torch.backends.cpu.get_cpu_capability() == m['torch_cpu_capability']
    assert {k:version(k) for k in m['versions']} == m['versions']
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    torch.manual_seed(0)
    assert torch.get_num_threads() == m['threads'] == 4 and torch.get_num_interop_threads() == 1
    tok = AutoTokenizer.from_pretrained(snapshot, local_files_only=True, trust_remote_code=False)
    files = ['Lib/ast.py', 'Lib/asyncio/base_events.py']
    raw = b''.join(f'# Source: CPython v3.12.0/{f}\n\n'.encode() + (TEXT/'sources'/f).read_bytes() + b'\n\n' for f in files)
    assert raw == (TEXT/'cpython-v3.12.0.txt').read_bytes() and len(raw) == 140294
    assert digest(raw) == m['text_sha256'] and file_hash(TEXT/'text-sources.json') == m['text_sources_sha256']
    ids = np.asarray(tok.encode(raw.decode(), add_special_tokens=False, verbose=False)[:16583], dtype='<u4')
    saved = np.load(CAPTURE/'input-ids.npy', allow_pickle=False)
    assert len(ids) == 16583 and ids.dtype == saved.dtype and np.array_equal(saved, ids)
    assert file_hash(CAPTURE/'input-ids.npy') == m['input_ids_sha256']
    assert np.array_equal(ids[:16400], np.load(PREVIOUS/'input-ids.npy', allow_pickle=False))
    assert tok.is_fast and not set(ids.tolist()).intersection(tok.all_special_ids)
    native = {layer:arrays(layer) for layer in LAYERS}
    overlap = {}
    for layer, source in native.items():
        old_arrays = arrays(layer, True)
        for k, a in old_arrays.items():
            assert np.array_equal(a, source[k][:len(a)])
        overlap[layer] = {k:{'words':int(a.size),'sha256':digest(a.tobytes())} for k,a in old_arrays.items()}
    model = AutoModelForCausalLM.from_pretrained(snapshot, torch_dtype=torch.bfloat16,
        attn_implementation='sdpa', local_files_only=True, trust_remote_code=False).eval()
    assert all(p.dtype == torch.bfloat16 and p.device.type == 'cpu' for p in model.parameters())
    assert all(not module.training for module in model.modules()) and model.config._attn_implementation == 'sdpa'
    c = model.config
    assert (c.num_attention_heads,c.num_key_value_heads,c.head_dim,len(model.model.layers)) == (16,8,128,28)
    # Independent explicit endpoints preserve each old chunk. The two continuation gaps are 39 and 112 rows.
    ends0 = [1024,2048,3072,4096,4097,4098,*range(5122,16384,1024),16384,*range(16385,16401)]
    ends = ends0 + [16439,*range(16440,16456),16567,*range(16568,16584)]
    steps = [dict(position_after=e,step_length=e-s) for s,e in zip([0]+ends,ends)]
    assert steps == m['steps'] and steps[:len(ends0)] == old['steps']
    original = F.scaled_dot_product_attention
    active = None
    modes, records = Counter(), []
    def entering(module, args):
        nonlocal active
        assert active is None and module.layer_idx == len(calls)
        active = module.layer_idx
    def intercept(q,k,v,**options):
        nonlocal active
        assert active is not None and q.shape == (1,16,end-start,128) and k.shape == v.shape == (1,16,end,128)
        assert options['scale'] == 128**-0.5 and options['dropout_p'] == 0
        mask,causal = options['attn_mask'],options['is_causal']
        if start == 0:
            assert causal and mask is None
            mode = 'initial_causal_flag'
        elif start+1 == end:
            assert not causal and mask is None
            mode = 'complete_singleton_prefix'
        else:
            assert not causal and mask.dtype == torch.bfloat16 and mask.shape == (1,1,end-start,end)
            assert torch.equal(mask[0,0], additive)
            mode = 'explicit_additive_mask'
        modes[mode] += 1
        if start in POSITIONS and active in LAYERS:
            a = native[active]
            j = POSITIONS.index(start)
            assert start+1 == end and np.array_equal(as_words(k[0,0]),as_words(k[0,1]))
            assert np.array_equal(as_words(v[0,0]),as_words(v[0,1]))
            got[active] = dict(layer=active,position=start,
                q_sha256=[equal(q[0,h,0], a['query_words'][j,h]) for h in (0,1)],
                k_sha256=equal(k[0,0],a['key_words'][:end]),v_sha256=equal(v[0,0],a['value_words'][:end]))
        calls.append(active)
        active = None
        return original(q,k,v,**options)
    hooks = [b.self_attn.register_forward_pre_hook(entering) for b in model.model.layers]
    F.scaled_dot_product_attention = intercept
    past, start = None, 0
    try:
        with torch.inference_mode():
            for end in ends:
                calls,got = [],{}
                if start and end-start>1:
                    additive = torch.zeros((end-start,end),dtype=torch.bfloat16)
                    additive.masked_fill_(torch.arange(end)[None,:]>torch.arange(start,end)[:,None],torch.finfo(torch.bfloat16).min)
                tokens = torch.tensor(ids[start:end],dtype=torch.long)[None,:]
                result = model.model(input_ids=tokens,past_key_values=past,use_cache=True,return_dict=True)
                past = result.past_key_values
                assert active is None and calls == list(range(28)) and past.get_seq_length() == end
                if start in POSITIONS:
                    assert sorted(got) == list(LAYERS)
                    for layer in LAYERS:
                        k,v = past[layer]
                        assert k.shape == v.shape == (1,8,end,128)
                        assert equal(k[0,0],native[layer]['key_words'][:end]) == got[layer]['k_sha256']
                        assert equal(v[0,0],native[layer]['value_words'][:end]) == got[layer]['v_sha256']
                        records.append(got[layer])
                print(f'Native SDPA and cache checked through {end} rows',flush=True)
                start = end
                del result
    finally:
        F.scaled_dot_product_attention = original
        for hook in hooks:
            hook.remove()
    assert len(records) == 3*(len(OLD)+len(NEW)) == 150
    assert modes == dict(initial_causal_flag=28, complete_singleton_prefix=1400, explicit_additive_mask=476)
    return dict(old_capture=OLD_SHA, capture=CAP_SHA, registration=REG_SHA, snapshot=REV, snapshot_files=sf,
        versions=m['versions'],tokenizers_version=version('tokenizers'),cpu=m['torch_cpu_capability'],
        sdpa_source_sha256=file_hash(sdpa_attention.__file__),rotary_source_sha256=file_hash(modeling_qwen3.__file__),
        token_ids=file_hash(CAPTURE/'input-ids.npy'),text_sha256=digest(raw),old_overlap=overlap,
        old_token_ids=16400,native_token_ids=len(ids),chunks=steps,modes=dict(modes),attention_calls=sum(modes.values()),
        old_layer_singletons=54,new_layer_singletons=96,queried_cache_and_attention=records)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('snapshot',type=Path)
    p.add_argument('--output',type=Path,default=HERE/'native.json')
    a = p.parse_args()
    write(a.output,replay(a.snapshot))
