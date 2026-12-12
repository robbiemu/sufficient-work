"""Combine the separately reproducible numerical, file, native-forward and accounting receipts."""
import argparse
from fractions import Fraction
from pathlib import Path

from boundary_common import CAP_SHA, HERE, KINDS, LAYERS, NEW, REG_SHA, file_hash, read, write
from evidence import AUTHOR, INITIAL_AUTHOR


def run(folder):
    inputs = folder/'inputs.sha256'
    accounting = read(folder/'lifecycle.json')
    native = read(folder/'native.json')
    wrapper = read(folder/'wrapper-regression.json')
    entry = read(folder/'entry-replay.json')
    assert wrapper['original_return_code']==1 and wrapper['corrected_virtualenv_only_module_imported']
    assert entry['corrected_wrapper_sha256']==wrapper['corrected_wrapper_sha256']
    assert entry['returned_native_capture_files']['manifest.json']==CAP_SHA
    assert len(entry['returned_native_capture_files'])==5 and len(entry['checked_author_outer_tables'])==8
    assert entry['deterministic_result_files_compared']==105
    assert (entry['verified_individual_whole_files'],entry['verified_whole_original_frame_B'])==(96,271308160)
    allocation_sections=sum(layer['measured_sections'] for layer in entry['observed_allocation_samples'].values())
    assert allocation_sections==36
    assert native['capture'] == accounting['capture_sha256'] == CAP_SHA and native['registration'] == REG_SHA
    assert sum(native['modes'].values()) == native['attention_calls'] == 68*28
    assert len(native['queried_cache_and_attention']) == 150
    fixed = ('archive','cap','decisions','quadratic','full','whole')
    resources = {name:[] for name in fixed}
    for name in fixed:
        for layer in LAYERS:
            path = folder/f'{name}-{layer:02}.json'
            doc = read(path)
            assert doc['layer'] == layer and doc.get('capture',doc.get('capture_sha256')) == CAP_SHA
            resources[name].append(doc)
    ar = resources['archive']
    assert all(d['blocks_per_writer']==d['independently_rebuilt_norm_packets_per_RMS_installation']==129 for d in ar)
    full = sum(d['executed'] for d in resources['full'])
    quad = sum(d['issued'] for d in resources['quadratic'])
    cap = sum(len(c['cases']) for d in resources['cap'] for c in d['calls'])
    assert full+quad+cap == 960 and (full,quad,cap)==(576,192,192)
    for row in resources['cap']+resources['decisions']+resources['full']:
        assert tuple(c['position'] for c in row['calls'])==NEW
    cap_support = sum(c['checked_8bit_supports'] for d in resources['cap'] for c in d['calls'])
    quad_support = sum(c['checked_4bit_supports'] for d in resources['decisions'] for c in d['calls'])
    assert cap_support == quad_support == 3145728
    cap_checkpoints = sum(h['checkpoints'] for d in resources['cap'] for c in d['calls'] for r in c['cases'] for h in r['heads'])
    quad_checkpoints = sum(sum(r['checkpoints']) for d in resources['decisions'] for c in d['calls'] for r in c['cases'] if r['method']=='quadratic')
    unique = sum(d['compared_physical_files'] for d in resources['whole'])
    measured_B = sum(d['original_aligned_frame_B'] for d in resources['whole'])
    transport_B = sum(d['bundle_B'] for d in resources['whole'])
    assert (unique,measured_B,transport_B) == (96,271308160,9823791)
    roundtrips = {m:sum(d['candidate_inverses'][m] for d in ar) for m in ar[0]['candidate_inverses']}
    roundtrips['whole_prefix_seven'] = sum(d['candidate_inverses'] for d in resources['whole'])
    assert sum(roundtrips.values()) == 6477
    periods = accounting['periods']
    ordinary,rms = KINDS
    before = periods['burst_1_pre'][ordinary]['all_methods']
    post = periods['burst_2_post'][rms]['all_methods']
    assert before['cap8'] - before['quadratic'] == 271872 and post['preselected_layer_route']-post['cap8']==610432
    heads = (cap+quad+full)*2
    return dict(reviewed_author_sha256=AUTHOR,initial_author_sha256=INITIAL_AUTHOR,registration=REG_SHA,capture=CAP_SHA,
        original_wrapper_objection='Reproduced with the pinned symlinked virtualenv. The corrected public wrapper retained the environment and reran the native capture and study.',
        corrected_wrapper_sha256=entry['corrected_wrapper_sha256'],initial_subject_entries_identical=150,
        corrected_wrapper_compared_outer_tables=len(entry['checked_author_outer_tables']),
        corrected_wrapper_deterministic_result_files=entry['deterministic_result_files_compared'],
        corrected_wrapper_native_capture_files=len(entry['returned_native_capture_files']),
        corrected_wrapper_individual_whole_files=entry['verified_individual_whole_files'],
        corrected_wrapper_allocation_sections=allocation_sections,
        virtualenv_regression_receipt_sha256=file_hash(folder/'wrapper-regression.json'),
        inputs_sha256=file_hash(inputs),inputs_manifest_entries=len(inputs.read_text().splitlines()),
        review_input_and_output_path_base='Repository root for inputs.sha256 and SHA256SUMS. Individual report output names are local to this review.',
        native_chunks=len(native['chunks']),native_SDPA_calls=native['attention_calls'],native_modes=native['modes'],
        independently_reproduced_SDPA_and_cache_prefixes=150,new_native_layer_query_pairs=96,new_query_head_vectors=192,
        verified_old_token_ids=native['old_token_ids'],verified_old_K_V_words=3*2*16400*128,verified_old_query_head_vectors=108,
        new_two_head_cold_bills=dict(cap8=cap,quadratic=quad,full_K=full),total_new_two_head_decisions=full+quad+cap,
        checked_FP32_heads=heads,checked_FP32_words=heads*128,cap8_checked_supports=cap_support,quadratic_checked_supports=quad_support,
        cap8_head_checkpoints_including_opening=cap_checkpoints,quadratic_head_checkpoints_including_opening=quad_checkpoints,
        checked_candidate_inverses=roundtrips,whole_prefix_physical_files=unique,physical_whole_frame_B=measured_B,
        delivery_bundle_B=transport_B,literal_fallbacks=sum(d['literal_fallbacks'] for d in resources['whole']),
        address_streams=accounting['checked_address_streams'],complete_lifecycle_rows=accounting['complete_lifecycle_rows'],
        cumulative_byte_totals=accounting['independently_checked_cumulative_byte_totals'],old_16_reused_cold_bills=accounting['old_reused_decision_receipts'],
        ordinary_omission_fraction_upper=accounting['maximum_dense_ordinary_omission_upper'],
        ordinary_omission_fraction_upper_decimal=float(Fraction(accounting['maximum_dense_ordinary_omission_upper'])),
        original_RMS_ratio_upper_x1e8=accounting['maximum_dense_RMS_upper_x1e8'],
        primary_build_and_cold={k:periods['new_32'][k]['all_methods'] for k in KINDS},
        combined_48_build_and_cold={k:periods['combined_48'][k]['all_methods'] for k in KINDS},
        final_evidence={f'{name}-{layer:02}.json':file_hash(folder/f'{name}-{layer:02}.json') for name in fixed for layer in LAYERS},
        native_receipt_sha256=file_hash(folder/'native.json'),lifecycle_receipt_sha256=file_hash(folder/'lifecycle.json'))


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--files',type=Path,default=HERE)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    write(args.output,run(args.files))
