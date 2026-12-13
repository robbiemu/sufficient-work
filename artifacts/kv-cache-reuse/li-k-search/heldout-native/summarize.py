"""Tabulate all frozen second-text calls without selecting a method or call."""
from pathlib import Path
import hashlib
import json

HERE = Path(__file__).resolve().parent


def load(kind, layer):
    path = HERE / 'results' / f'{kind}-{layer:02}.json'
    data = json.loads(path.read_text())
    assert data['capture_manifest_sha256'] == '82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536'
    return data['result']['calls']


def summary():
    rows = []
    for layer in (0, 13, 27):
        packed = load('packing', layer)
        adaptive = load('adaptive', layer)
        full = load('allkeys', layer)
        for p, a, f in zip(packed, adaptive, full, strict=True):
            assert p['rows'] == a['rows'] == f['rows']
            lazy = p['variants']['lazy']['expected_marks'][0]
            eager = p['variants']['eager']['expected_marks'][0]
            assert lazy['threshold'] == eager['threshold'] == 1
            assert lazy['denominator'] == eager['denominator']
            row = {'layer': layer, 'rows': p['rows'], 'candidate_tau1': {
                'lazy_packet_expected_B': lazy['packet_source_index_expectation_B'],
                'globally_packed_eager_expected_B': eager['best_global_source_index_expectation_B'],
                'lazy_wins': lazy['packet_source_index_expectation_numerator'] < eager['best_global_source_index_expectation_numerator'],
                'expected_saving_fraction': 1 - lazy['packet_source_index_expectation_B'] / eager['best_global_source_index_expectation_B']},
                'criteria': {}}
            for criterion in ('mass_1_over_40', 'RMS_mass', 'RMS_value'):
                la = a['criteria'][criterion]['lazy']
                ea = a['criteria'][criterion]['eager']
                fa = f['criteria'][criterion]
                assert la['source_key_ID_sha256'] == ea['source_key_ID_sha256']
                assert la['source_value_ID_sha256'] == ea['source_value_ID_sha256']
                assert [h['FP32_sha256'] for h in la['heads']] == [h['FP32_sha256'] for h in ea['heads']]
                info = {'lazy_cold_source_index_B': la['cold_index_and_original_KV_B'],
                        'globally_packed_eager_cold_B': ea['best_global_eager_index_and_KV_B'],
                        'all_raw_K_select_V_B': fa['cold_raw_score_index_and_KV_B'],
                        'all_packed_K_select_V_B': fa['cold_whole_packed_K_plus_norm_and_V_B'],
                        'lazy_gate_and_K_B': la['all_gate_metadata_plus_original_K_B'],
                        'dense_BF16_K_B': a['capture_K_or_V_scan_B'],
                        'lazy_gate_and_K_fraction': la['all_gate_metadata_plus_original_K_B'] / a['capture_K_or_V_scan_B'],
                        'lazy_low_lines': la['bought_low_lines'], 'total_low_lines': la['all_low_lines'],
                        'matched_ids_and_FP32_words': True,
                        'mass_certificate_heads': [39 * h['sound_unopened_mass_upper_ticks'] <= h['retained_weight_floor_ticks'] for h in la['heads']],
                        'dense_RMS_error_upper_fraction': [h['dense_original_RMS_error_upper_times_1e8'] / 1e8 for h in la['heads']]}
                row['criteria'][criterion] = info
            rows.append(row)
    aggregate = {'calls': len(rows), 'heads': 2 * len(rows),
                 'tau1_wins': sum(r['candidate_tau1']['lazy_wins'] for r in rows), 'criteria': {}}
    for criterion in ('mass_1_over_40', 'RMS_mass', 'RMS_value'):
        xs = [r['criteria'][criterion] for r in rows]
        aggregate['criteria'][criterion] = {
            'lazy_wins_globally_packed_eager': sum(x['lazy_cold_source_index_B'] < x['globally_packed_eager_cold_B'] for x in xs),
            'lazy_wins_all_raw_K_select_V': sum(x['lazy_cold_source_index_B'] < x['all_raw_K_select_V_B'] for x in xs),
            'lazy_wins_all_packed_K_select_V': sum(x['lazy_cold_source_index_B'] < x['all_packed_K_select_V_B'] for x in xs),
            'lazy_gate_K_under_dense_K_calls': sum(x['lazy_gate_and_K_B'] < x['dense_BF16_K_B'] for x in xs),
            'gate_K_fraction_min': min(x['lazy_gate_and_K_fraction'] for x in xs),
            'gate_K_fraction_max': max(x['lazy_gate_and_K_fraction'] for x in xs),
            'mass_certificate_heads': sum(sum(x['mass_certificate_heads']) for x in xs),
            'max_dense_RMS_error_upper_fraction': max(v for x in xs for v in x['dense_RMS_error_upper_fraction']),
            'max_low_lines_omitted': max(x['total_low_lines'] - x['lazy_low_lines'] for x in xs)}
    return {'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'aggregate': aggregate, 'calls': rows}


if __name__ == '__main__':
    print(json.dumps(summary(), indent=2, sort_keys=True))
