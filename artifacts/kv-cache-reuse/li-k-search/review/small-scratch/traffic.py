"""Independent ledger derived from dimensions, live sets and stop addresses."""
from itertools import chain

import numpy as np

from bounds import T


def width(n):
    return max(1, (int(n).bit_length()+7)//8)


def compact_ledger(record, pool, norms, initial, groups, stops):
    blocks = pool//128
    opening_unknown = pool - int(initial[:pool].sum())
    deletions = sum(stops)
    quadratic = record['arm'] == 'quadratic'
    sizes = [1] if norms is None else [1, max(map(int, norms))]
    block_fields = [24]*(1+int(quadratic))
    for b in sizes:
        mass = width(128*b*T)
        block_fields += [mass, mass, width(128*b), width(128*(2**64*b*T)**2)]
        if quadratic:
            block_fields += [mass]*5
    block_size = sum(block_fields)
    total_size = sum(width(pool*b*T) for b in sizes)
    typed = record['compact_private_scratch']
    assert typed['field_widths_B'] == block_fields
    assert typed['bytes_per_pool_row_per_head'] == 17
    assert typed['bytes_per_block_per_head'] == block_size
    assert typed['two_head_mass_total_register_width_B'] == 2*total_size
    assert typed['head_removals'] == stops
    row_memory, block_memory = 34*pool, 2*blocks*block_size
    named = row_memory + block_memory + 2*total_size
    assert (typed['packed_rows_B'], typed['packed_blocks_B'], typed['persistent_private_payload_B']) == (
        row_memory, block_memory, named)
    temporary = [2048*21, 2048, 2048, (8*2+4*2)*8]
    assert [typed[k] for k in ('expanded_factor_table_B', 'coordinate_tile_B', 'contiguous_span_copy_upper_B',
                               'fused_tile_scalars_B')] == temporary
    assert typed['private_buffer_peak_including_fused_tile_upper_B'] == named+sum(temporary)
    second_blocks = second_rows = 0
    if quadratic:
        for h in range(2):
            for g, item in enumerate(groups[h]):
                if item.Q0:
                    second_blocks += 1
                    second_rows += 128-int(initial[128*g:128*(g+1)].sum())
    reads = {
        'paid_plane_check': pool//4,
        'spectral_wire_descriptor': 128,
        'spectral_wire_mean_radius': 258*blocks,
        'weighted_span_contiguous_copy': 2048*blocks,
        'weighted_span_width_check': 2048*blocks,
        'previously_decoded_high_low_planes': 8192*blocks,
        'weighted_spans_per_eight_row_projection_tile': 16*2048*blocks,
        'block_centre_energy_common_inputs': (2048+16)*blocks,
        'block_code_dot_tile': 2048*blocks,
        'initial_seen_bitmap': 2*pool,
        'initial_paid_native_dots': int(initial[:pool].sum())*16,
        'initial_shared_support_cap': 2*opening_unknown*16,
        'expanded_exp_table': 21*sum(g.digit_refs for g in chain(*groups)),
        'dual_second_pass_seen': 128*second_blocks,
        'new_paid_dot_for_residual': 8*deletions,
        'packed_row_proxy_baseline': 17*(deletions+second_rows),
        'shared_support_cap_reread': 16*(deletions+second_rows),
        'packed_block_state': deletions*block_size,
        'running_totals': (2*blocks + 2*deletions + 2)*total_size,
    }
    if norms is not None:
        reads['norm_width_scan'] = norms.nbytes
        reads['common_norm_factor'] = norms.itemsize*(2*opening_unknown+deletions+second_rows)
    writes = {
        'row_state_zero_fill': row_memory,
        'block_state_zero_fill': block_memory,
        'expanded_exp_table_zero_fill': 2048*21,
        'expanded_exp_table': 2048*21,
        'weighted_span_contiguous_copy': 2048*blocks,
        'block_code_dot_tile': 2048*blocks,
        'packed_row_proxy_baseline': 2*opening_unknown*17,
        'packed_block_state': (2*blocks+deletions)*block_size,
        'running_totals': (2+2*blocks+deletions)*total_size,
    }
    model = typed['private_accesses']
    for report, direct in ((model['reads_B'], reads), (model['writes_B'], writes)):
        assert {k:v for k,v in report.items() if v} == {k:v for k,v in direct.items() if v}, (report,direct)
    total = sum(reads.values())+sum(writes.values())
    assert model['logical_total_B'] == total
    return {'persistent_named_B': named, 'peak_named_B': named+sum(temporary),
            'logical_reads_B': sum(reads.values()), 'logical_writes_B': sum(writes.values()),
            'logical_named_traffic_B': total}


def common_ledger(record, stage, store, ids, norms):
    n, pool = len(store.seen), len(stage.cap)
    blocks = pool//128
    buffers = {
        'raw_native_dot_table_B': 16*n, 'original_K_seen_bitmap_B': n,
        'retained_lower_upper_tick_tables_B': 32*n, 'native_support_cap_tickets_B': 16*pool,
        'raw_support_bound_current_and_coarse_B': 32*pool, 'low_plane_paid_bitmap_B': pool//4,
        'probe_order_IDs_B': 8*len(stage.rank), 'original_V_staging_capacity_B': 256*n,
        'original_V_seen_bitmap_B': n, 'block_support_vectors_B': 2080*blocks,
        'prepaid_decoded_index_payload_B': 128+8704*blocks,
        'decoded_norms_B': norms.nbytes if norms is not None else 0,
    }
    report = record['common_scratch']
    assert buffers == report['named_common_buffers_B']
    assert sum(buffers.values()) == report['sum_named_common_buffers_B']
    gaps = set()
    for h in (0,1):
        m = int(stage.maximum[h])
        gaps.update(m-int(s) for s in stage.raw_upper[:,h])
        gaps.update(m-int(s) for s in store.dots[ids,h])
    assert len(gaps) == report['native_exp_cache_entries']
    assert len(gaps) <= 300000 and report['native_exp_factor_interval_count'] == 8*256
    return {'named_common_B': sum(buffers.values()), 'exact_native_cache_keys': len(gaps)}
