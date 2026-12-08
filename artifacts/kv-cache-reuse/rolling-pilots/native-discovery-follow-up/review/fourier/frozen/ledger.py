"""Join purchased-query and split/signed four-seal receipts and count backing/publication traffic."""
import argparse,hashlib,json
from pathlib import Path
A=argparse.ArgumentParser();A.add_argument('results',type=Path);A.add_argument('out',type=Path);a=A.parse_args()
base=json.loads((a.results/'matched-seals.json').read_bytes())
rows=[]
for length,cal in [(65536,'all'),(16384,'ruler'),(32768,'ruler'),(65536,'ruler')]:
 out=a.results/f'frozen-{length}-{cal}';case=next(x for x in base['cases'] if x['nominal']==length)
 rec=[]
 for j,old in enumerate(case['rows']):
  off=old['offset'];x=json.loads((out/f'paid-{off}.json').read_bytes())
  assert old['visible']==x['visible'] and old['pool']==x['pool'] and x['archive_sha256']==case['archive_sha256']
  assert off==0 or old['pool']==case['rows'][j-1]['pool']+128
  nt=x['query_K']+x['query_V'];norm=x['norm_B'];assert norm==old['common']['norm_read_B']==128
  comp={}
  for typ in ['signed','split']:
   kk=old[typ]['query_K_B'];vv=old['common']['V_B'];joint=kk+vv;pub=case['common_write_B']['cold_raw_K_tail_B']+off*256
   pub+=sum(p['layouts'][typ]['fused_K_write_B']+p['layouts'][typ]['directory_old_read_B'] for p in case['publication'][:j+1])
   comp[typ]=dict(K=kk,V=vv,joint_excluding_common_norm=joint,query_saving=joint-nt,cumulative_K_publication=pub)
  cold=case['rows'][0]['pool'];sidenew=2*(279040+524288+15616+128)+j*128
  incoming=case['common_write_B']['cold_raw_K_tail_B']+off*256
  kpub=cold*256+incoming+sidenew
  rec.append(dict(offset=off,pool=old['pool'],issued=x['issued'],reason=x.get('failed'),K=x['query_K'],V=x['query_V'],common_norm_read=norm,
    extra_source_K_rereads_of_standalone_two_phase_builder=2*cold*256,fused_candidate_K_publication=kpub,comparators=comp,
    untouched_original_row_records_if_issued=x['untouched_complement'] if x['issued'] else 0,rank_and_root_metadata_written=sidenew,
    fallback_additional_K=x.get('complete',{}).get('remaining_raw_K_B',0),fallback_additional_V=x.get('complete',{}).get('remaining_raw_V_B',0),
    full_dense_K=x['visible']*256,derived_from=hashlib.sha256((out/f'paid-{off}.json').read_bytes()).hexdigest()))
 endpoint={}
 for typ in ['signed','split']:
  extra=rec[-1]['fused_candidate_K_publication']-rec[-1]['comparators'][typ]['cumulative_K_publication']
  query2=sum(rec[i]['comparators'][typ]['query_saving'] for i in [0,3]);query4=sum(row['comparators'][typ]['query_saving'] for row in rec)
  endpoint[typ]=dict(extra_fused_K_publication=extra,net_two_endpoint_saving_including_publication=query2-extra,
    net_four_seal_saving_including_publication=query4-extra)
 pairs=8*65536*(case['rows'][0]['pool']-7768)
 rows.append(dict(length=length,cal=cal,source=case['archive_sha256'],rows=rec,aggregate_comparisons=endpoint,writer_row_frequency_pairs=pairs,writer_coordinate_products=pairs*128,offline_independent_integer_rank_pairs=8*2**20,reader_gf_products_per_query=4*65536*66*11,reader_phase_projections_scalar_products=4*65536*128))
a.out.write_text(json.dumps(rows,indent=2)+'\n')
