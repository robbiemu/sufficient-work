from positive import *
from angular import proved,publish,read_branch
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--cal',choices=['all','ruler'],required=True);p.add_argument('--kind',choices=['global','angular','expanded'],required=True);args=p.parse_args()
    dest=Path(__file__).resolve().parent;out=[]
    for off,global_h in [(127,[131072,0,0,65536]),(255,[131072,32768,0,65536])]:
        guide={};kinds={}
        if args.kind=='global':
            setup=[(n,None,400) for n in global_h]
        else:
            proved()
            width=4096 if args.kind=='expanded' else 8192
            publish_reservoir(args.cal,off,[(width if n else 0,None,500) for n in global_h])
            for h,n in enumerate(global_h):
                if n:
                    place=publish(args.cal,off,h)
                    guide[h]=read_branch(args.cal,off,h,place,dest/'reservoir'/args.cal/str(off)/f'h{h}-{width}'/'header')
            setup=[(4096 if args.kind=='expanded' else 8192,guide[h]['radius'],500) if h in guide else (0,None,500) for h in range(4)]
        if args.kind=='global':publish_reservoir(args.cal,off,setup)
        rec=run(args.cal,off,setup,guide or None,expand=args.kind=='expanded')
        overhead=sum(g['publication_B'] for g in guide.values())
        rec['hash_lookups']=[{k:v for k,v in g.items() if k!='read_ids'} for g in guide.values()]
        rec['hash_publication_B']=overhead
        # Logical publication uses the physical output tables. Simulation seed for pre-drawn ranks is replay provenance, not reader state.
        root_meta=sum(row['metadata_B'] for row in rec['heads'])+15616+128
        rec['root_header_ranks_sample_or_Fourier_publication_B']=root_meta
        rec['full_root_index_publication_B']=root_meta+overhead
        rec['rank_scan_cold_K_if_separate_B']=65024*256
        nom=next(o for o in json.loads((base/'aggregate/receipts/matched-seals.json').read_text())['cases'] if o['nominal']==65536)
        cp=next(x for x in nom['rows'] if x['offset']==off)
        rec['paired_split_K_B']=cp['split']['query_K_B'];rec['paired_split_V_B']=cp['common']['V_B']
        print(args.cal,args.kind,off,[z['cap'] for z in rec['heads']],rec['post_subtraction_cap'],rec['issued'],rec['reason'],rec['K_B'],rec['V_B'],flush=True);out.append(rec)
    (dest/f'{args.cal}-{args.kind}.json').write_text(json.dumps(out,indent=2)+'\n')

