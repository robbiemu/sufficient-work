"""Full original-key score scan with the same deterministic stopping and FP32 issue."""
import hashlib
import numpy as np

from adaptive_closure import KINDS,Values,audit_result,sufficient
from closure import DenseAudit,digest_ids,issue,low_grid_words
from geometry import I64,LEAF,integers,native_grid
from progressive import compressed
from replay import ROW_BYTES,TicketGrid,load
from weights import weight_units


def run(root,layer):
    data,source_hash=load(root,layer);out={'layer':layer,'source_sha256':source_hash,'calls':[]}
    for j,pos in enumerate(data['query_positions']):
        n=int(pos)+1;pool=(n-64)//LEAF*LEAF;tail=np.arange(pool,n)
        keys=data['key_words'][:n];v=data['value_words'][:n];sw=compressed(keys.astype('<u2').tobytes())
        kg=native_grid(keys);qg=native_grid(data['query_words'][j]);ki=integers(keys,kg);q=integers(data['query_words'][j],qg)
        assert int(np.abs(ki).max())*int(np.abs(q).sum(axis=1).max())<I64
        dots=ki @ q.T;lo,hi=TicketGrid(kg+qg).bounds(dots,dots.max(axis=0))
        # The paid key scan supplies all scores. Only the final observer uses dense values.
        call={'rows':n,'pool':pool,'actual_whole_native_K_codec':sw,'criteria':{}}
        audits=None
        for kind in KINDS:
            store=Values(v);store.buy(tail);norm=None;norm_B=0
            if kind=='RMS_value':
                norm_wire=low_grid_words(v[:pool]);norm_B=len(norm_wire)
                cs=np.concatenate((np.frombuffer(norm_wire,'<u2',count=pool),np.frombuffer(low_grid_words(store.staged[tail]),'<u2',count=len(tail))))
                norm=np.array([weight_units(c) for c in cs],dtype=object)
            heads=[];issued=[]
            for h in range(len(q)):
                rank=np.argsort(-dots[:pool,h],kind='stable')
                a=sum(map(int,lo[tail,h]));err=sum(map(int,hi[tail,h]-lo[tail,h]));u=sum(map(int,hi[:pool,h]))
                sa=sa2=es=us=0
                if norm is not None:
                    sa=sum(int(t)*s for t,s in zip(lo[tail,h],norm[tail]));sa2=sum(int(t)*s*s for t,s in zip(lo[tail,h],norm[tail]))
                    es=sum(int(t)*s for t,s in zip(hi[tail,h]-lo[tail,h],norm[tail]));us=sum(int(t)*s for t,s in zip(hi[:pool,h],norm[:pool]))
                m=0
                while not sufficient(kind,a,err,sa,sa2,es,u,us):
                    i=rank[m];m+=1;w=int(lo[i,h]);c=int(hi[i,h]);a+=w;err+=c-w;u-=c
                    if norm is not None:
                        s=norm[i];sa+=w*s;sa2+=w*s*s;es+=(c-w)*s;us-=c*s
                ids=np.concatenate((rank[:m],tail));store.buy(ids);words=issue(store.staged,ids,lo[:,h]);issued.append(words)
                heads.append({'pool_retained':m,'retained_ID_order_sha256':digest_ids(ids),'FP32_sha256':hashlib.sha256(words.tobytes()).hexdigest(),
                              'unopened_upper_ticks':u,'retained_floor_ticks':a})
            if audits is None:audits=[DenseAudit(v,lo[:,h],hi[:,h]) for h in range(len(q))]
            for h,word in enumerate(issued):heads[h]['dense_original_RMS_error_upper_times_1e8']=audit_result(audits[h],word,kind)
            values_B=int(store.seen.sum())*ROW_BYTES
            call['criteria'][kind]={'all_original_K_B':n*ROW_BYTES,'value_norm_metadata_B':norm_B,'original_V_B':values_B,
                'cold_raw_score_index_and_KV_B':n*ROW_BYTES+norm_B+values_B,
                'cold_whole_packed_K_plus_norm_and_V_B':sw['smaller_sequential_B']+norm_B+values_B,'heads':heads}
        out['calls'].append(call)
    return out
