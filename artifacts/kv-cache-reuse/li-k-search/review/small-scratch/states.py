"""Compare every consulted packed row, local block field and global bound with a direct active-set oracle."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace

import numpy as np

from bounds import Block
from panel import (D, HERE, KINDS, PANELS, SEARCH, ExpFloors, KeyPort, block_writer, decode, grid,
                   load, load_capture, open_stage, scalar_norms)

sys.path.insert(0,str(SEARCH/'small-scratch'))
import screen


class Stream:
    def __init__(self):
        self.rows,self.state,self.total = sha256(),sha256(),sha256()
        self.row_count,self.state_count,self.total_count = 0,0,0

    def push(self,kind,fields):
        getattr(self,kind).update((','.join(map(str,fields))+'\n').encode('ascii'))
        counter = 'row_count' if kind=='rows' else kind+'_count'
        setattr(self,counter,getattr(self,counter)+1)

    def result(self):
        return {'row_count':self.row_count,'block_records':self.state_count,'checkpoints':self.total_count,
                'row_sha256':self.rows.hexdigest(),'block_fields_sha256':self.state.hexdigest(),
                'global_bound_sha256':self.total.hexdigest()}


def fields(group,live,paid,weighted,dual):
    entries=[group.residual_budget(~live,paid)]
    if dual:
        entries.append(group.Q0)
    for j in range(1+int(weighted)):
        sums=list(map(int,group.rows[j][live].sum(0)))
        entries.extend(sums[:4])
        if dual:
            entries.extend([group.weights[j],*sums[4:]])
    return entries


def independent(data, layer, checks):
    streams = {}
    for number,position in enumerate(data['query_positions']):
        n=int(position)+1
        pool=D*((n-64)//D)
        orig=data['key_words'][:n]; query=data['query_words'][number]
        kg,qe=grid(orig),grid(query)
        ki,q=decode(orig,kg),decode(query,qe)
        blocks=[block_writer(orig[i:i+D],ki[i:i+D]) for i in range(0,pool,D)]
        _,norms,_=scalar_norms(data['value_words'][:n])
        native, expanded=ExpFloors(kg+qe),ExpFloors(kg+qe-13)
        st=open_stage(blocks,16,KeyPort(orig,kg,q),native,layer,n,False)
        store=st.source
        keys=[(n,arm,kind,h) for arm in ('chord','quadratic') for kind in KINDS for h in (0,1)]
        end={(n,r['arm'],r['criterion'],h):r['heads'][h]['probe'] for r in checks[number]['results']
             if r['arm']!='cap' for h in (0,1)}
        for key in keys:
            streams[key]=Stream()
        groups=[[],[]]; prev=[[],[]]
        for g,b in enumerate(blocks):
            s=slice(g*D,(g+1)*D)
            for h in (0,1):
                seen,paid=store.seen[s],store.dots[s,h]
                x=Block(b,q[h],st.maximum[h],st.raw_upper[s,h],st.cap[s,h],seen,paid,norms[s],kg+qe-13,expanded)
                groups[h].append(x)
                prev[h].append(x.evaluate(seen,paid))
                for key in keys:
                    _,arm,kind,head=key
                    if head!=h:
                        continue
                    stream=streams[key]
                    for i in range(D):
                        stream.push('rows',(0,0) if seen[i] else (int(x.proxy[i]),int(x.rows[0][i,1])))
                    stream.push('state',[g,*fields(x,~seen,paid,kind==KINDS[1],arm=='quadratic')])
        total=np.array([sum(s) for s in prev],dtype=object)
        for step in range(max(end.values())+1):
            if step:
                i=int(st.rank[step-1]);g=i//D;s=slice(g*D,(g+1)*D)
                store.read(i)
                for h in (0,1):
                    active=[k for k in keys if k[3]==h and step<=end[k]]
                    if not active:
                        continue
                    seen,paid=store.seen[s],store.dots[s,h]
                    x=groups[h][g]
                    b=x.evaluate(seen,paid)
                    total[h]+=b-prev[h][g]
                    prev[h][g]=b
                    for key in active:
                        _,arm,kind,_=key
                        streams[key].push('state',[g,*fields(x,~seen,paid,kind==KINDS[1],arm=='quadratic')])
            for key in keys:
                _,arm,kind,h=key
                if step>end[key]:
                    continue
                j=1+(arm=='quadratic')
                streams[key].push('total',list(total[h,:1+(kind==KINDS[1]),j]))
    return {k:v.result() for k,v in streams.items()}


def concrete(panel,layer):
    streams={}
    original=screen.Compact
    class Instrument(original):
        """Read the immutable packed bytes directly; leave the modeled accesses untouched."""
        def __init__(self,arm,reader,maximum,qexp,summary,cap,seen,dots,norms,kernel):
            super().__init__(arm,reader,maximum,qexp,summary,cap,seen,dots,norms,kernel)
            self.record=[]
            for h in (0,1):
                s=Stream()
                key=(len(seen),arm,KINDS[norms is not None],h)
                assert key not in streams
                self.record.append(s)
                streams[key]=s
                for i in range(reader.pool):
                    loc=17*(2*i+h)
                    p=int.from_bytes(self.rows[loc:loc+10],'little',signed=True)
                    b=int.from_bytes(self.rows[loc+10:loc+17],'little')
                    s.push('rows',(p,b))
                for g in range(len(reader.blocks)):
                    self.log_state(g,h)
        def log_state(self,g,h):
            offset=(2*g+h)*self.layout.size
            fields=[g]
            for w in self.layout.widths:
                fields.append(int.from_bytes(self.states.data[offset:offset+w],'little'))
                offset+=w
            self.record[h].push('state',fields)
        def remove(self,i,h,dot):
            super().remove(i,h,dot)
            self.log_state(i//D,h)
        def bounds(self,h):
            v=super().bounds(h)
            self.record[h].push('total',v)
            return v
    cap,subject,_,manifest=PANELS[panel]
    base=SEARCH/('local-envelope' if panel=='alice' else 'aggregate-native/results/baselines')
    with tempfile.TemporaryDirectory(prefix='compact-state-transcript-') as d:
        args=SimpleNamespace(layer=layer,capture=cap,manifest_sha256=manifest,baseline_dir=base,
                             output_dir=Path(d),trace=False,only_rows=None)
        try:
            screen.Compact=Instrument
            actual=screen.run(args)
        finally:
            screen.Compact=original
    assert actual==load(subject/f'receipt-{layer:02}.json')
    return {k:v.result() for k,v in streams.items()}


def run(panel, layer):
    cap,_,_,manifest=PANELS[panel]
    data,_=load_capture(cap,manifest,layer)
    expected=independent(data,layer,load(HERE/f'{panel}-{layer:02}.json')['calls'])
    observed=concrete(panel,layer)
    assert expected.keys()==observed.keys()
    for k in expected:
        assert expected[k]==observed[k],(k,expected[k],observed[k])
    return {'panel':panel,'layer':layer,'all_decisions_unchanged_by_observation':True,
            'streams':[{'rows':n,'arm':arm,'criterion':kind,'head':h,**r}
                       for (n,arm,kind,h),r in sorted(observed.items())]}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--panel',required=True,choices=PANELS)
    p.add_argument('--layer',required=True,type=int,choices=(0,13,27))
    p.add_argument('--output',required=True,type=Path)
    args=p.parse_args()
    args.output.write_text(json.dumps(run(args.panel,args.layer),sort_keys=True,indent=2)+'\n')
