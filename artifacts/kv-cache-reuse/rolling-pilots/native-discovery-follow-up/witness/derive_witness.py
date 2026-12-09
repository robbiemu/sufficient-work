"""Derive the mark-independent witness reader from the audited native sources."""
from hashlib import sha256
from pathlib import Path
import argparse

def read_pinned(p,expected):
    raw=p.read_bytes()
    assert sha256(raw).hexdigest()==expected,(p,sha256(raw).hexdigest())
    return raw.decode()

def once(source,old,new):
    assert source.count(old)==1,old
    return source.replace(old,new)

def derive(repo,out):
    root=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    h=read_pinned(root/'regional-hull/packed-backing/paid_hull.py','411ff76caf1c9afd900a50fe2eba75d05333792eb8378d6e374fd147216bb9ea')
    walk=read_pinned(root/'bound-slack/ladder/hierarchical_grant.py','ef419c95c6b4c78fbfd61423a06023e3c080ca2309dff2ce5f5feb6a1e1e09a5')
    ph=read_pinned(root/'projected-bounds/exact/checked/physical_rows.py','a4949fbfdef4aa83d572d2c2fe0747154161e7b365d5d5eb181642281c103f18')
    h=once(h,"import argparse","import argparse\nimport witness_support as witness")
    h=once(h,"SUPPORT=np.dtype([('t','<i2',(HEADS,len(SLOPES)))])","SUPPORT=np.dtype([('t','<i2',(HEADS,len(SLOPES))),('w','<u2',(HEADS,len(SLOPES)))])")
    h=once(h,'assert SUPPORT.itemsize==16','assert SUPPORT.itemsize==32')
    assert h.count("b'KHULL002'")==2
    h=h.replace("b'KHULL002'","b'KWIT0001'")
    h=once(h,'''                    maxima=(sup+slope*ri).reshape(-1,SUBWIDTH).max(1)
                    step=1<<(STAT_SHIFT-SUPPORT_SHIFT)
                    grid=-((-maxima)//step)''','''                    step=1<<(STAT_SHIFT-SUPPORT_SHIFT)
                    grid,wit=witness.pack(sup+slope*ri,step)
                    sub['w'][:,h,j]=wit''')
    h=once(h,'        self.refinement_lines={};self.refined={};self.refinement_inputs={}','''        self.refinement_lines={};self.refined={};self.refinement_inputs={}
        self.witness_caps={}
        self.probed_rows=set()
        self.fine_lines={}''')
    h=once(h,"            self.refined[idx]=conditional_bound(rec['t'],self.conditional_coef,radius,cent,maxd,self.error)",'''            try:
                rows=witness.cap_rows(rec,self.conditional_coef,radius,cent,maxd,self.error,iv,ph)
            except ValueError as exc:
                raise ph.ReaderDomainError(str(exc)) from exc
            self.witness_caps[idx]=rows
            self.refined[idx]=rows.max(axis=1)''')
    old='''        if sz>=16:return upper
        page=start//128;idx=(start%128)//16;a=start%16
        obj=self.page(page)
        row,_=obj.block(idx)
        self.lines.update(page*(128*self.writer.fine.per_row//LINE)+i for i in obj.open_code_lines)
        self.fine_indices.add(start//16)
        return np.minimum(upper,row[:,a:a+sz].max(axis=1))'''
    new='''        if sz>=16 or owner not in self.refinement_inputs:
            return upper
        within=start%16
        witness_rows=self.witness_caps[start//16][:,within:within+sz]
        return np.minimum(upper,witness_rows.max(axis=1))

    def row_fine(self,i):
        self.probed_rows.add(i)
        # The native 256-bit code is row major. Four consecutive rows are
        # exactly one aligned transfer. Pay it only at an eligible singleton.
        ph.require_domain(self.writer.fine.per_row==32,"witness fine reader requires a 32-byte native code")
        idx=i//4
        if idx not in self.fine_lines:
            obj=self.page(i//128)
            caps,_=obj.four_rows((i%128)//4)
            self.fine_lines[idx]=caps
            assert (i%128)//4 in obj.open_code_lines
            self.lines.add(idx)
            self.fine_indices.add(i//16)
        return self.fine_lines[idx][:,i%4]'''
    h=once(h,old,new)
    h=once(h,'    import hierarchical_grant as walker','    import witness_walk as walker')
    h=once(h,'    import physical_rows as ph','    import witness_physical as ph')
    h=once(h,"                      native_rows_with_fine_codes=16*len(reader.fine_indices),",'''                      native_rows_with_fine_codes=4*len(reader.fine_lines),
                      singleton_queries_before_fine=len(reader.probed_rows),
                      witness_block_lines=len(reader.refinement_lines),''')
    h=once(h,"        assert worst<=0.",'''        witness_gap=-np.inf
        fine_gap=-np.inf
        for j,cb in reader.witness_caps.items():
            witness_gap=max(witness_gap,float(np.max(exact[:,j*16:j*16+16]-cb)))
        for j,cb in reader.fine_lines.items():
            fine_gap=max(fine_gap,float(np.max(exact[:,j*4:j*4+4]-cb)))
        assert worst<=0. and witness_gap<=0. and fine_gap<=0.
        stages['max_exact_observer_upper_minus_witness']=witness_gap
        stages['max_exact_observer_upper_minus_fine']=fine_gap
        stages['sampled_fine_queries_sha256']=ph.prior.sha(np.array(sorted(reader.probed_rows),dtype='<u4').tobytes())
        stages['fine_lines_sha256']=ph.prior.sha(np.array(sorted(reader.fine_lines),dtype='<u4').tobytes())
        stages['raw_ids_sha256']=ph.prior.sha(np.array(sorted(bought['k'].dots),dtype='<u4').tobytes())''')
    h=once(h,'        walker.validate(stages,proof,q,k,v,m,n,seed,reference)',"""        stages['pivot_probe_rows_before_fine']=reader.pivot_probe_rows
        stages['pivot_fine_lines']=reader.pivot_fine_lines
        stages['ordinary_paid']=witness.ordinary(reader,bought['k'],stages['pivot'],iv,ph)
        walker.validate(stages,proof,q,k,v,m,n,seed,reference)
        assert np.all(np.array(stages['ordinary_paid']['ordinary_upper'])>=stages['observed_ordinary_unopened_fraction'])""")
    # Derive the separately addressed 4-row decode from the checked 16-row
    # implementation. Its scope, directed arithmetic and line set stay explicit.
    first=ph.index('    def block(self,index):')
    last=ph.index('\n\ndef choose_pivot(',first)
    original=ph[first:last]
    four=original.replace('def block(self,index):','def four_rows(self,index):')
    assert four.count('wire.LEAF')==5
    four=four.replace('wire.LEAF','4')
    four=four.replace('self.fine','self.four_cache')
    ph=ph[:last]+'\n\n'+four+ph[last:]
    ph=once(ph,'        self.fine = {}','        self.fine = {}\n        self.four_cache = {}')
    walk=once(walk,'def pivot(roots, caps, keys):\n    winners = []','''def pivot(roots, caps, keys):
    # Pay the chronological sink row as a prospective additional incumbent.
    # All improving rows and ties can still reach the inclusive fine test.
    keys.read([0])
    winners = []''')
    walk=once(walk,'''            else:
                rows = range(start,start+size)
                keys.read(rows)''','''            else:
                assert size==1
                if caps.row_fine(start)[head]<keys.lower[incumbent][head]:
                    continue
                rows = range(start,start+size)
                keys.read(rows)''')
    walk=once(walk,'    marks = {}\n    tested,peak = 0,0','    marks = {}\n    refined_singletons=set()\n    tested,peak = 0,0')
    walk=once(walk,'''            elif b==1:
                fresh.append(a)
                marks[a] = issuer.mark(tape,(a,1))''','''            elif b==1:
                if a not in refined_singletons:
                    # No fine K is read until its own mark (or the pivot)
                    # passes a paid witness cap. Reschedule the refined leaf
                    # so a decision at a later level remains reachable.
                    refined_singletons.add(a)
                    schedule((a,1),np.minimum(bound,caps.row_fine(a)))
                else:
                    fresh.append(a)
                    marks[a] = issuer.mark(tape,(a,1))''')
    walk=once(walk,'    h = range(len(winners))', '''    caps.pivot_probe_rows=len(caps.probed_rows)
    caps.pivot_fine_lines=len(caps.fine_lines)
    h = range(len(winners))''')
    (out/'witness_walk.py').write_text(walk)
    (out/'witness_physical.py').write_text(ph)
    (out/'witness_hull.py').write_text(h)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('repo',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    derive(a.repo,a.out)
