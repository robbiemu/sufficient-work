"""Combined counts and strict-cutoff cross-check against the Lean totals."""
from report import collect
from strict import X
from bank import sweep


def table():
    all_panels=sweep.load(X/'progressive/paths.json.gz')
    refs={(r['group'],r['task']):r for r in sweep.load(X/'cutoff/masks.json.gz')['banks']
          if r['name']=='suffix'}
    assert len(refs)==len(all_panels)==104
    for group in ['primary','extra','paired','total']:
        panels=[p for p in all_panels if group=='total' or p['group']==group]
        for ids in [(0,),(14,),(0,14),range(15)]:
            name='first' if tuple(ids)==(0,) else 'mean' if tuple(ids)==(14,) else str(len(ids))
            truth=[(refs[z['group'],z['task']]['rows'][j]['truth'][0],z['batch'][j],j)
                   for z in panels for j in ids]
            print(group,name,len(truth),'positive',sum(t.bit_count() for t,_,_ in truth))
            for method in ['full','90%','first','best','half','scan','local','menu','menu-cold']:
                if method=='menu-cold' and len(ids)==1:
                    continue
                bill=collect(panels,ids,method.split('-')[0],0,method=='menu-cold')
                yes=0
                if method.startswith('menu') or method=='local':
                    yes=sum((t & ~r[method.split('-')[0]][-1]).bit_count() for t,r,j in truth
                            if j!=0 or method!='menu-cold')
                print(method,*(bill[k] for k in ('early','complete','checks','full','resume','restart')),
                      yes,bill['rows']-bill['full']-yes,bill['queries'])
                if method=='scan' and name=='first' and group=='total':
                    assert (bill['full'],bill['direct'],bill['resume'])==(1080,47616,28196)


if __name__=='__main__':
    assert __debug__
    print('method early all-done checks full-rows resume restart early-yes early-no query-blocks')
    table()
